#!/usr/bin/env python3
"""
Merge PHAI R2 + R3 metabolite tables into one ML dataset with clinical labels and ComBat batch correction.

Labels : clinical_ID_check.xlsx is the standard. IDs missing there keep the NMR-sheet label (renamed to
         the clinical naming), and are marked label_source = "NMR sheet".
Batch  : pooled QCs differ between runs, so QC-based correction is not possible. ComBat (parametric
         empirical Bayes, inmoose.pycombat) on log-transformed PQN values, with clinical group as a
         protected covariate. Groups present in both runs with >= 5 patients are used as covariates;
         patients in rarer groups are corrected with the same batch parameters.
Usage  : python 01_preprocessing.py [R2_PQN_for_ML.csv R3_PQN_for_ML.csv clinical_ID_check.xlsx OUTDIR]
         (defaults: data/R2_PQN_for_ML.csv, data/R3_PQN_for_ML.csv, data/clinical_ID_check.xlsx, results/tables)
         R2 = batch 1, R3 = batch 2 in the manuscript.
"""
import sys, os
import numpy as np, pandas as pd
from inmoose.pycombat import pycombat_norm

from config import DATA, TABLES
if len(sys.argv) >= 5:
    r2_path, r3_path, clin_path, out = sys.argv[1:5]
else:
    r2_path, r3_path, clin_path, out = DATA/"R2_PQN_for_ML.csv", DATA/"R3_PQN_for_ML.csv", DATA/"clinical_ID_check.xlsx", TABLES
os.makedirs(out, exist_ok=True)
NAME = {"HT+DM": "DM_HT", "HT+CKD": "HT_CKD", "DM+CKD": "DM_CKD"}

r2 = pd.read_csv(r2_path, index_col=0).assign(batch="R2")
r3 = pd.read_csv(r3_path, index_col=0).assign(batch="R3")
meta_cols = ["Sample", "Group", "GroupNo", "runorder"]
mets = [m for m in r2.columns if m in r3.columns and m not in meta_cols + ["batch"]]
df = pd.concat([r2, r3]).reset_index().rename(columns={"row": "row_in_Xal"})
df["KKID"] = df.Sample.astype(str).str.strip()
assert not df.KKID.duplicated().any(), "duplicate IDs across runs"

clin = pd.read_excel(clin_path)
clin["ID"] = clin.ID.astype(str).str.strip()
cl = clin.set_index("ID").Group
df["group_NMR_sheet"] = df.Group.replace(NAME)
df["group_clinical"] = df.KKID.map(cl)
df["Group"] = df.group_clinical.fillna(df.group_NMR_sheet)
df["label_source"] = np.where(df.group_clinical.notna(), "clinical", "NMR sheet")
df["label_changed"] = df.group_clinical.notna() & (df.group_clinical != df.group_NMR_sheet)

# ---- ComBat on log values
X = df[mets].astype(float).copy()
for m in mets:                                    # non-positive (noise-level) values -> half the smallest positive
    pos = X[m][X[m] > 0]
    X.loc[X[m] <= 0, m] = pos.min() / 2
L = np.log(X)
counts = df.groupby(["Group", "batch"]).size().unstack(fill_value=0)
cov_groups = [g for g in counts.index if (counts.loc[g] >= 5).all()]
est = df.Group.isin(cov_groups).values
print("ComBat covariate groups:", cov_groups, "| patients used for estimation:", est.sum(), "of", len(df))

data = L[est].T
cov = pd.get_dummies(df.loc[est, "Group"], drop_first=True).astype(float)
cov.index = data.columns
Lc_est = pycombat_norm(data, df.loc[est, "batch"].values, covar_mod=cov)
Lc = L.copy()
Lc.loc[est] = Lc_est.T.values
# rare groups: apply the same per-batch shift/scale, estimated as the change ComBat made to the healthy group
if (~est).any():
    h = (df.Group == "Healthy").values & est
    for b in ["R2", "R3"]:
        hb = h & (df.batch == b).values
        sb = (~est) & (df.batch == b).values
        if sb.any():
            mu0, sd0 = L[hb].mean(), L[hb].std()
            mu1, sd1 = Lc[hb].mean(), Lc[hb].std()
            Lc.loc[sb] = ((L[sb] - mu0) / sd0 * sd1 + mu1).values
corr = np.exp(Lc)

keep = ["KKID", "Group", "label_source", "group_clinical", "group_NMR_sheet", "label_changed", "batch", "row_in_Xal"]
before = pd.concat([df[keep], X], axis=1)
after = pd.concat([df[keep], corr], axis=1)
before.to_csv(os.path.join(out, "PHAI_R2R3_PQN_merged_before_batchcorrection.csv"), index=False)
after.to_csv(os.path.join(out, "PHAI_R2R3_PQN_ComBat_all.csv"), index=False)
after[after.label_source == "clinical"].to_csv(os.path.join(out, "PHAI_R2R3_PQN_ComBat_clinical_verified.csv"), index=False)
pd.concat([df[keep], np.log(corr)], axis=1).to_csv(os.path.join(out, "PHAI_R2R3_log_ComBat_all.csv"), index=False)

print(pd.crosstab(after.Group, [after.batch, after.label_source]))
print("label changed to clinical:", int(df.label_changed.sum()))

# ---- diagnostics
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
def pca(Lm):
    Z = (Lm - Lm.mean()) / Lm.std()
    return PCA(2).fit(Z).transform(Z), PCA(2).fit(Z).explained_variance_ratio_
fig, ax = plt.subplots(1, 2, figsize=(13, 5.5))
for a, (Lm, t) in zip(ax, [(L, "Before ComBat"), (Lc, "After ComBat (group protected)")]):
    s, v = pca(Lm)
    for b, col in [("R3", "#2a6f97"), ("R2", "#e76f51")]:
        k = (df.batch == b).values
        a.scatter(s[k, 0], s[k, 1], s=8, alpha=.6, color=col, label=f"{b} (n={k.sum()})")
    a.set_title(t); a.set_xlabel(f"PC1 {v[0]*100:.0f}%"); a.set_ylabel(f"PC2 {v[1]*100:.0f}%"); a.legend()
fig.tight_layout(); fig.savefig(os.path.join(out, "batch_PCA_before_after.png"), dpi=110); plt.close(fig)

# batch separability (cross-validated) and group-difference preservation
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import cross_val_score
yb = (df.batch == "R2").astype(int).values
rep = []
for Lm, t in [(L, "before"), (Lc, "after")]:
    Z = ((Lm - Lm.mean()) / Lm.std()).values
    auc = cross_val_score(LogisticRegression(max_iter=2000), Z, yb, cv=5, scoring="roc_auc").mean()
    hz = (df.Group == "Healthy").values
    auc_h = cross_val_score(LogisticRegression(max_iter=2000), Z[hz], yb[hz], cv=5, scoring="roc_auc").mean()
    rep.append(dict(stage=t, batch_AUC_all=round(auc, 3), batch_AUC_healthy_only=round(auc_h, 3)))
rep = pd.DataFrame(rep); print(rep.to_string(index=False)); rep.to_csv(os.path.join(out, "batch_check.csv"), index=False)

# group effect (DM vs Healthy) in each batch, after correction, for a few metabolites
rows = []
for m in ["Glucose", "Creatinine", "Lactate", "Alanine", "Valine", "Citrate", "Leucine"]:
    for b in ["R2", "R3"]:
        k = (df.batch == b).values
        for g in ["DM", "HT", "HT_CKD", "DM_CKD"]:
            gg, hh = k & (df.Group == g).values, k & (df.Group == "Healthy").values
            if gg.sum() >= 5 and hh.sum() >= 5:
                rows.append(dict(metabolite=m, batch=b, group=g, fold_vs_healthy_after=round(np.exp(Lc.loc[gg, m].median() - Lc.loc[hh, m].median()), 2),
                                 fold_vs_healthy_before=round(np.exp(L.loc[gg, m].median() - L.loc[hh, m].median()), 2)))
pd.DataFrame(rows).to_csv(os.path.join(out, "group_effects_check.csv"), index=False)
