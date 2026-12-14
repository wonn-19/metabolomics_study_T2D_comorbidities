"""Random forest classification with cross-validated AUC (the manuscript's classification results).

Models (38 log10 metabolite features; 500 trees, balanced class weights, min_samples_leaf = 2,
5-fold stratified CV, seed 42; 95% CI from 1,000 bootstrap resamples of the CV predictions):
  1. all diabetes (DM + DM_HT + DM_CKD) vs Healthy, with and without the glucose signals
  2. each diabetic group vs Healthy, with and without the glucose signals
  3. diabetic groups against one another

Inputs : data/PHAI_4groups_PQN_ComBat.csv
Outputs: results/tables/random_forest_auc.csv, results/figures/roc_diabetes_vs_healthy.png/.pdf
"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import roc_auc_score, roc_curve
from config import METABOLITES_4GROUPS, TABLES, FIGURES, GLUCOSE_SIGNALS, DIABETIC, SEED

d = pd.read_csv(METABOLITES_4GROUPS)
mets = [c for c in d.columns if c not in ("Sample", "Label")]
no_glc = [m for m in mets if m not in GLUCOSE_SIGNALS]
L = np.log10(d[mets].astype(float).clip(lower=1e-9))

def cv_predict(X, y):
    rf = RandomForestClassifier(500, class_weight="balanced", random_state=SEED, n_jobs=-1, min_samples_leaf=2)
    return cross_val_predict(rf, X, y, cv=StratifiedKFold(5, shuffle=True, random_state=SEED), method="predict_proba")[:, 1]

def boot_ci(y, p, B=1000):
    rng = np.random.default_rng(1); a = []
    for _ in range(B):
        i = rng.integers(0, len(y), len(y))
        if len(set(y[i])) == 2: a.append(roc_auc_score(y[i], p[i]))
    return np.percentile(a, [2.5, 97.5])

tasks = [("All diabetes vs Healthy", d.Label.notna(), d.Label != "Healthy")]
tasks += [(f"{g} vs Healthy", d.Label.isin(["Healthy", g]), d.Label == g) for g in DIABETIC]
tasks += [(f"{b} vs {a}", d.Label.isin([a, b]), d.Label == b) for a, b in [("DM", "DM_HT"), ("DM", "DM_CKD"), ("DM_HT", "DM_CKD")]]

rows, curves = [], {}
for name, keep, pos in tasks:
    y = pos[keep].astype(int).values
    for fs, cols in [("38 features", mets), ("without glucose signals", no_glc)]:
        if "Healthy" not in name and fs != "38 features":
            continue
        p = cv_predict(L.loc[keep, cols].values, y); auc = roc_auc_score(y, p); lo, hi = boot_ci(y, p)
        rows.append(dict(Model=name, Features=fs, n_positive=int(y.sum()), n_negative=int((1 - y).sum()), AUC=auc, CI_low=lo, CI_high=hi))
        if name == "All diabetes vs Healthy": curves[fs] = (y, p, auc, lo, hi)
        print(f"{name:26s} {fs:24s} AUC {auc:.2f} ({lo:.2f}-{hi:.2f})")
pd.DataFrame(rows).to_csv(TABLES / "random_forest_auc.csv", index=False)

fig, ax = plt.subplots(figsize=(5.5, 5.5))
for (fs, (y, p, auc, lo, hi)), ls in zip(curves.items(), ["-", "--"]):
    f, t, _ = roc_curve(y, p); ax.plot(f, t, ls=ls, lw=2.2, color="#1F3A5F", label=f"{fs}: AUC {auc:.2f} ({lo:.2f}-{hi:.2f})")
ax.plot([0, 1], [0, 1], ":", color="#999"); ax.set_xlabel("1 - specificity"); ax.set_ylabel("Sensitivity")
ax.set_title("Diabetes vs Healthy (random forest, 5-fold CV)", loc="left", fontsize=11, fontweight="bold")
ax.legend(loc="lower right", frameon=False, fontsize=8.5); ax.set_aspect("equal")
for e in ("png", "pdf"): fig.savefig(FIGURES / f"roc_diabetes_vs_healthy.{e}", dpi=300, bbox_inches="tight")
