"""Age- and sex-adjusted comparison of each diabetic group with healthy controls.

Model (one per metabolite, all four groups together):
    log10(metabolite) ~ group (reference = Healthy) + age + sex,  OLS with HC3 robust SEs
Benjamini-Hochberg FDR across the 38 features, separately for each comparison.
Participants with missing measured age are left out (n = 707 of 733).

Inputs : data/PHAI_4groups_PQN_ComBat.csv, data/clinicalIoT_cleaned_imputed_v3.xlsx
Outputs: results/tables/adjusted_regression_vs_healthy.csv
"""
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import false_discovery_control
from config import METABOLITES_4GROUPS, CLINICAL, TABLES, DIABETIC

d = pd.read_csv(METABOLITES_4GROUPS)
mets = [c for c in d.columns if c not in ("Sample", "Label")]
cl = pd.read_excel(CLINICAL, sheet_name="data_corrected_not_imputed").set_index("CODE")
d["Age"] = d.Sample.map(cl.Age); d["Sex"] = d.Sample.map(cl.Sex)
d = d.dropna(subset=["Age", "Sex"])
print("participants in adjusted models:", len(d))

term = 'C(Label, Treatment("Healthy"))[T.{}]'
rows = []
for m in mets:
    v = d[m].astype(float)
    y = np.log10(v.clip(lower=v[v > 0].min() / 2))          # non-positive values -> half the smallest positive
    fit = smf.ols('y ~ C(Label, Treatment("Healthy")) + Age + C(Sex)', data=d.assign(y=y)).fit(cov_type="HC3")
    for g in DIABETIC:
        b = fit.params[term.format(g)]; lo, hi = fit.conf_int().loc[term.format(g)]
        rows.append(dict(Metabolite=m, Comparison=f"{g} vs Healthy", beta_log10=b,
                         pct_difference=100 * (10 ** b - 1), ci_low_pct=100 * (10 ** lo - 1), ci_high_pct=100 * (10 ** hi - 1),
                         p=fit.pvalues[term.format(g)]))
r = pd.DataFrame(rows)
r["FDR"] = r.groupby("Comparison").p.transform(lambda p: false_discovery_control(p.values, method="bh"))
r.sort_values(["Comparison", "p"]).to_csv(TABLES / "adjusted_regression_vs_healthy.csv", index=False)

sig = r[r.FDR < 0.05]
print("features with FDR < 0.05:", sig.groupby("Comparison").size().to_dict())
shared = set.intersection(*[set(sig[sig.Comparison == f"{g} vs Healthy"].Metabolite) for g in DIABETIC])
print("significant in all three diabetic groups:", sorted(shared))
