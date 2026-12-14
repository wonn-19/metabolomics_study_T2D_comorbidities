"""Medication section of Table 1 (participants with a hospital medication record).

Drug entries come from the parsed record file (Medication_long). Misspelled entries that the parser
left as "other medication" are reclassified first (MFM/Metfomin -> metformin, Pio -> pioglitazone,
losatan -> losartan, Enaril -> enalapril). Each participant is counted once per drug class.
p-values compare the three diabetic groups: chi-square test, or a Fisher-Freeman-Halton exact test
(Monte Carlo, 100,000 permutations) when any expected count is < 5.

Inputs : data/PHAI_4groups_PQN_ComBat.csv (analysed participants), data/PHAI_medication_records.xlsx
Outputs: results/tables/table1_medication.csv
"""
import numpy as np, pandas as pd
from scipy.stats import chi2_contingency
from config import METABOLITES_4GROUPS, MEDICATION, TABLES, DIABETIC

co = pd.read_csv(METABOLITES_4GROUPS, usecols=["Sample", "Label"])
pm = pd.read_excel(MEDICATION, sheet_name="Participant_meds")
lg = pd.read_excel(MEDICATION, sheet_name="Medication_long")
d = co.merge(pm[["CODE"]], left_on="Sample", right_on="CODE")
L = lg[lg.CODE.isin(d.CODE)].copy()

raw = L["Raw entry"].astype(str).str.upper()
FIX = [(r"^\s*(?:METFOMIN|MFM)", "Metformin", "Antidiabetic", "Biguanide"),
       (r"^\s*PIO\b", "Pioglitazone", "Antidiabetic", "TZD"),
       (r"^\s*LOSATAN", "Losartan", "Antihypertensive", "ARB"),
       (r"^\s*ENARIL", "Enalapril", "Antihypertensive", "ACE inhibitor")]
for pat, gen, cls, sub in FIX:
    m = raw.str.contains(pat, regex=True) & (L["Generic name"] != gen)
    L.loc[m, ["Generic name", "Class", "Subclass"]] = [gen, cls, sub]

N = d.groupby("Label").size()[DIABETIC]
def has(gen=(), sub=(), cls=()):
    m = L["Generic name"].isin(gen) | L["Subclass"].isin(sub) | L["Class"].isin(cls)
    return d.CODE.isin(set(L.loc[m, "CODE"]))
ah = L[L.Class == "Antihypertensive"].drop_duplicates(["CODE", "Generic name"])
ah = ah.assign(k=np.where(ah["Generic name"].str.contains(r"\+"), 2, 1)).groupby("CODE").k.sum()   # combination tablet = 2 drugs
n_ah = d.CODE.map(ah).fillna(0)

ROWS = [("Any glucose-lowering drug", has(cls=["Antidiabetic"])),
        ("Metformin", has(gen=["Metformin", "Metformin + glibenclamide"])),
        ("Sulfonylurea", has(sub=["Sulfonylurea", "Biguanide + sulfonylurea"])),
        ("Pioglitazone", has(gen=["Pioglitazone"])), ("Insulin", has(gen=["Insulin"])),
        ("Any antihypertensive drug", has(cls=["Antihypertensive"])), ("One drug", n_ah == 1), ("Two or more drugs", n_ah >= 2),
        ("ACE inhibitor", has(sub=["ACE inhibitor"])), ("ARB", has(sub=["ARB", "ARB + thiazide"])),
        ("ACE inhibitor or ARB", has(sub=["ACE inhibitor", "ARB", "ARB + thiazide"])),
        ("Calcium channel blocker", has(sub=["CCB"])), ("Thiazide diuretic", has(sub=["Thiazide", "ARB + thiazide"])),
        ("Beta-blocker", has(sub=["Beta-blocker"])), ("Other antihypertensive", has(sub=["Alpha-blocker", "Vasodilator", "Unspecified"])),
        ("Statin", has(sub=["Statin"])), ("Fibrate", has(sub=["Fibrate"])), ("Aspirin", has(gen=["Aspirin"]))]

rng = np.random.default_rng(2026); lab = np.repeat([0, 1, 2], N.values)
def chi2_stat(c):
    t = np.vstack([c, N.values - c]).T.astype(float); e = t.sum(1, keepdims=True) * t.sum(0) / t.sum()
    return np.sum(np.where(e > 0, (t - e) ** 2 / np.where(e > 0, e, 1), 0))
def exact_p(k, B=100_000):
    s0 = chi2_stat(np.array(k)); y = np.zeros(N.sum(), bool); y[:sum(k)] = True; hits = 0
    for _ in range(B):
        rng.shuffle(y); hits += chi2_stat(np.bincount(lab[y], minlength=3)) >= s0 - 1e-9
    return (hits + 1) / (B + 1)

out = [dict(Row="Medication record available", Total=int(N.sum()), **{g: int(N[g]) for g in DIABETIC})]
for name, v in ROWS:
    k = [int(v[d.Label == g].sum()) for g in DIABETIC]; t = np.vstack([k, N.values - np.array(k)]).T
    small = (chi2_contingency(t)[3] < 5).any()
    p = exact_p(k) if small else chi2_contingency(t)[1]
    out.append(dict(Row=name, Total=f"{sum(k)} ({100*sum(k)/N.sum():.1f})",
                    **{g: f"{k[i]} ({100*k[i]/N[g]:.1f})" for i, g in enumerate(DIABETIC)},
                    p_value=("<0.001" if p < 0.001 else f"{p:.3f}") + (" (exact)" if small else "")))
pd.DataFrame(out).to_csv(TABLES / "table1_medication.csv", index=False)
print(pd.DataFrame(out).to_string(index=False))
