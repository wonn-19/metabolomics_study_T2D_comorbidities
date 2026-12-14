#!/usr/bin/env python3
"""
PHAI plasma 1H NMR: targeted metabolite integration on aligned spectra (Xal), PQN-normalised.

Written for batch 2 (run R3); window definitions come from the R3 sheet of the assignment workbook.
Spectra were aligned beforehand in MATLAB with doAlignment (RSPA; see spectral_processing.m).
In the manuscript, R2 = batch 1 and R3 = batch 2.

Inputs : xal_R3.mat (Xal: samples x points), ppm_R3.mat (ppm), Metabolites_confirm_R1_2_3.xlsx (sheet R3)
Steps  : 1. Re-reference the ppm axis so the alpha-glucose H1 doublet (median spectrum) is centred at 5.233 ppm.
         2. Build one integration window per metabolite around its Chenomx-confirmed driver peak (xlsx R3),
            width from the multiplicity, with edges moved to the nearest valley of the median spectrum.
         3. Per sample and per window, correct small residual misalignment (<= +/-0.006 ppm) by matching
            the window to the median template.
         4. Integrate with a local linear baseline between the window edges.
         5. PQN: dilution factors from 0.01-ppm bins of the whole spectrum, applied to the metabolite areas.
Outputs: regions_R3.csv (integration window, method and pooled-QC CV per feature; Table S1),
         metabolites_R3_raw.csv, metabolites_R3_PQN.csv, metabolites_R3_PQN_for_ML.csv,
         sample_QC_R3.csv (PQN factor, glucose shift and exclusion flag per spectrum), R3_windows_check.png
QC     : a spectrum is flagged (and left out of the _for_ML table) if its PQN factor is > 2x or < 0.5x the
         median, or if its glucose re-referencing shift exceeds 0.02 ppm. Pooled QCs from run 769 onwards
         are dropped (unstable).

Usage  : python3 quantify_metabolites.py xal_R3.mat ppm_R3.mat Metabolites_confirm_R1_2_3.xlsx \
             --samples Sample_sheet_1.xlsx [--regions regions_R3.csv] [--out phai_R3_output]
         Re-run with --regions after editing window limits in regions_R3.csv by hand.
"""
import argparse, os, re
import numpy as np, pandas as pd, scipy.io as sio
from scipy.ndimage import uniform_filter1d

GLC_ALPHA = 5.233
HALF_WIDTH = {"s": 0.005, "d": 0.010, "t": 0.012, "st": 0.012, "q": 0.014, "dd": 0.012,
              "m": 0.015, "broad peak": 0.030}
BROAD_SINGLETS = {"Urea": 0.060}          # exchange-broadened
SNAP = 0.004                              # how far an edge may move to reach a valley (ppm)
MAX_LOCAL_SHIFT = 0.006                   # per-window residual alignment (ppm)
PQN_EXCLUDE = [(-10, 0.5), (4.70, 5.10), (5.50, 6.10), (8.70, 10)]   # TSP, water edge, urea, edge


def load(xal_path, ppm_path):
    X = sio.loadmat(xal_path)["Xal"].astype(np.float64)
    ppm = sio.loadmat(ppm_path)["ppm"].ravel().astype(np.float64)
    return X, ppm


def per_sample_glucose_shift(X, ppm, max_shift=0.03):
    """Shift each whole spectrum so its alpha-glucose doublet matches the median one (integer points)."""
    step = abs(ppm[1] - ppm[0]); ms = int(round(max_shift / step))
    m = np.where((ppm > 5.215) & (ppm < 5.300))[0]
    a, b = m[0], m[-1] + 1
    rs = X.sum(1)
    tpl = np.median(X[:, a:b] / (rs / np.median(rs))[:, None], 0); tpl = tpl - tpl.mean()
    shifts = np.zeros(X.shape[0], int)
    Xs = np.empty_like(X)
    for i in range(X.shape[0]):
        best, bs = -np.inf, 0
        for s in range(-ms, ms + 1):
            seg = X[i, a + s:b + s]
            c = np.dot(seg - seg.mean(), tpl) / (np.linalg.norm(seg - seg.mean()) + 1e-12)
            if c > best:
                best, bs = c, s
        shifts[i] = bs
        Xs[i] = np.roll(X[i], -bs)
        if bs > 0: Xs[i, -bs:] = X[i, -1]
        elif bs < 0: Xs[i, :-bs] = X[i, 0]
    return Xs, shifts * step


def glucose_offset(ppm, med):
    m = (ppm > 5.20) & (ppm < 5.32)
    pw, yw = ppm[m], uniform_filter1d(med[m], 3)
    pk = [i for i in range(1, len(yw) - 1) if yw[i] > yw[i - 1] and yw[i] >= yw[i + 1]]
    pk = sorted(pk, key=lambda i: yw[i], reverse=True)
    a = pw[pk[0]]
    b = next(pw[i] for i in pk[1:] if 0.004 < abs(pw[i] - a) < 0.009)   # J ~ 3.8 Hz
    return (a + b) / 2 - GLC_ALPHA


def read_r3(xlsx):
    df = pd.read_excel(xlsx, "R3", header=None).iloc[1:]
    rows = []
    for _, r in df.iterrows():
        if pd.isna(r[0]):
            break                                      # confirmed list ends at the first empty row
        if pd.isna(r[2]):
            continue
        d = float(r[2])
        ms = re.findall(r"(\d+[.,]\d+)\s*\(\s*([a-z ]+?)\s*\)", str(r[1]))
        mult = min(ms, key=lambda m: abs(float(m[0].replace(",", ".")) - d))[1] if ms else "s"
        note = str(r[3]).strip() if isinstance(r[3], str) else ""
        rows.append(dict(metabolite=str(r[0]).strip(), driver_ppm=d, multiplicity=mult, note=note))
    return pd.DataFrame(rows)


# Manual window corrections (ppm on the alpha-glucose 5.233 axis), decided from R3_windows_check.png
OVERRIDES = {
    "Citrate":           (2.508, 2.550, "both lines of the 2.53 doublet (J ~16 Hz); auto window sat in the valley"),
    "Methanol":          (3.350, 3.364, "methanol singlet is the sharp peak at 3.357"),
    "Theophylline":      (3.364, 3.372, "no peak resolved from methanol - noise level, consider dropping"),
    "Gly B":             (2.048, 2.075, "trimmed so it no longer contains the GlycA peak (2.035)"),
    "Allylic CH\u2082":  (1.965, 2.022, "trimmed to stop at GlycA"),
    "Trimethyaminel N-oxide": (3.250, 3.270, "TMAO singlet at 3.257 (same peak as in the original MATLAB TMAO region)"),
    "Choline":           (3.201, 3.218, "choline N(CH3)3 region as in the original MATLAB window (includes lipoprotein-bound choline)"),
    "Acetone":           (2.215, 2.229, "acetone singlet at 2.222"),
    "3-Hydroxybutyrate": (2.244, 2.270, "2.25 dd lines at 2.252/2.263, clear of acetone"),
}
# Pooled QCs are used only up to run 768 (user decision 2026-10-31): the QC spectra after that are
# unstable, while the patient spectra in those runs match the earlier runs and are kept.
UNRELIABLE_FROM_RUN = 769

# Metabolites removed from the final table (user decision 2026-10-31: keep Choline, TMAO, Glycine, Leucine)
DROP = ["O-phosphocholine", "Betaine", "Caffeine", "Lysine"]

REVIEW = {
    "Isoleucine": "window 0.94-0.96 is where the leucine methyl doublets sit; isoleucine's isolated doublet is ~1.00 - please check in Chenomx",
    "Leucine": "1.65-1.75 multiplets overlap lysine; Leucine and Lysine windows are nearly identical",
    "Lysine": "overlaps leucine (see Leucine)",
    "Alpha-ketoglutarate": "window contains the succinate singlet (2.40)",
    "Succinate": "overlaps alpha-ketoglutarate",
    "Choline": "integrates free + lipoprotein-bound choline (total choline-containing signal at 3.20-3.22)",
    "Trimethyaminel N-oxide": "3.257 singlet; betaine (3.25) can overlap here in plasma",
    "Guanidoacetate": "no clear peak at the driver",
    "myo-inositol": "wide, mostly flat window; overlaps N-methylhydantoin",
    "N-methylhydantoin": "no clear peak (very low)",
}
PEAK_SEARCH = 0.012     # how far from the Chenomx driver ppm the real peak may sit (ppm)
MAX_HALF = 0.012        # max distance from the outer peak to a window edge (ppm)


def local_max(y):
    return np.where((y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:]))[0] + 1


def walk_to_valley(y, i, direction, max_pts):
    """From index i, step in `direction` while the spectrum keeps falling; stop at the valley."""
    j = i
    for _ in range(max_pts):
        k = j + direction
        if k <= 0 or k >= len(y) - 1 or y[k] > y[j]:
            break
        j = k
    return j


def _make_regions(meta, ppm, med, search):
    y = uniform_filter1d(med, 5)
    step = abs(ppm[1] - ppm[0])
    pk_all = local_max(y)
    out = []
    for _, r in meta.iterrows():
        c, mult = r.driver_ppm, r.multiplicity
        broad = mult == "broad peak" or r.metabolite in BROAD_SINGLETS
        if broad:
            w = BROAD_SINGLETS.get(r.metabolite, HALF_WIDTH["broad peak"])
            out.append((round(c - w, 4), round(c + w, 4), c, 0.0, "fixed broad window"))
            continue
        # 1) nearest prominent peak to the driver
        rad = search if mult == "s" else max(search, 0.012)
        cand = [i for i in pk_all if abs(ppm[i] - c) <= rad]
        if not cand:
            w = HALF_WIDTH.get(mult, 0.010)
            out.append((round(c - w, 4), round(c + w, 4), c, 0.0, "no peak found - fixed window"))
            continue
        hmax = max(y[i] for i in cand)
        cand = [i for i in cand if y[i] >= 0.25 * hmax] if mult != "s" else cand
        ip = min(cand, key=lambda i: abs(ppm[i] - c) / max(y[i] / hmax, 1e-6) ** 0.15)
        peaks = [ip]
        # 2) for multiplets, add neighbouring lines of similar height within the J range
        if mult in ("d", "t", "dd", "q", "m", "st"):
            span = {"d": 0.014, "t": 0.016, "st": 0.016, "dd": 0.020, "q": 0.022, "m": 0.025}[mult]
            for i in pk_all:
                if i != ip and abs(ppm[i] - ppm[ip]) <= span and 0.3 * y[ip] <= y[i] <= 3 * y[ip]:
                    peaks.append(i)
            if mult == "d" and len(peaks) > 2:     # keep the partner closest in height
                part = min(peaks[1:], key=lambda i: abs(np.log(y[i] / y[ip])) + abs(ppm[i] - ppm[ip]) * 50)
                peaks = [ip, part]
        a, b = min(peaks), max(peaks)
        mp = int(MAX_HALF / step)
        lo_i = walk_to_valley(y, a, -1, mp); hi_i = walk_to_valley(y, b, +1, mp)
        lo, hi = sorted((ppm[lo_i], ppm[hi_i]))
        centre = float(np.mean(ppm[peaks]))
        out.append((round(lo, 4), round(hi, 4), round(centre, 4), round(centre - c, 4),
                    f"{len(peaks)} line(s) found"))
    meta = meta.copy()
    meta["lo_ppm"], meta["hi_ppm"], meta["found_centre_ppm"], meta["offset_from_driver"], meta["window_note"] = zip(*out)
    return meta


def make_regions(meta, ppm, med):
    """Two passes: find the systematic offset between the Chenomx driver list and this axis using
    the clear peaks, then search again tightly around the offset-corrected drivers."""
    first = _make_regions(meta, ppm, med, PEAK_SEARCH)
    strong = first[(first.window_note == "2 line(s) found") & (first.multiplicity == "d") & (first.note == "")]
    sys_off = float(np.median(strong.offset_from_driver))
    print(f"Chenomx driver list vs this axis: systematic offset {sys_off:+.4f} ppm (corrected before peak search)")
    m2 = meta.copy(); m2["driver_ppm"] = meta.driver_ppm + sys_off
    reg = _make_regions(m2, ppm, med, 0.006)
    reg.insert(1, "driver_ppm_chenomx", meta.driver_ppm.values)
    reg = reg.rename(columns={"driver_ppm": "driver_ppm_corrected"})
    reg["offset_from_driver"] = (reg.found_centre_ppm - reg.driver_ppm_corrected).round(4)
    for name, (lo, hi, why) in OVERRIDES.items():
        m = reg.metabolite == name
        if m.any():
            reg.loc[m, ["lo_ppm", "hi_ppm"]] = lo, hi
            reg.loc[m, "window_note"] = "manual: " + why
    reg["review"] = reg.metabolite.map(REVIEW).fillna("")
    return reg[~reg.metabolite.isin(DROP)].reset_index(drop=True)


def flag_overlaps(reg):
    ov = []
    for i, r in reg.iterrows():
        o = [s.metabolite for j, s in reg.iterrows()
             if j != i and s.lo_ppm < r.hi_ppm and s.hi_ppm > r.lo_ppm]
        ov.append("; ".join(o))
    reg["overlaps_with"] = ov
    return reg


def integrate(X, ppm, reg, med):
    step = abs(ppm[1] - ppm[0])
    ms = int(round(MAX_LOCAL_SHIFT / step))
    areas = np.zeros((X.shape[0], len(reg)))
    sums = np.zeros_like(areas)
    shifts = np.zeros_like(areas)
    for k, r in enumerate(reg.itertuples()):
        idx = np.where((ppm >= r.lo_ppm) & (ppm <= r.hi_ppm))[0]
        if len(idx) < 3:
            areas[:, k] = np.nan
            continue
        a, b = idx[0], idx[-1] + 1
        tpl = med[a:b] - med[a:b].mean()
        broad = r.multiplicity == "broad peak" or r.metabolite in BROAD_SINGLETS
        for i in range(X.shape[0]):
            best, bs = -np.inf, 0
            if not broad:
                for s in range(-ms, ms + 1):
                    if a + s < 0 or b + s > X.shape[1]:
                        continue
                    seg = X[i, a + s:b + s]
                    c = np.dot(seg - seg.mean(), tpl)
                    if c > best:
                        best, bs = c, s
            seg = X[i, a + bs:b + bs]
            sums[i, k] = seg.sum() * step                       # plain sum
            base = np.linspace(seg[:3].mean(), seg[-3:].mean(), len(seg))
            areas[i, k] = (seg - base).sum() * step             # above a local linear baseline
            shifts[i, k] = bs * step
    return areas, sums, shifts


def pqn_factors(X, ppm, binw=0.01):
    keep = np.ones_like(ppm, bool)
    for lo, hi in PQN_EXCLUDE:
        keep &= ~((ppm >= lo) & (ppm <= hi))
    edges = np.arange(0.5, 8.7 + binw, binw)
    cols = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = keep & (ppm >= lo) & (ppm < hi)
        if m.sum() > 5:
            cols.append(X[:, m].sum(1))
    B = np.clip(np.column_stack(cols), 0, None)
    ref = np.median(B, 0)
    use = ref > np.percentile(ref, 25)
    q = B[:, use] / ref[use]
    return np.nanmedian(q, 1)


def plot(X, ppm, reg, med, path):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    q5, q95 = np.percentile(X, [5, 95], axis=0)
    n = len(reg); nc = 6; nr = int(np.ceil(n / nc))
    fig, axes = plt.subplots(nr, nc, figsize=(24, 3.3 * nr)); axes = axes.ravel()
    for ax, r in zip(axes, reg.itertuples()):
        pad = max(0.04, (r.hi_ppm - r.lo_ppm) * 0.6)
        m = (ppm > r.lo_ppm - pad) & (ppm < r.hi_ppm + pad)
        ax.fill_between(ppm[m], q5[m], q95[m], color="0.85", lw=0)
        ax.plot(ppm[m], med[m], "k", lw=0.8)
        ax.axvspan(r.lo_ppm, r.hi_ppm, color="tab:orange" if not r.overlaps_with else "tab:red", alpha=0.3)
        ax.axvline(r.driver_ppm_corrected, color="tab:blue", lw=0.6, ls="--")
        ax.set_xlim(r.hi_ppm + pad, r.lo_ppm - pad); ax.set_yticks([])
        t = f"{r.metabolite} [{r.multiplicity}]  {r.lo_ppm:.3f}-{r.hi_ppm:.3f}"
        if r.note: t += f"\n({r.note})"
        if r.overlaps_with: t += f"\noverlaps: {r.overlaps_with}"
        ax.set_title(t, fontsize=7.5); ax.tick_params(labelsize=6)
    for ax in axes[n:]: ax.axis("off")
    fig.suptitle("R3 windows after re-referencing to alpha-glucose 5.233 ppm. Blue dashed = Chenomx driver peak; "
                 "orange = window; red = window overlaps another; grey = 5-95% of all spectra", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.985]); fig.savefig(path, dpi=85); plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("xal"); ap.add_argument("ppm"); ap.add_argument("xlsx")
    ap.add_argument("--regions", help="edited regions_R3.csv to use instead of automatic windows")
    ap.add_argument("--out", default="phai_R3_output")
    ap.add_argument("--samples", help="Sample_sheet xlsx (run order = row order of Xal)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    X, ppm = load(a.xal, a.ppm)
    X, gshift = per_sample_glucose_shift(X, ppm)
    print(f"Per-sample glucose referencing: {np.sum(np.abs(gshift) > 0.003)} spectra moved by > 0.003 ppm "
          f"(range {gshift.min():+.4f} to {gshift.max():+.4f})")
    rs = X.sum(1)
    med0 = np.median(X / (rs / np.median(rs))[:, None], 0)
    off = glucose_offset(ppm, med0)
    ppm = ppm - off
    print(f"Re-referenced: alpha-glucose was at {GLC_ALPHA + off:.4f}; axis shifted by {-off:+.4f} ppm")

    f = pqn_factors(X, ppm)
    Xn = X / f[:, None]
    med = np.median(Xn, 0)

    if a.regions:
        reg = pd.read_csv(a.regions)
    else:
        reg = make_regions(read_r3(a.xlsx), ppm, med)
    reg = flag_overlaps(reg)
    reg.to_csv(os.path.join(a.out, "regions_R3.csv"), index=False)

    lin, sums, shifts = integrate(Xn, ppm, reg, med)    # PQN applied before integration (same result, cleaner template)
    # Integration method per metabolite: broad bands -> plain sum; otherwise the method with the lower
    # coefficient of variation in the pooled QCs of the reliable runs (if the sample sheet is given).
    broad = np.array([(r.multiplicity == "broad peak") or (r.metabolite in BROAD_SINGLETS) for r in reg.itertuples()])
    use_sum = broad.copy()
    cv_lin = cv_sum = np.full(len(reg), np.nan)
    if a.samples:
        grp = pd.read_excel(a.samples).iloc[:, 3].astype(str).values
        qmask = (grp == "QC") & (np.arange(1, X.shape[0] + 1) < UNRELIABLE_FROM_RUN)
        def cv(M):
            m = M[qmask].mean(0)
            return np.where(m > 0, M[qmask].std(0) / np.where(m > 0, m, 1) * 100, np.inf)
        cv_lin, cv_sum = cv(lin), cv(sums)
        use_sum = broad | (cv_sum < cv_lin)
    areas = np.where(use_sum[None, :], sums, lin)
    reg["integration"] = np.where(use_sum, "sum", "local baseline")
    reg["QC_CV_percent"] = np.round(np.where(use_sum, cv_sum, cv_lin), 1)
    reg.to_csv(os.path.join(a.out, "regions_R3.csv"), index=False)
    raw = areas * f[:, None]
    names = reg.metabolite.tolist()
    rows = pd.Index(np.arange(1, X.shape[0] + 1), name="row")
    ids = pd.DataFrame(index=rows)
    if a.samples:
        sh = pd.read_excel(a.samples)
        sh.columns = ["batch_pos", "runorder", "Sample", "Group", "GroupNo"]
        if len(sh) != X.shape[0]:
            raise SystemExit(f"Sample sheet has {len(sh)} rows but Xal has {X.shape[0]}")
        ids = sh.set_index(pd.Index(sh.runorder.values, name="row"))[["Sample", "Group", "GroupNo"]]
    raw_df = pd.concat([ids, pd.DataFrame(raw, index=rows, columns=names)], axis=1)
    pqn_df = pd.concat([ids, pd.DataFrame(areas, index=rows, columns=names)], axis=1)
    raw_df.to_csv(os.path.join(a.out, "metabolites_R3_raw.csv"))
    pqn_df.to_csv(os.path.join(a.out, "metabolites_R3_PQN.csv"))

    medf = np.median(f)
    qc = pd.DataFrame(dict(row=rows, glucose_ref_shift_ppm=np.round(gshift, 4), pqn_factor=f.round(4), total_signal_rel=(rs / np.median(rs)).round(3),
                           n_negative_areas=(areas < 0).sum(1),
                           max_local_shift_ppm=np.abs(shifts).max(1).round(4)))
    flags = []
    for fi, gi in zip(f, gshift):
        fl = []
        if fi > 2 * medf or fi < 0.5 * medf: fl.append("unusual PQN factor")
        if abs(gi) > 0.02: fl.append("large glucose shift - check alignment")
        flags.append("; ".join(fl))
    qc["flag"] = flags
    qc = pd.concat([ids.reset_index(drop=True), qc], axis=1)
    if a.samples:   # drop the pooled QCs after run 768 from every output table
        late_qc = (pqn_df.Group == "QC").values & (np.arange(1, X.shape[0] + 1) >= UNRELIABLE_FROM_RUN)
        pqn_df, raw_df, qc = pqn_df[~late_qc], raw_df[~late_qc], qc[~late_qc]
        pqn_df.to_csv(os.path.join(a.out, "metabolites_R3_PQN.csv"))
        raw_df.to_csv(os.path.join(a.out, "metabolites_R3_raw.csv"))
        print(f"Removed {late_qc.sum()} pooled QCs after run {UNRELIABLE_FROM_RUN - 1}")
    qc.to_csv(os.path.join(a.out, "sample_QC_R3.csv"), index=False)
    if a.samples:   # analysis-ready table: no QC, no flagged spectra
        keep = (pqn_df.Group != "QC").values & (qc.flag == "").values
        pqn_df[keep].to_csv(os.path.join(a.out, "metabolites_R3_PQN_for_ML.csv"))
        print(f"for_ML table: {keep.sum()} samples (removed {(pqn_df.Group == 'QC').sum()} QC, "
              f"{((qc.flag != '').values & (pqn_df.Group != 'QC').values).sum()} flagged)")

    plot(Xn, ppm, reg, med, os.path.join(a.out, "R3_windows_check.png"))
    neg = (areas < 0).mean(0)
    print(f"{len(names)} metabolites x {X.shape[0]} samples written to {os.path.abspath(a.out)}")
    print("Windows overlapping another metabolite:", (reg.overlaps_with != "").sum())
    print("Metabolites with >10% negative areas:", [n for n, v in zip(names, neg) if v > 0.10])


if __name__ == "__main__":
    main()
