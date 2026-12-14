#!/usr/bin/env python3
"""
PCA and PLS-DA of the PHAI 4-group (Healthy, DM, DM_HT, DM_CKD) R2+R3 dataset,
exported in two figure styles: SIMCA-like and R/ggplot2-like.

Input : MetaboAnalyst file MA_DM_4groups_R2R3.csv (Sample, Label, metabolites; PQN + ComBat values)
Prep  : log10 -> mean-centring + unit-variance (auto) scaling, same as the MetaboAnalyst/statistics settings.
PLS-DA: SIMCA-type, Y = dummy matrix (UV-scaled), NIPALS PLS2 (sklearn PLSRegression),
        7-fold cross-validation (SIMCA default 7 groups), components chosen by Q2(cum),
        200-permutation test, VIP with jack-knife 95% CI from the CV rounds.
Usage : python 05_pca_plsda_4groups.py [INPUT.csv OUTDIR exclude_ids.txt]
        defaults: data/PHAI_4groups_PQN_ComBat.csv, results/, no exclusions
        (exclude_ids.txt = one Sample ID per line, e.g. data/excluded_spectra.txt)
Note  : the manuscript PLS-DA/OPLS-DA figures were made in MetaboAnalyst 6.0; this script is an
        open-source equivalent with the same scaling.
"""
import sys, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.cross_decomposition import PLSRegression
from sklearn.model_selection import StratifiedKFold

from config import METABOLITES_4GROUPS, RESULTS
inp = sys.argv[1] if len(sys.argv) > 1 else METABOLITES_4GROUPS
out = sys.argv[2] if len(sys.argv) > 2 else RESULTS / "pca_plsda"
EXCL = set(open(sys.argv[3]).read().split()) if len(sys.argv) > 3 else set()  # optional file of Sample IDs to exclude
os.makedirs(out, exist_ok=True)
GROUPS = ["Healthy", "DM", "DM_HT", "DM_CKD"]
COL = {"Healthy": "#1f3a5f", "DM": "#2a9d8f", "DM_HT": "#e9b44c", "DM_CKD": "#e76f51"}  # navy, teal, gold, coral
MARK = {"Healthy": "o", "DM": "s", "DM_HT": "^", "DM_CKD": "D"}
plt.rcParams.update({"font.family": "DejaVu Sans", "savefig.dpi": 300, "figure.dpi": 110})

d = pd.read_csv(inp)
d = d[d.Label.isin(GROUPS) & ~d.Sample.isin(EXCL)].reset_index(drop=True)
print("excluded:", sorted(EXCL))
mets = [c for c in d.columns if c not in ("Sample", "Label")]
X0 = np.log10(d[mets].astype(float).clip(lower=d[mets][d[mets] > 0].min().min() / 2))
mu, sd = X0.mean(), X0.std(ddof=1)
X = ((X0 - mu) / sd).values
y = d.Label.values
n, k = X.shape
SSX = (X ** 2).sum()
counts = {g: int((y == g).sum()) for g in GROUPS}
print("n =", n, "metabolites =", k, counts)

def hotelling_radii(t1, t2, alpha=0.95):
    """SIMCA Hotelling's T2 ellipse (2 components) half-axes."""
    m = len(t1)
    f = stats.f.ppf(alpha, 2, m - 2)
    c = 2 * (m - 1) / (m - 2) * f  # T2crit used for the model observations (SIMCA score plot)
    return np.sqrt(np.var(t1, ddof=1) * c), np.sqrt(np.var(t2, ddof=1) * c)

def group_ellipse(ax, xy, color, alpha=0.95, fill=True):
    """ggplot2 stat_ellipse-like: normal 95% data ellipse per group."""
    cov = np.cov(xy.T); mean = xy.mean(0)
    vals, vecs = np.linalg.eigh(cov)
    order = vals.argsort()[::-1]; vals, vecs = vals[order], vecs[:, order]
    ang = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
    r = np.sqrt(stats.chi2.ppf(alpha, 2))
    w, h = 2 * r * np.sqrt(vals)
    if fill:
        ax.add_patch(Ellipse(mean, w, h, angle=ang, facecolor=color, alpha=0.12, edgecolor="none"))
    ax.add_patch(Ellipse(mean, w, h, angle=ang, facecolor="none", edgecolor=color, lw=1.4))

# ----------------------------------------------------------------- PCA
NPC = 5
pca = PCA(NPC).fit(X)
T = pca.transform(X); P = pca.components_.T
r2x = pca.explained_variance_ratio_
def pca_q2(X, a, folds=7, seed=1):
    rng = np.random.RandomState(seed); idx = rng.permutation(len(X)); press = 0
    for f in range(folds):
        te = idx[f::folds]; tr = np.setdiff1d(idx, te)
        p = PCA(a).fit(X[tr]); Xt = X[te] - p.mean_
        rec = Xt @ p.components_.T @ p.components_
        press += ((Xt - rec) ** 2).sum()
    return 1 - press / SSX
q2_pca = [pca_q2(X, a) for a in range(1, NPC + 1)]

# ----------------------------------------------------------------- PLS-DA
Yd = pd.get_dummies(pd.Categorical(y, categories=GROUPS)).values.astype(float)
ymu, ysd = Yd.mean(0), Yd.std(0, ddof=1)
Y = (Yd - ymu) / ysd
SSY = (Y ** 2).sum()
skf = StratifiedKFold(7, shuffle=True, random_state=1)
splits = list(skf.split(X, y))

def fit_stats(X, Y, ncomp, splits):
    m = PLSRegression(ncomp, scale=False).fit(X, Y)
    r2y = 1 - ((Y - m.predict(X)) ** 2).sum() / (Y ** 2).sum()
    pred = np.zeros_like(Y)
    for tr, te in splits:
        mm = PLSRegression(ncomp, scale=False).fit(X[tr], Y[tr]); pred[te] = mm.predict(X[te])
    q2 = 1 - ((Y - pred) ** 2).sum() / (Y ** 2).sum()
    return m, r2y, q2, pred

summ = []
for a in range(1, 8):
    _, r2y, q2, _ = fit_stats(X, Y, a, splits)
    summ.append((a, r2y, q2))
summ = pd.DataFrame(summ, columns=["components", "R2Y_cum", "Q2_cum"])
# SIMCA autofit-like: add a component only while Q2(cum) rises by >= 0.01 ; at least 2 for plotting
A = 1
for i in range(1, len(summ)):
    if summ.Q2_cum[i] - summ.Q2_cum[i - 1] >= 0.01: A = i + 1
    else: break
A = max(A, 2)
pls, R2Y, Q2, cvpred = fit_stats(X, Y, A, splits)
Tp = pls.x_scores_; Pp = pls.x_loadings_; W = pls.x_weights_; Cq = pls.y_loadings_
r2x_pls = np.array([((np.outer(Tp[:, a], Pp[:, a])) ** 2).sum() / SSX for a in range(A)])
print(f"PLS-DA: {A} components, R2X(cum)={r2x_pls.sum():.3f}, R2Y(cum)={R2Y:.3f}, Q2(cum)={Q2:.3f}")

def vip(T, W, Q):
    ssa = np.array([(T[:, a] ** 2).sum() * (Q[:, a] ** 2).sum() for a in range(T.shape[1])])
    Wn = W / np.linalg.norm(W, axis=0)
    return np.sqrt(W.shape[0] * (Wn ** 2 @ ssa) / ssa.sum())
VIP = vip(Tp, W, Cq)
vip_cv = []
for tr, te in splits:
    mm = PLSRegression(A, scale=False).fit(X[tr], Y[tr]); vip_cv.append(vip(mm.x_scores_, mm.x_weights_, mm.y_loadings_))
vip_cv = np.array(vip_cv)
# jack-knife SE = sqrt((g-1)/g * sum((v_i - mean)^2))
vip_se = np.sqrt((len(splits) - 1) / len(splits) * ((vip_cv - vip_cv.mean(0)) ** 2).sum(0))
vip_ci = stats.t.ppf(0.975, len(splits) - 1) * vip_se

# CV class prediction (misclassification table)
cv_class = np.array(GROUPS)[(cvpred * ysd + ymu).argmax(1)]
mis = pd.crosstab(pd.Series(y, name="Actual"), pd.Series(cv_class, name="Predicted (7-fold CV)")).reindex(index=GROUPS, columns=GROUPS, fill_value=0)
mis["Correct %"] = [round(100 * mis.loc[g, g] / mis.loc[g, GROUPS].sum(), 1) for g in GROUPS]
cv_acc = (cv_class == y).mean()
print(mis); print("CV accuracy", round(cv_acc, 3))

# permutation test (SIMCA "Validate model")
NPERM = 200
rng = np.random.RandomState(7)
perm = []
for i in range(NPERM):
    yp = rng.permutation(y)
    Ypd = pd.get_dummies(pd.Categorical(yp, categories=GROUPS)).values.astype(float)
    Yp = (Ypd - ymu) / ysd
    corr = np.mean([np.corrcoef(Yd[:, j], Ypd[:, j])[0, 1] for j in range(len(GROUPS))])
    sp = list(StratifiedKFold(7, shuffle=True, random_state=1).split(X, yp))
    _, r2p, q2p, _ = fit_stats(X, Yp, A, sp)
    perm.append((abs(corr), r2p, q2p))
perm = pd.DataFrame(perm, columns=["corr_with_original_Y", "R2Y", "Q2"])
p_q2 = (1 + (perm.Q2 >= Q2).sum()) / (NPERM + 1)
p_r2 = (1 + (perm.R2Y >= R2Y).sum()) / (NPERM + 1)
allc = np.r_[1.0, perm.corr_with_original_Y]
b_r2 = np.polyfit(allc, np.r_[R2Y, perm.R2Y], 1); b_q2 = np.polyfit(allc, np.r_[Q2, perm.Q2], 1)
print(f"permutation: R2Y intercept {b_r2[1]:.3f}, Q2 intercept {b_q2[1]:.3f}, p(Q2)={p_q2:.4f}")

# ================================================================= SIMCA-style figures
def simca_axes(ax):
    ax.axhline(0, color="#8c8c8c", lw=0.7, zorder=0); ax.axvline(0, color="#8c8c8c", lw=0.7, zorder=0)
    for s in ax.spines.values(): s.set_color("#5a5a5a"); s.set_linewidth(0.8)
    ax.tick_params(labelsize=9, direction="out")
    ax.set_facecolor("white")

def simca_footer(fig, text):
    fig.text(0.01, 0.01, text, fontsize=8, color="#333333", ha="left", va="bottom")

def simca_scores(T, r2, title, fname, footer, ylab="t[2]", xlab="t[1]"):
    fig, ax = plt.subplots(figsize=(7.2, 5.8))
    for g in GROUPS:
        k = y == g
        ax.scatter(T[k, 0], T[k, 1], s=16, color=COL[g], marker=MARK[g], edgecolor="white", lw=0.3, label=f"{g} (n={k.sum()})", zorder=3)
    a, b = hotelling_radii(T[:, 0], T[:, 1])
    ax.add_patch(Ellipse((0, 0), 2 * a, 2 * b, facecolor="none", edgecolor="black", lw=1.0, zorder=2))
    lim = max(abs(T[:, 0]).max(), a) * 1.08; limy = max(abs(T[:, 1]).max(), b) * 1.08
    ax.set_xlim(-lim, lim); ax.set_ylim(-limy, limy)
    simca_axes(ax); ax.set_xlabel(xlab, fontsize=10); ax.set_ylabel(ylab, fontsize=10)
    fig.suptitle(title, x=0.01, ha="left", fontsize=11, fontweight="bold")
    ax.set_title("Scores Comp. 1 vs Comp. 2, colored by class", loc="left", fontsize=9, color="#444")
    ax.legend(fontsize=8, frameon=True, loc="upper right", edgecolor="#bbbbbb", fancybox=False)
    simca_footer(fig, footer)
    fig.tight_layout(rect=(0, 0.06, 1, 1)); fig.savefig(os.path.join(out, fname)); plt.close(fig)
    return a, b

ea, eb = simca_scores(T, r2x, "PCA — 4 groups (R2+R3, n=%d)" % n, "SIMCA_PCA_scores_t1_t2.png",
             f"R2X[1] = {r2x[0]:.3f}    R2X[2] = {r2x[1]:.3f}    R2X(cum, 5 comp) = {r2x.sum():.3f}    Q2(cum, 5 comp) = {q2_pca[-1]:.3f}\n"
             "Ellipse: Hotelling's T2 (95%)    log10, UV-scaled")
simca_scores(Tp, r2x_pls, "PLS-DA — 4 groups (R2+R3, n=%d)" % n, "SIMCA_PLSDA_scores_t1_t2.png",
             f"R2X[1] = {r2x_pls[0]:.3f}    R2X[2] = {r2x_pls[1]:.3f}    {A} comp:  R2X(cum) = {r2x_pls.sum():.3f}   R2Y(cum) = {R2Y:.3f}   "
             f"Q2(cum) = {Q2:.3f}\nEllipse: Hotelling's T2 (95%)")

def simca_loadings(Lx, Ly, labels, xlab, ylab, title, fname, extra=None):
    fig, ax = plt.subplots(figsize=(7.6, 6.2))
    ax.scatter(Lx, Ly, s=18, color="#2f6db5", zorder=3)
    for xi, yi, t in zip(Lx, Ly, labels): ax.annotate(t, (xi, yi), fontsize=6.5, xytext=(3, 2), textcoords="offset points", color="#1a1a1a")
    if extra is not None:
        for (xi, yi, t) in extra:
            ax.scatter(xi, yi, s=46, color="#c0392b", marker="s", zorder=4)
            ax.annotate(t, (xi, yi), fontsize=8, fontweight="bold", color="#c0392b", xytext=(4, 3), textcoords="offset points")
    simca_axes(ax); ax.set_xlabel(xlab); ax.set_ylabel(ylab)
    fig.suptitle(title, x=0.01, ha="left", fontsize=11, fontweight="bold")
    fig.tight_layout(); fig.savefig(os.path.join(out, fname)); plt.close(fig)

simca_loadings(P[:, 0], P[:, 1], mets, "p[1]", "p[2]", "PCA loadings p[1]/p[2]", "SIMCA_PCA_loadings_p1_p2.png")
Ws = W @ np.linalg.inv(Pp.T @ W)  # w* (SIMCA)
simca_loadings(Ws[:, 0], Ws[:, 1], mets, "w*c[1]", "w*c[2]", "PLS-DA loadings w*c[1]/w*c[2] (red = classes, c)", "SIMCA_PLSDA_loadings_wc1_wc2.png",
               extra=[(Cq[j, 0] * np.abs(Ws[:, :2]).max() / np.abs(Cq[:, :2]).max(), Cq[j, 1] * np.abs(Ws[:, :2]).max() / np.abs(Cq[:, :2]).max(), g) for j, g in enumerate(GROUPS)])

o = np.argsort(VIP)[::-1]
fig, ax = plt.subplots(figsize=(11, 4.8))
ax.bar(range(k), VIP[o], color=["#2f6db5" if v >= 1 else "#9bb7dc" for v in VIP[o]], yerr=vip_ci[o], capsize=2, error_kw=dict(lw=0.7, ecolor="#333"))
ax.axhline(1, color="#c0392b", lw=0.9, ls="--")
ax.set_xticks(range(k)); ax.set_xticklabels(np.array(mets)[o], rotation=75, ha="right", fontsize=7.5)
ax.set_ylabel(f"VIP[{A}]"); simca_axes(ax); ax.axvline(0, alpha=0)
fig.suptitle(f"PLS-DA variable importance (VIP), {A} components — bars: jack-knife 95% CI", x=0.01, ha="left", fontsize=11, fontweight="bold")
fig.tight_layout(); fig.savefig(os.path.join(out, "SIMCA_PLSDA_VIP.png")); plt.close(fig)

fig, ax = plt.subplots(figsize=(7, 5.4))
ax.scatter(perm.corr_with_original_Y, perm.R2Y, s=16, color="#2ca02c", label="R2", zorder=3)
ax.scatter(perm.corr_with_original_Y, perm.Q2, s=16, color="#1f4fbf", marker="s", label="Q2", zorder=3)
ax.scatter([1], [R2Y], s=40, color="#2ca02c", zorder=4); ax.scatter([1], [Q2], s=40, color="#1f4fbf", marker="s", zorder=4)
xx = np.array([0, 1])
ax.plot(xx, np.polyval(b_r2, xx), color="#2ca02c", ls="--", lw=1); ax.plot(xx, np.polyval(b_q2, xx), color="#1f4fbf", ls="--", lw=1)
simca_axes(ax); ax.set_xlim(-0.05, 1.05); ax.set_xlabel("Correlation between permuted and original Y"); ax.set_ylabel("R2Y / Q2")
ax.legend(fontsize=9, edgecolor="#bbbbbb", fancybox=False)
fig.suptitle(f"PLS-DA permutation test ({NPERM} permutations, {A} components)", x=0.01, ha="left", fontsize=11, fontweight="bold")
simca_footer(fig, f"Intercepts: R2 = (0.0, {b_r2[1]:.3f}),  Q2 = (0.0, {b_q2[1]:.3f})    p(Q2) = {p_q2:.4f}   p(R2Y) = {p_r2:.4f}")
fig.tight_layout(rect=(0, 0.05, 1, 1)); fig.savefig(os.path.join(out, "SIMCA_PLSDA_permutation.png")); plt.close(fig)

# ================================================================= R / ggplot2-style figures
def gg_axes(ax):
    ax.set_facecolor("white"); ax.grid(True, color="#ebebeb", lw=0.8); ax.set_axisbelow(True)
    for s in ax.spines.values(): s.set_color("#333333"); s.set_linewidth(0.8)
    ax.tick_params(labelsize=9, colors="#4d4d4d")

def gg_scores(T, xlab, ylab, title, subtitle, fname):
    fig, ax = plt.subplots(figsize=(7.6, 5.6))
    for g in GROUPS:
        k = y == g
        group_ellipse(ax, T[k, :2], COL[g])
        ax.scatter(T[k, 0], T[k, 1], s=14, color=COL[g], alpha=0.75, edgecolor="none", label=g, zorder=3)
    for g in GROUPS:
        c = T[y == g, :2].mean(0); ax.scatter(*c, s=80, color=COL[g], edgecolor="black", lw=1.0, marker="o", zorder=5)
    gg_axes(ax); ax.axhline(0, color="#999", lw=0.5, ls=":"); ax.axvline(0, color="#999", lw=0.5, ls=":")
    ax.set_xlabel(xlab, fontsize=10); ax.set_ylabel(ylab, fontsize=10)
    ax.set_title(title, loc="left", fontsize=12, fontweight="bold", pad=20); ax.text(0, 1.012, subtitle, transform=ax.transAxes, fontsize=8.5, color="#555", va="bottom")
    ax.legend(title="Group", fontsize=8.5, title_fontsize=9, loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, markerscale=1.6)
    fig.tight_layout(); fig.savefig(os.path.join(out, fname)); plt.close(fig)

gg_scores(T, f"PC1 ({r2x[0]*100:.1f}%)", f"PC2 ({r2x[1]*100:.1f}%)", "PCA score plot",
          f"n = {n}; log10, autoscaled; 95% confidence ellipses; large dots = group centroids", "R_PCA_scores.png")
gg_scores(Tp, f"t1 ({r2x_pls[0]*100:.1f}%)", f"t2 ({r2x_pls[1]*100:.1f}%)", "PLS-DA score plot",
          f"{A} components: R2X = {r2x_pls.sum():.3f}, R2Y = {R2Y:.3f}, Q2 = {Q2:.3f}; permutation p(Q2) = {p_q2:.3f} ({NPERM} perm.)", "R_PLSDA_scores.png")

top = o[:20]
fig, ax = plt.subplots(figsize=(6.4, 6.2))
yy = np.arange(len(top))[::-1]
ax.hlines(yy, 0, VIP[top], color="#9aa5b1", lw=1.2)
ax.scatter(VIP[top], yy, s=46, color=["#e76f51" if v >= 1 else "#2a9d8f" for v in VIP[top]], zorder=3)
ax.set_yticks(yy); ax.set_yticklabels(np.array(mets)[top], fontsize=8.5)
ax.axvline(1, color="#555", ls="--", lw=0.8); gg_axes(ax); ax.set_xlabel("VIP score")
ax.set_title("PLS-DA: top 20 VIP metabolites", loc="left", fontsize=12, fontweight="bold")
fig.tight_layout(); fig.savefig(os.path.join(out, "R_PLSDA_VIP_top20.png")); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].bar(range(1, NPC + 1), r2x * 100, color="#2a9d8f"); ax[0].plot(range(1, NPC + 1), np.cumsum(r2x) * 100, "o-", color="#1f3a5f")
ax[0].set_xlabel("Principal component"); ax[0].set_ylabel("Variance explained (%)"); ax[0].set_title("PCA scree plot", loc="left", fontweight="bold")
ax[1].plot(summ.components, summ.R2Y_cum, "o-", color="#2a9d8f", label="R2Y (cum)"); ax[1].plot(summ.components, summ.Q2_cum, "s-", color="#e76f51", label="Q2 (cum)")
ax[1].axvline(A, color="#555", ls="--", lw=0.8); ax[1].set_xlabel("PLS components"); ax[1].legend(frameon=False)
ax[1].set_title("PLS-DA model overview (7-fold CV)", loc="left", fontweight="bold")
for a_ in ax: gg_axes(a_)
fig.tight_layout(); fig.savefig(os.path.join(out, "R_scree_and_PLSDA_overview.png")); plt.close(fig)

# ================================================================= tables
ell_out = (T[:, 0] / ea) ** 2 + (T[:, 1] / eb) ** 2 > 1
with pd.ExcelWriter(os.path.join(out, "PHAI_4groups_PCA_PLSDA_results.xlsx")) as xw:
    pd.DataFrame({
        "Item": ["Samples", "Metabolites", "Groups", "Pre-processing", "PCA components", "PCA R2X per comp", "PCA R2X(cum)", "PCA Q2(cum, 7-fold)",
                 "PLS-DA components (Q2 autofit)", "PLS-DA R2X(cum)", "PLS-DA R2Y(cum)", "PLS-DA Q2(cum, 7-fold)", "CV classification accuracy",
                 "Permutations", "R2 intercept", "Q2 intercept", "p(Q2) permutation", "p(R2Y) permutation", "PCA samples outside Hotelling T2 95%"],
        "Value": [n, k, "; ".join(f"{g} {counts[g]}" for g in GROUPS) + (f"; excluded {len(EXCL)} mis-referenced R3 spectra: " + ", ".join(sorted(EXCL)) if EXCL else ""),
                  "PQN + ComBat (R2+R3), log10, mean-centred, unit-variance scaled",
                  NPC, ", ".join(f"{v:.3f}" for v in r2x), round(r2x.sum(), 3), round(q2_pca[-1], 3),
                  A, round(r2x_pls.sum(), 3), round(R2Y, 3), round(Q2, 3), round(cv_acc, 3),
                  NPERM, round(b_r2[1], 3), round(b_q2[1], 3), round(p_q2, 4), round(p_r2, 4), int(ell_out.sum())]}).to_excel(xw, sheet_name="Model_summary", index=False)
    summ.round(4).to_excel(xw, sheet_name="PLSDA_components", index=False)
    mis.to_excel(xw, sheet_name="PLSDA_CV_confusion")
    sc = pd.DataFrame({"Sample": d.Sample, "Group": y})
    for a in range(NPC): sc[f"PCA_t{a+1}"] = T[:, a]
    for a in range(A): sc[f"PLSDA_t{a+1}"] = Tp[:, a]
    sc["PCA_outside_T2_95"] = ell_out; sc["PLSDA_CV_predicted"] = cv_class
    sc.round(5).to_excel(xw, sheet_name="Scores", index=False)
    ld = pd.DataFrame({"Metabolite": mets})
    for a in range(NPC): ld[f"PCA_p{a+1}"] = P[:, a]
    for a in range(A): ld[f"PLSDA_w*{a+1}"] = Ws[:, a]; ld[f"PLSDA_p{a+1}"] = Pp[:, a]
    ld["VIP"] = VIP; ld["VIP_jackknife_95CI"] = vip_ci; ld["VIP>1"] = VIP >= 1
    ld.sort_values("VIP", ascending=False).round(5).to_excel(xw, sheet_name="Loadings_VIP", index=False)
    perm.round(4).to_excel(xw, sheet_name="Permutations", index=False)
print("done")
