"""Figures 1 and 2 for the repeated-run experiment (nine primary sessions and five additional v1.0 sessions)."""
import itertools
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

LN2 = np.log(2)
import sys
from pathlib import Path
U = str(Path(sys.argv[1]).resolve()) + "/"
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"
COL = {"Baseline": "#2a78d6", "v1.0": "#8a5cc7", "v2.1": "#eb6834", "v2.4": "#1baf7a"}
MARK = {"Baseline": "o", "v1.0": "^", "v2.1": "s", "v2.4": "D"}

def load(path, lfc_col, lfc_scale, fdr_col):
    r = pd.read_csv(path)
    return pd.DataFrame({"lfc": r[lfc_col].values / lfc_scale, "p": r["P.Value"].values,
                         "fdr": r[fdr_col].values}, index=r["gene"].values)

S = {  # session -> (condition, frame or None); lfc converted to log2 units
    "Baseline-01": ("Baseline", load(U + "Baseline-01.csv", "log2FC_ALS_vs_Control", 1, "FDR")),
    "Baseline-02": ("Baseline", load(U + "Baseline-02.csv", "log2FC", 1, "adj.P.Val")),
    "Baseline-03": ("Baseline", load(U + "Baseline-03.csv", "logFC", 1, "adj.P.Val")),
    "v1.0-01": ("v1.0", load(U + "v1.0-01.csv", "log2FC", 1, "adj.P.Val_FDR")),
    "v1.0-02": ("v1.0", load(U + "v1.0-02.csv", "logFC", LN2, "adj.P.Val")),
    "v1.0-03": ("v1.0", load(U + "v1.0-03.csv", "logFC", LN2, "adj.P.Val")),
    "v1.0-04": ("v1.0", load(U + "v1.0-04.csv", "logFC", LN2, "adj.P.Val")),
    "v1.0-05": ("v1.0", load(U + "v1.0-05.csv", "logFC", LN2, "adj.P.Val")),
    "v2.1-01": ("v2.1", None),
    "v2.1-02": ("v2.1", load(U + "v2.1-02.csv", "log2FC", 1, "adj.P.Val")),
    "v2.1-03": ("v2.1", load(U + "v2.1-03.csv", "logFC", LN2, "adj.P.Val")),
    "v2.4-01": ("v2.4", load(U + "v2.4-01.csv", "logFC", 1, "adj.P.Val")),
    "v2.4-02": ("v2.4", load(U + "v2.4-02.csv", "logFC", LN2, "FDR")),
    "v2.4-03": ("v2.4", None),
}

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlecolor": INK})

def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=3)

# ---------------- Figure 1 ----------------
names = list(S)
fig = plt.figure(figsize=(13, 5.6))
ax = fig.add_axes([0.06, 0.22, 0.44, 0.67])
x = np.arange(len(names))
for i, n in enumerate(names):
    cond, df = S[n]
    if df is None:
        ax.scatter(i, 40, marker="x", s=60, color=MUTED, linewidths=2, zorder=3)
        ax.text(i, 110, "no result", ha="center", va="bottom", fontsize=7.5, color=INK2, rotation=90)
        continue
    k = int((df.fdr < 0.05).sum())
    ax.bar(i, k, width=0.62, color=COL[cond], zorder=2)
    ax.text(i, k + 18, f"{k:,}", ha="center", va="bottom", fontsize=8, color=INK)
start = 0
for c in ["Baseline", "v1.0", "v2.1", "v2.4"]:
    m = sum(1 for n in names if S[n][0] == c)
    ax.text(start + (m - 1) / 2, -0.11 * 1500, c if c != "Baseline" else "Baseline\n(no prompt)", ha="center", va="top",
            fontsize=9, color=INK, fontweight="bold")
    if start:
        ax.axvline(start - 0.5, color=GRID, lw=1, zorder=1)
    start += m
ax.set_xticks(x, [n.split("-")[1] for n in names])
ax.set_ylim(0, 1500)
ax.set_ylabel("DEGs (FDR < 0.05)")
ax.yaxis.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
style(ax)
ax.set_title("A  DEG count per session", loc="left")

run = [n for n in names if S[n][1] is not None]
sets = {n: set(S[n][1].index[S[n][1].fdr < 0.05]) for n in run}
J = np.array([[len(sets[a] & sets[b]) / len(sets[a] | sets[b]) for b in run] for a in run])
ax2 = fig.add_axes([0.58, 0.22, 0.36, 0.67])
im = ax2.imshow(J, cmap="Blues", vmin=0, vmax=1)
for a in range(len(run)):
    for b in range(len(run)):
        ax2.text(b, a, f"{J[a, b]:.2f}", ha="center", va="center", fontsize=6.5,
                 color="white" if J[a, b] > 0.6 else INK)
ax2.set_xticks(range(len(run)), run, rotation=45, ha="right", fontsize=8)
ax2.set_yticks(range(len(run)), run, fontsize=8)
for t in ax2.get_xticklabels() + ax2.get_yticklabels():
    t.set_color(COL[S[t.get_text()][0]])
ax2.tick_params(length=0)
for s in ax2.spines.values():
    s.set_visible(False)
cb = fig.colorbar(im, ax=ax2, fraction=0.046, pad=0.03)
cb.set_label("Jaccard index of DEG sets", color=INK2); cb.outline.set_visible(False)
ax2.set_title("B  Pairwise overlap of DEG sets", loc="left")
fig.savefig("./Figure1_repeated_runs.png", dpi=300, facecolor="white")
plt.close(fig)

# ---------------- Figure 2 ----------------
pairs = [("Baseline-01", "Baseline-02", "Baseline: scale differs"),
         ("Baseline-01", "Baseline-03", "Baseline: filter differs"),
         ("v2.1-02", "v2.1-03", "v2.1"),
         ("v2.4-01", "v2.4-02", "v2.4 (Python vs R limma)")]
fig, axes = plt.subplots(2, 4, figsize=(11, 5.6))
for c, (a, b, title) in enumerate(pairs):
    cond = S[a][0]
    A, B = S[a][1], S[b][1]
    g = A.index.intersection(B.index)
    for r, (col, lab) in enumerate([("lfc", "log₂ fold change"), ("p", "−log₁₀ p")]):
        ax = axes[r, c]
        xa, yb = A.loc[g, col].values, B.loc[g, col].values
        if col == "p":
            xa, yb = -np.log10(xa), -np.log10(yb)
        sig = A.loc[g, "fdr"].values < 0.05
        sigb = B.loc[g, "fdr"].values < 0.05
        both = sig & sigb
        ax.scatter(xa[~(sig | sigb)], yb[~(sig | sigb)], s=3, color="#c9c8c2", lw=0, rasterized=True)
        ax.scatter(xa[sig ^ sigb], yb[sig ^ sigb], s=5, color=INK2, lw=0, rasterized=True)
        ax.scatter(xa[both], yb[both], s=5, color=COL[cond], marker=MARK[cond], lw=0, rasterized=True)
        lo, hi = min(xa.min(), yb.min()), max(xa.max(), yb.max())
        ax.plot([lo, hi], [lo, hi], color=MUTED, lw=0.8, ls="--", zorder=0)
        rr = np.corrcoef(xa, yb)[0, 1]
        ax.text(0.04, 0.95, f"r = {rr:.3f}\nn = {len(g):,} genes", transform=ax.transAxes,
                va="top", fontsize=7.5, color=INK)
        ax.set_xlabel(f"{lab}, {a}", fontsize=8); ax.set_ylabel(f"{lab}, {b}", fontsize=8)
        style(ax)
        if r == 0:
            ax.set_title(title, loc="left", fontsize=9)
from matplotlib.lines import Line2D
h = [Line2D([], [], marker="o", ls="", color="#c9c8c2", label="Not significant in either"),
     Line2D([], [], marker="o", ls="", color=INK2, label="Significant in one session only"),
     Line2D([], [], marker="o", ls="", color=COL["Baseline"], label="Significant in both (baseline)"),
     Line2D([], [], marker="s", ls="", color=COL["v2.1"], label="Significant in both (v2.1)"),
     Line2D([], [], marker="D", ls="", color=COL["v2.4"], label="Significant in both (v2.4)")]
fig.legend(handles=h, loc="lower center", ncol=5, frameon=False, fontsize=8)
fig.tight_layout(rect=[0, 0.06, 1, 1])
fig.savefig("./Figure2_between_session_scatter.png", dpi=300, facecolor="white")

# data table for the figures
rows = []
for n in names:
    cond, df = S[n]
    rows.append(dict(session=n, condition=cond, executed=df is not None,
                     genes_tested=None if df is None else len(df),
                     DEGs=None if df is None else int((df.fdr < 0.05).sum()),
                     up=None if df is None else int(((df.fdr < 0.05) & (df.lfc > 0)).sum()),
                     down=None if df is None else int(((df.fdr < 0.05) & (df.lfc < 0)).sum())))
pd.DataFrame(rows).to_csv("./Figure1_data.csv", index=False)
pd.DataFrame(J, index=run, columns=run).round(3).to_csv("./Figure1B_jaccard.csv")
print(pd.DataFrame(rows).to_string(index=False)); print(pd.DataFrame(J, index=run, columns=run).round(3))
