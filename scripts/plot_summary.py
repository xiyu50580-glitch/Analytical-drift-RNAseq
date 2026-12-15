"""Figure 1 from rounded summary data for the repeated-run experiment (nine primary sessions and five additional v1.0 sessions)."""

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

LN2 = np.log(2)

from pathlib import Path

INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e4e3df"
COL = {"Baseline": "#2a78d6", "v1.0": "#8a5cc7", "v2.1": "#eb6834", "v2.4": "#1baf7a"}
MARK = {"Baseline": "o", "v1.0": "^", "v2.1": "s", "v2.4": "D"}

base = Path(__file__).resolve().parents[1] / "results"
data = pd.read_csv(base / "Figure1_data.csv", index_col="session")
S = {name: (row.condition, int(row.DEGs) if row.executed else None)
     for name, row in data.iterrows()}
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
    k = df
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
table = pd.read_csv(base / "Supplementary_File_4b_pairwise_jaccard.csv",
                    comment="#", index_col=0, nrows=len(run))
J = table.loc[run, run].to_numpy()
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

