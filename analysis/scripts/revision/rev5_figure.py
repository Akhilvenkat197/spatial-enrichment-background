"""Revision step 5: Fig. 1 of the revised paper (version 2, three panels).
    python3 rev5_figure.py <results folder> <out.png>
Needs cell_level_lists.csv, list_size_sweep.csv and sample_level_lists.csv from rev4."""
import sys, numpy as np, pandas as pd, matplotlib, matplotlib.font_manager
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
R, OUT = sys.argv[1].rstrip("/") + "/", sys.argv[2]
fams = {f.name for f in matplotlib.font_manager.fontManager.ttflist}
plt.rcParams.update({"font.family": next(x for x in ("Times New Roman", "Liberation Serif", "DejaVu Serif") if x in fams), "font.size": 8.5,
    "axes.titlesize": 9, "axes.labelsize": 8.5, "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8, "axes.spines.top": False,
    "axes.spines.right": False, "legend.frameon": False, "axes.linewidth": .7, "xtick.major.width": .7, "ytick.major.width": .7, "savefig.dpi": 500})
PAN, DEF, GREY = "#1f5fa8", "#b8402a", "#6b6b6b"          # panel background, default background, context
L = pd.read_csv(R + "cell_level_lists.csv"); L = L[L.db == "reactome"]
sw = pd.read_csv(R + "list_size_sweep.csv")
S = pd.read_csv(R + "sample_level_lists.csv"); S["dataset"] = S.list_id.str.split("__").str[0]
S = S[(S.method == "edgeR") & (((S.dataset == "01") & (S.design == "adj")) | ((S.dataset != "01") & (S.design == "plain"))) & (S.n_DE >= 3)]
N = L.groupby("dataset").panel_annotated.first()
f, a = plt.subplots(1, 3, figsize=(7.16, 2.45), gridspec_kw={"width_ratios": [1, 1, 1.12]})

# (a) real list against random genes of the same size, default background
ax = a[0]; MK = {"01": "o", "03": "s", "05": "^", "07b": "D", "08": "v"}
ax.plot([.4, 450], [.4, 450], color=GREY, lw=.8, ls=(0, (4, 2)), zorder=1)
for d, m in MK.items():
    s = L[L.dataset == d]; ax.scatter(s.rand_default_mean, s.default_sig, marker=m, s=22 if d == "01" else 30, facecolor=DEF, edgecolor="white", linewidth=.5, alpha=.85, zorder=3)
ax.set(xscale="log", yscale="log", xlim=(.4, 450), ylim=(.4, 450), xlabel="Pathways, random genes of same size", ylabel="Pathways, real gene list")
ax.set_xticks([1, 10, 100]); ax.set_xticklabels(["1", "10", "100"]); ax.set_yticks([1, 10, 100]); ax.set_yticklabels(["1", "10", "100"])
ax.text(2.0, 3.4, "real = random", color=GREY, rotation=45, ha="center", va="center", fontsize=8)
ax.legend([Line2D([], [], marker=m, ls="", mfc=DEF, mec="white", ms=5.5) for m in MK.values()], [f"Dataset {d}" for d in MK],
          loc="upper left", handletextpad=.1, borderaxespad=.1, labelspacing=.2)
ax.text(.97, .04, "Panel background:\n0 on 48 of 49 lists", transform=ax.transAxes, ha="right", va="bottom", color=PAN, fontsize=8)
ax.set_title("Default background: real lists\nscore like random genes", loc="left", fontsize=9)

def band(ax, d, x, col, c, mk, ls):
    g = d.groupby(x)[col].agg(["mean", "min", "max"]) * 100; h = g.index.values * (100 if x == "share" else 1)
    ax.fill_between(h, g["min"], g["max"], color=c, alpha=.15, lw=0); ax.plot(h, g["mean"], marker=mk, ls=ls, color=c, ms=3.8, lw=1.4)
# (b) random lists of fixed size
ax = a[1]; r = sw[sw.kind == "random"]
band(ax, r, "K", "default_any", DEF, "s", "--"); band(ax, r, "K", "panel_any", PAN, "o", "-")
ax.set(xlabel="Random genes in list", ylabel="Lists with a significant\npathway (%)", ylim=(-4, 104), xlim=(0, 125), xticks=[0, 40, 80, 120])
ax.text(122, 60, "Default", color=DEF, ha="right", fontsize=8.5); ax.text(122, 9, "Panel", color=PAN, ha="right", fontsize=8.5)
ax.set_title("No real signal, yet the default\nbackground reports pathways", loc="left", fontsize=9)

# (c) planted pathway found, by share of the panel the list covers; where real lists fall
ax = a[2]; q = sw[sw.kind == "planted"]
band(ax, q, "share", "default_any", DEF, "s", "--"); band(ax, q, "share", "panel_any", PAN, "o", "-")
cs = 100 * L.DE_annotated / L.panel_annotated; an = 100 * S.annotated / S.dataset.map(N)
ax.plot(cs, np.full(len(cs), -13), "|", color="#333", ms=6, mew=.8); ax.plot(an, np.full(len(an), -27), "|", color="#333", ms=6, mew=.8)
ax.text(36, -13, "Cell-level lists", ha="right", va="center", fontsize=8); ax.text(46, -27, "Animal-level lists", ha="left", va="center", fontsize=8)
ax.set(xlabel="Share of panel in the list (%)", ylabel="Planted pathway found (%)", ylim=(-34, 106), xlim=(0, 102), xticks=[0, 25, 50, 75, 100], yticks=[0, 25, 50, 75, 100])
ax.spines["left"].set_bounds(0, 100)
ax.text(76, 74, "Default", color=DEF, ha="center", va="top", fontsize=8.5); ax.text(64, 30, "Panel", color=PAN, ha="right", fontsize=8.5)
ax.set_title("Panel background needs lists\nshorter than half the panel", loc="left", fontsize=9)
for ax, t in zip(a, "abc"): ax.text(-.02, 1.02, f"({t})", transform=ax.transAxes, ha="right", va="bottom", fontweight="bold", fontsize=9)
f.tight_layout(pad=.3, w_pad=1.2); f.savefig(OUT)
