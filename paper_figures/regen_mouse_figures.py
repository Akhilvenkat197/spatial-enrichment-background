"""Regenerate Figures 1 and 4 for the mouse subset (49 scored lists).

The versions embedded in the review deck were built from all 54 scored lists,
before the manuscript was reframed around the 49 mouse lists. Reads only the
already-computed summary tables; recomputes no statistic.
"""
import pathlib
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
ENR = HERE.parent / "analysis" / "results" / "enrichment_tables"
OUT = HERE / "figures"
MOUSE = {"01_Trem2R47H_MERFISH", "03_CosMx_AmyloidPlaqueNiche",
         "05_Xenium_PVInterneuron_RetrosplenialCortex",
         "07b_MERFISH_PU1_LymphoidMicroglia", "08_MERFISH_TcellMyelin"}

plt.rcParams.update({"figure.dpi": 110, "savefig.dpi": 200, "savefig.bbox": "tight",
                     "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False})
C_PANEL, C_GENOME = "#2c6fb5", "#c1442e"

def mouse(fn):
    d = pd.read_csv(ENR / fn)
    return d[(d.paper_id.isin(MOUSE)) & (~d.skipped)]

# ---------------------------------------------------------------- Figure 1
b = mouse("step0_baseline_summary_reactome.csv")
g = b.n_sig_terms_genome_bg.sort_values(ascending=False).to_numpy()
p = b.set_index(b.n_sig_terms_genome_bg.rank(ascending=False, method="first")).sort_index().n_sig_terms_panel_bg.to_numpy()
n = len(g)
fig, ax = plt.subplots(1, 2, figsize=(11.6, 5.4), gridspec_kw={"width_ratios": [2.3, 1]})
fig.suptitle("Figure 1. Background choice alone determines whether any pathway reaches significance",
             fontweight="bold", fontsize=13, y=1.02)
x = range(n)
ax[0].bar(x, g, color=C_GENOME, label="Genome-wide background")
ax[0].bar(x, p, color=C_PANEL, label="Panel-specific background")
ax[0].set_xlabel(f"Individual DE gene lists (n = {n}, sorted by genome-wide result)")
ax[0].set_ylabel("Significant pathways (padj < 0.05)")
ax[0].set_title("A. Same gene lists, two backgrounds", fontweight="bold", loc="left")
ax[0].legend(loc="upper right")
ax[0].annotate("panel-specific background = 0 significant terms\nfor all but one of these lists (bars have zero height)",
               xy=(n*0.62, 1), xytext=(n*0.30, g.max()*0.60), color=C_PANEL, fontsize=9,
               arrowprops=dict(arrowstyle="-", color=C_PANEL, lw=1.2, connectionstyle="arc3,rad=-0.25"))
means = [b.n_sig_terms_panel_bg.mean(), b.n_sig_terms_genome_bg.mean()]
bars = ax[1].bar(["Panel-\nspecific", "Genome-\nwide"], means, color=[C_PANEL, C_GENOME])
for r, v in zip(bars, means):
    ax[1].text(r.get_x()+r.get_width()/2, v + max(means)*0.015, f"{v:.3g}", ha="center", fontweight="bold")
ax[1].set_ylabel("Mean significant terms per list")
ax[1].set_title("B. Mean across lists", fontweight="bold", loc="left")
ax[1].set_ylim(0, max(means)*1.18)
fig.tight_layout(); fig.savefig(OUT/"Figure1_H1_baseline_mouse.png"); plt.close(fig)
print(f"Fig1: n={n}  panel mean={means[0]:.3f}  genome mean={means[1]:.2f}  max={g.max():.0f}")

# ---------------------------------------------------------------- Figure 4
nc = mouse("fix2_negative_control_summary_reactome.csv")
mean_p, mean_g = nc.n_false_hits_panel_bg.mean(), nc.n_false_hits_genome_bg.mean()
pct_p = 100*(nc.n_false_hits_panel_bg > 0).mean(); pct_g = 100*(nc.n_false_hits_genome_bg > 0).mean()
fig, ax = plt.subplots(1, 2, figsize=(11.0, 5.4))
fig.suptitle("Figure 4. Negative control: the inflation is mechanical, not rediscovered biology",
             fontweight="bold", fontsize=13, y=1.02)
for a, vals, lab, title, fmt in (
        (ax[0], [mean_p, mean_g], "Mean false 'significant' terms per list",
         "A. False hits on genes known NOT to be signal", "{:.3f}"),
        (ax[1], [pct_p, pct_g], "% of junk lists producing >= 1 false hit",
         "B. How often it happens at all", "{:.1f}%")):
    bars = a.bar(["Panel-\nspecific", "Genome-\nwide"], vals, color=[C_PANEL, C_GENOME])
    for r, v in zip(bars, vals):
        a.text(r.get_x()+r.get_width()/2, v + max(vals)*0.015, fmt.format(v), ha="center", fontweight="bold")
    a.set_ylabel(lab); a.set_title(title, fontweight="bold", loc="left"); a.set_ylim(0, max(vals)*1.18)
fig.tight_layout(); fig.savefig(OUT/"Figure4_negative_control_mouse.png"); plt.close(fig)
print(f"Fig4: n={len(nc)}  mean {mean_p:.3f} vs {mean_g:.2f}   pct {pct_p:.1f}% vs {pct_g:.1f}%")
