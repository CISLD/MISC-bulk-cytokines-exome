#!/usr/bin/env python3
"""Figure 6, v22 (2026-12-13): STAT1, STAT3 and STAT4 motif accessibility.
Cell types are named once, above the columns, and motifs once, at the start of each row. STAT3 was added at revision.
FDR: STAT1 and STAT4 from the pre-declared 35-motif run (results/chromvar_naive_extension); STAT3 from the
36-motif run that adds STAT3 (results/chromvar_stat3_20261213, same peaks, seed and background; STAT1/STAT4
per-sample z identical). Per-sample z: results/chromvar_stat3_20261213/chromvar_stat_persample.tsv.
usage: make_figure6_v22.py <results dir> <out dir>
"""
import csv, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

RES, OUT = sys.argv[1:3]
os.makedirs(OUT, exist_ok=True)
FLARE, REM = "#eb6834", "#2a78d6"
INK, INK2, MUTED, GRID = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e1"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6})

def read(*p):
    with open(os.path.join(*p)) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))

LABEL = {"gdT": "γδ T", "CD4 Naive": "CD4 naive*", "CD8 Naive": "CD8 naive*", "B naive": "B naive*",
         "CD8 TEM": "CD8 TEM", "CD4 TCM": "CD4 TCM", "Treg": "Treg"}
cv = read(RES, "chromvar_stat3_20261213", "chromvar_stat_persample.tsv")
st = {(r["cell_type"], r["feature"]): r for r in read(RES, "chromvar_naive_extension", "motif_deviation_flare_vs_remission.tsv")}
for r in read(RES, "chromvar_stat3_20261213", "motif_deviation_flare_vs_remission.tsv"):
    if r["feature"] == "STAT3":
        st[(r["cell_type"], "STAT3")] = r
cts = ("CD8 TEM", "gdT", "CD4 TCM", "CD4 Naive", "CD8 Naive", "Treg", "B naive")
motifs = ("STAT1", "STAT3", "STAT4")
fig = plt.figure(figsize=(7.2, 7.6))
x0, dx, w, h = 0.105, 0.128, 0.085, 0.19
ys = (0.69, 0.39, 0.09)
for k, ct in enumerate(cts):
    fig.text(x0 + k * dx + w / 2, 0.925, LABEL[ct], ha="center", va="center", fontsize=8.2, color=INK, weight="bold")
for i, m in enumerate(motifs):
    fig.text(0.012, ys[i] + h / 2, f"{m} motif", rotation=90, ha="center", va="center", fontsize=8.6,
             color=INK, weight="bold")
    for k, ct in enumerate(cts):
        ax = fig.add_axes([x0 + k * dx, ys[i], w, h])
        byp = {}
        for r in cv:
            if r["cell_type"] == ct and r["motif"] == m:
                byp.setdefault(r["patient"], {})["f" if r["cond"].lower().startswith(("fl", "mis")) else "r"] = float(r["z"])
        pairs = [(p, v["r"], v["f"]) for p, v in byp.items() if len(v) == 2]
        for _, a, b in pairs:
            ax.plot([0, 1], [a, b], color="#b9b8b3", lw=0.8, zorder=1)
        ax.scatter([0] * len(pairs), [p[1] for p in pairs], s=14, color=REM, ec="white", lw=0.5, zorder=3)
        ax.scatter([1] * len(pairs), [p[2] for p in pairs], s=14, color=FLARE, ec="white", lw=0.5, zorder=3)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["Rem.", "Flare"]); ax.set_xlim(-0.4, 1.4)
        ax.grid(axis="y", color=GRID, lw=0.5)
        ax.tick_params(axis="x", labelsize=6.0); ax.tick_params(axis="y", labelsize=5.8)
        ax.yaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
        if k == 0:
            ax.set_ylabel("chromVAR deviation z", fontsize=6.6)
        s = st.get((ct, m))
        if s:
            ax.text(0.5, -0.17, f"FDR {float(s['FDR']):.3f}\n{s['patients_flare_higher']}/{s['n_pairs']} up",
                    transform=ax.transAxes, ha="center", va="top", fontsize=5.8, color=INK2)
fig.text(0.5, 0.012, "* transcriptionally annotated (RNA reference mapping). Lines join the two samples of one patient. "
         "FDR within cell type (STAT3: 36-motif set, Methods).", ha="center", fontsize=5.8, color=INK2)
fig.savefig(os.path.join(OUT, "Figure6_STAT_motifs.pdf"))
fig.savefig(os.path.join(OUT, "Figure6_STAT_motifs.png"), dpi=400)
print("wrote Figure6_STAT_motifs")
