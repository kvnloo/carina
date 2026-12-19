#!/usr/bin/env python3
"""Master benchmark plate for CARINA v0.6.0 (HG002 HiFi trio assemblies).

Every plotted value and every number printed in an annotation is read from
benchmarks/v060_benchmarks.json; nothing is typed by hand.

Usage:  python figures/make_fig_v060.py
Writes: figures/fig_v060_benchmarks.png (300 dpi) and figures/fig_v060_benchmarks.pdf
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
BENCH = HERE.parent / "benchmarks" / "v060_benchmarks.json"
D = json.loads(BENCH.read_text())

# ---------------------------------------------------------------- data access
SCALES = [  # key, previous-release key, short label
    ("hg002_chr20_10m_15m_16t", "v050_trio", "5-Mb\nslice"),
    ("hg002_chr20_full_32t", "v050_trio", "chr20\n(full)"),
    ("hg002_chr1_blind_32t", "v050_trio", "chr1\n(blind)"),
    ("hg002_wgs_3gb_32t", "v04_ext_trio", "Genome\n(3.1 Gb)"),
]
WGS = D["hg002_wgs_3gb_32t"]


def pick(rec, *names):
    for n in names:
        if n in rec:
            return rec[n]
    raise KeyError(names)


def hap(run, which):
    """Return one haplotype record of a run, whatever layout the run uses."""
    src = run.get("assemblies", run)
    return pick(src, "hap%d" % which, "h%d" % which)


def n50_mb(rec):
    if "n50" in rec:
        return rec["n50"] / 1e6
    return rec["n50_kb"] / 1e3


def qv(rec):
    return pick(rec, "qv_adj", "yak_qv_adj")


def sw(rec):
    return pick(rec, "sw_pct", "switch_err_pct")


def ham(rec):
    return pick(rec, "ham_pct", "hamming_err_pct")


def rss_gb(run):
    return run["peak_rss_gb"] if "peak_rss_gb" in run else run["rss_mb"] / 1024.0


METHODS = ["prev", "new", "hifiasm"]
RUNS = []  # per scale: {method: run}
for key, prev_key, _ in SCALES:
    s = D[key]
    RUNS.append({"prev": s[prev_key], "new": s["v060_trio"], "hifiasm": s["hifiasm_0_25_0_trio"]})


def values(fn):
    """[scale][method] -> (hap1, hap2)"""
    return [{m: (fn(hap(r[m], 1)), fn(hap(r[m], 2))) for m in METHODS} for r in RUNS]


# -------------------------------------------------------------------- styling
C = {"prev": "#9DB7D5", "new": "#0B5CAD", "hifiasm": "#D55E00"}
NAME = {
    "prev": "CARINA previous release (v0.5.0; v0.4 for whole genome)",
    "new": "CARINA v%s" % D["version"],
    "hifiasm": "hifiasm 0.25.0",
}
SHORT = {"prev": "CARINA v0.4", "new": "CARINA v%s" % D["version"], "hifiasm": "hifiasm 0.25.0"}
INK = "#222222"
MUTED = "#666666"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 7.5, "axes.labelsize": 8,
    "axes.titlesize": 8.5, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "axes.edgecolor": INK, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": INK, "ytick.color": INK, "axes.linewidth": 0.6,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
OFF = {"prev": -0.25, "new": 0.0, "hifiasm": 0.25}
HAP_DX = 0.045
XT = [lab for _, _, lab in SCALES]


def dots(ax, vals, zero_floor=None):
    """Hap1 (filled) and hap2 (open) per method per scale, joined by a thin bar."""
    for i, row in enumerate(vals):
        for m in METHODS:
            y1, y2 = row[m]
            x = i + OFF[m]
            ax.plot([x - HAP_DX, x + HAP_DX], [y1, y2], color=C[m], lw=0.9, zorder=2,
                    solid_capstyle="round")
            ax.plot(x - HAP_DX, y1, "o", ms=5.2, mfc=C[m], mec=C[m], mew=1.0, zorder=3,
                    clip_on=False)
            ax.plot(x + HAP_DX, y2, "o", ms=5.2, mfc="white", mec=C[m], mew=1.2, zorder=3,
                    clip_on=False)
    ax.set_xticks(range(len(XT)))
    ax.set_xticklabels(XT)
    ax.set_xlim(-0.5, len(XT) - 0.5)
    ax.tick_params(axis="x", length=0, pad=4)
    for i in range(1, len(XT)):
        ax.axvline(i - 0.5, color="#E6E6E6", lw=0.6, zorder=0)
    ax.grid(axis="y", color="#EEEEEE", lw=0.5, zorder=0)
    ax.set_axisbelow(True)


def panel_label(ax, letter, title):
    box = ax.get_position()
    x, y = box.x0 - 0.062, box.y1 + 0.034
    fig.text(x, y, letter, fontsize=12, fontweight="bold", va="bottom", ha="left")
    fig.text(x + 0.032, y + 0.002, title, fontsize=8.5, fontweight="bold", va="bottom",
             ha="left")


fig = plt.figure(figsize=(7.2, 7.7))
gs = fig.add_gridspec(2, 2, left=0.085, right=0.985, top=0.865, bottom=0.115,
                      hspace=0.42, wspace=0.26)

# ------------------------------------------------------------------- panel A
axA = fig.add_subplot(gs[0, 0])
N50 = values(n50_mb)
dots(axA, N50)
axA.set_yscale("log")
axA.set_ylim(0.012, 300)
axA.set_yticks([0.1, 1, 10, 100])
axA.set_yticklabels(["0.1", "1", "10", "100"])
axA.set_ylabel("Contig N50 (Mb, log scale)")
for i, row in enumerate(N50):
    g1 = row["new"][0] / row["prev"][0]
    g2 = row["new"][1] / row["prev"][1]
    fmt = "%.0f×" if min(g1, g2) >= 10 else "%.1f×"
    axA.text(i, 0.030, (fmt % g1) + " / " + (fmt % g2), ha="center", va="center",
             fontsize=7.5, fontweight="bold", color=C["new"])
axA.text(0.5, 0.045, "N50 gain of v%s over previous release (hap1 / hap2)" % D["version"],
         transform=axA.transAxes, ha="center", va="center", fontsize=6.6, color=MUTED,
         bbox=dict(fc="white", ec="none", pad=1.0), zorder=5)
axA.axhline(0.052, color="#CCCCCC", lw=0.5)
panel_label(axA, "A", "Contiguity")

# ------------------------------------------------------------------- panel B
gsB = gs[0, 1].subgridspec(2, 1, hspace=0.34)
axB1 = fig.add_subplot(gsB[0])
axB2 = fig.add_subplot(gsB[1])
SWV, HMV = values(sw), values(ham)
wgs_i = len(SCALES) - 1
for ax, vals, lab in ((axB1, SWV, "Switch error (%)"), (axB2, HMV, "Hamming error (%)")):
    ax.axvspan(wgs_i - 0.5, wgs_i + 0.5, color="#EAF2FB", zorder=0, lw=0)
    dots(ax, vals)
    top = max(max(max(row[m]) for m in METHODS) for row in vals)
    ax.set_ylim(0, top * 1.08)
    ax.set_ylabel(lab)
    row = vals[wgs_i]
    wins = all(row["new"][h] < row["hifiasm"][h] for h in (0, 1))
    if wins:
        r3 = lambda v: "%.3f" % (v + 1e-9)  # round halves up, as in the tables
        ax.set_title("Genome: v%s %s / %s  vs  hifiasm %s / %s" % (
                         D["version"], r3(row["new"][0]), r3(row["new"][1]),
                         r3(row["hifiasm"][0]), r3(row["hifiasm"][1])),
                     loc="right", fontsize=6.8, color=C["new"], fontweight="bold", pad=3)
axB1.set_xticklabels([])
z = SWV[0]["new"][0], HMV[0]["new"][0]
if z == (0.0, 0.0):
    for ax in (axB1, axB2):
        ax.text(0 + OFF["new"] - HAP_DX - 0.07, 0.03, "0.00", transform=ax.get_xaxis_transform(),
                ha="right", va="bottom", fontsize=6.5, fontweight="bold", color=C["new"])
panel_label(axB1, "B", "Phasing accuracy (lower is better)")

# ------------------------------------------------------------------- panel C
axC = fig.add_subplot(gs[1, 0])
QV = values(qv)
dots(axC, QV)
axC.set_ylim(36, 68)
axC.set_ylabel("Consensus quality (yak QV, adjusted)")
big = WGS["v060_hap1_ge_1mb"]
small = WGS["v060_lt_50kb_diagnostic"]
xb = wgs_i + OFF["new"]
axC.plot(xb, big["yak_qv_adj"], marker="D", ms=6.5, mfc=C["new"], mec="white", mew=0.8,
         zorder=4)
axC.annotate("", xy=(xb, big["yak_qv_adj"] - 0.9), xytext=(xb, QV[wgs_i]["new"][0] + 0.9),
             arrowprops=dict(arrowstyle="->", color=C["new"], lw=0.8))
axC.annotate("contigs ≥ 1 Mb (hap1):\nQV %.2f over %.3f Gb,\n%d contigs" % (
                 big["yak_qv_adj"], big["total_gb"], big["n_contigs"]),
             xy=(xb - 0.07, big["yak_qv_adj"]), xytext=(wgs_i - 0.46, 55.6),
             ha="right", va="center", fontsize=6.6, color=C["new"], fontweight="bold",
             linespacing=1.25,
             arrowprops=dict(arrowstyle="-", color=C["new"], lw=0.6, shrinkA=2, shrinkB=2,
                             connectionstyle="arc3,rad=-0.15"))
axC.text(0.5, -0.20,
         "Remaining gap to hifiasm sits in {:,} contigs shorter than 50 kb\n"
         "({:.3f} Gb of centromeric and satellite sequence).".format(
             small["n_contigs"], small["total_gb"]),
         transform=axC.transAxes, ha="center", va="top", fontsize=6.8, color=MUTED,
         linespacing=1.3)
panel_label(axC, "C", "Base accuracy (higher is better)")

# ------------------------------------------------------------------- panel D
gsD = gs[1, 1].subgridspec(2, 1, hspace=1.0)
axD1 = fig.add_subplot(gsD[0])
axD2 = fig.add_subplot(gsD[1])
runs = RUNS[wgs_i]
hours = {m: runs[m]["wall_s"] / 3600.0 for m in METHODS}
mem = {m: rss_gb(runs[m]) for m in METHODS}
order = ["hifiasm", "prev", "new"]  # bottom to top


def bars(ax, vals, unit, fmt, xlabel, note):
    for j, m in enumerate(order):
        ax.barh(j, vals[m], color=C[m], height=0.62, zorder=2)
        ax.text(vals[m] + max(vals.values()) * 0.015, j, (fmt % vals[m]) + " " + unit,
                va="center", ha="left", fontsize=7.5,
                fontweight="bold" if m == "new" else "normal")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([SHORT[m] for m in order])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, max(vals.values()) * 1.2)
    ax.set_xlabel(xlabel)
    ax.grid(axis="x", color="#EEEEEE", lw=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.set_title(note, fontsize=7.2, color=C["new"], fontweight="bold", loc="left", pad=4)


bars(axD1, hours, "h", "%.2f", "Wall-clock time (h)",
     "%.2f h faster than hifiasm" % (hours["hifiasm"] - hours["new"]))
bars(axD2, mem, "GB", "%.1f", "Peak memory (GB)",
     "%.1f GB less memory than hifiasm" % (mem["hifiasm"] - mem["new"]))
panel_label(axD1, "D", "Whole-genome cost (%d threads)" % WGS["threads"])

# -------------------------------------------------------------- legend, title
handles = [Patch(fc=C[m], ec="none", label=NAME[m]) for m in METHODS]
handles += [
    Line2D([], [], ls="", marker="o", ms=5.2, mfc=MUTED, mec=MUTED, label="haplotype 1"),
    Line2D([], [], ls="", marker="o", ms=5.2, mfc="white", mec=MUTED, mew=1.2,
           label="haplotype 2"),
]
fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.955), ncol=5,
           frameon=False, fontsize=7, handlelength=1.1, handletextpad=0.5, columnspacing=1.3)
fig.text(0.5, 0.982, "CARINA v%s on HG002 PacBio HiFi trio assemblies" % D["version"],
         ha="center", va="top", fontsize=10.5, fontweight="bold")

for ext, kw in (("png", {"dpi": 300}), ("pdf", {})):
    fig.savefig(HERE / ("fig_v060_benchmarks." + ext), facecolor="white", **kw)
print("wrote", HERE / "fig_v060_benchmarks.png")
