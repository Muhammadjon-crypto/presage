"""Redraw the paper's four figures from saved results.

Plain matplotlib, no house style, so this runs anywhere with numpy+matplotlib.

    python analysis/figures.py   -> figures/fig{1..4}_*.png
"""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mt

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT / "figures"
INK, MODEL, ALT, GREY, FAINT = "#1a1a1a", "#1f3864", "#8c4a2f", "#8a8a8a", "#c9c9c9"
W = 6.5


def style():
    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titleweight": "normal",
        "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def letter(ax, s, dx=-0.16):
    ax.text(dx, 1.02, s, transform=ax.transAxes, fontsize=10, fontweight="bold",
            ha="left", va="bottom")


def deployment(path):
    rows = [[float(x) for x in l.split(",")] for l in open(path)
            if l.strip() and not l.startswith("#") and not l.startswith("year")]
    return np.array([r[0] for r in rows]), np.array([sum(r[1:]) for r in rows])


def fig2_denmark():
    """Panel b uses a log y-axis deliberately: on a linear axis the
    thirty-three-fold jump happens near zero and reads as a smooth curve."""
    d = np.loadtxt(ROOT / "results" / "intensity_scan.csv", delimiter=",", skiprows=1)
    scales, scan = d[:, 0], d[:, 1] * 100
    dkf = float(np.interp(0.435, scales, scan))
    ynl, vnl = deployment(ROOT / "config" / "deployment.csv")
    ydk, vdk = deployment(ROOT / "config" / "deployment_dk.csv")

    fig, (a1, a2, a3) = plt.subplots(1, 3, figsize=(W, 2.75),
                                     gridspec_kw=dict(width_ratios=[1, 1.05, 0.88], wspace=0.54))
    a1.plot(ynl, vnl, color=MODEL, lw=1.5)
    a1.plot(ydk, vdk, color=ALT, lw=1.5, ls=(0, (4, 1.6)))
    a1.text(2012.5, 2.62, "Netherlands", fontsize=7.5, color=MODEL, ha="right", va="top")
    a1.text(2004.0, 1.26, "Denmark", fontsize=7.5, color=ALT, ha="right", va="bottom")
    a1.annotate("propiconazole\nfrom 1982", xy=(1986, 0.17), xytext=(1976.5, 1.75),
                fontsize=6.5, color=ALT, linespacing=1.15,
                arrowprops=dict(arrowstyle="-", lw=0.7, color=ALT, shrinkA=2, shrinkB=3))
    a1.set_xlim(1974, 2026); a1.set_ylim(-0.12, 3.05)
    a1.set_xlabel("Year"); a1.set_ylabel("Total DMI deployment (relative)")
    a1.set_title("Denmark sprays less,\nand started earlier", linespacing=1.2)
    letter(a1, "a", -0.31)

    a2.axhspan(5.4, 6.1, color=FAINT, alpha=0.8, lw=0, zorder=0)
    a2.text(1.02, 5.75, "observed in\nDenmark", fontsize=6.5, color=INK,
            ha="right", va="center", linespacing=1.15)
    a2.plot(scales, scan, color=MODEL, lw=1.5, zorder=2)
    a2.plot([0.435], [dkf], "o", ms=5.5, mfc="white", mec=ALT, mew=1.5, zorder=4)
    a2.annotate(f"Denmark's measured\nintensity gives {dkf:.2f}%", xy=(0.447, dkf),
                xytext=(0.52, 0.055), fontsize=6.5, color=ALT, linespacing=1.2,
                ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.7, color=ALT, shrinkA=3, shrinkB=4))
    a2.set_yscale("log"); a2.set_ylim(0.012, 30); a2.set_xlim(0.25, 1.05)
    a2.yaxis.set_major_formatter(mt.FuncFormatter(lambda v, _: f"{v:g}%"))
    a2.set_xlabel("Spray intensity (× Dutch)"); a2.set_ylabel("Resistant patients")
    a2.set_title("Transferred unchanged,\nit falls off a cliff", linespacing=1.2)
    letter(a2, "b", -0.33)

    x = np.arange(2); bw = 0.3
    a3.bar(x - bw / 2, [7.84, dkf], bw, color=FAINT, edgecolor=GREY, lw=0.5, label="fitted to NL alone")
    a3.bar(x + bw / 2, [7.69, 4.38], bw, color=MODEL, edgecolor=MODEL, lw=0.5, label="fitted to both")
    a3.plot(x, [7.04, 5.75], "_", ms=13, mew=1.6, color=INK, ls="none", label="observed")
    a3.set_xticks(x); a3.set_xticklabels(["Netherlands\n2012–16", "Denmark\n2018–23"],
                                         fontsize=7, linespacing=1.15)
    a3.set_ylabel("Resistant patients (%)"); a3.set_ylim(0, 13.6)
    a3.set_title("One parameter set\nholds both countries", linespacing=1.2)
    a3.legend(loc="upper center", bbox_to_anchor=(0.5, 1.03), fontsize=6.5,
              handlelength=1.2, borderpad=0.2, labelspacing=0.25)
    letter(a3, "c", -0.35)
    fig.savefig(FIG / "fig2_denmark.png"); plt.close(fig)


def fig3_identifiability():
    d = np.loadtxt(ROOT / "results" / "migration_profile.csv", delimiter=",", skiprows=1)
    mg, pf, pr = d[:, 0], d[:, 1], d[:, 2]
    inF = mg[pf <= 2]
    fig, ax = plt.subplots(figsize=(6.1, 2.9))
    ax.axhline(2, color=GREY, lw=0.8, ls=(0, (3, 2)), zorder=1)
    ax.plot(mg, pf, "o-", color=MODEL, lw=1.6, ms=4.2, zorder=3)
    ax.plot(mg, pr, "s--", color=ALT, lw=1.6, ms=4, mfc="white", mew=1.2, zorder=3)
    ax.fill_between([inF.min(), inF.max()], -0.75, -0.25, color=MODEL, alpha=0.85, lw=0)
    ax.fill_between([mg.min(), mg.max()], -1.55, -1.05, color=ALT, alpha=0.5, lw=0)
    ax.text(inF.max() * 1.15, -0.50, "bounded", fontsize=7, color=MODEL, va="center")
    ax.text(mg.max() * 1.08, -1.30, "runs to both edges", fontsize=7, color=ALT, va="center")
    ax.text(0.0122, 5.9, "Hill coefficient\nfixed at 2", fontsize=8, color=MODEL,
            linespacing=1.15, va="top")
    ax.text(mg.max() * 1.08, 0.29, "Hill coefficient\nre-optimised", fontsize=8, color=ALT,
            linespacing=1.15, va="center")
    ax.text(0.0112, 2.22, "Δ = 2", fontsize=7, color=GREY, va="bottom")
    ax.set_xscale("log"); ax.set_xlim(0.0105, 2.4); ax.set_ylim(-1.9, 8.4)
    ax.xaxis.set_major_locator(mt.FixedLocator([0.02, 0.05, 0.1, 0.2, 0.5]))
    ax.xaxis.set_minor_locator(mt.NullLocator())
    ax.xaxis.set_major_formatter(mt.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.set_yticks([0, 2, 4, 6, 8])
    ax.set_xlabel("Migration between patches (per generation)")
    ax.set_ylabel("Score above best fit")
    ax.set_title("A measurable parameter, measurable only because of one we fixed")
    fig.savefig(FIG / "fig3_identifiability.png"); plt.close(fig)


if __name__ == "__main__":
    style()
    FIG.mkdir(exist_ok=True)
    fig2_denmark()
    fig3_identifiability()
    print("wrote fig2_denmark.png, fig3_identifiability.png")
    print("fig1 and fig4 need a scenario run; see README.")
