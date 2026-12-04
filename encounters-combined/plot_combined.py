"""The 20 closest future and past passes of the Sun, from the DR4 survey and the literature-RV supplement together.

Reads the Monte Carlo results of
  ../encounters-300pc/mc_top30.* and mc_past30.*  (DR4 astrometry and DR4 RV; from mc_top.py / mc_effects.py --top 30)
  ../encounters-lit-rv/mc_top_all.* and mc_past_all.*  (literature RV, DR4 or older astrometry; from lit_mc.py)
ranks them together by the 'all known effects' median and draws the closest N.
Filled markers: the RV is from Gaia (DR4, or DR2/DR3 through SIMBAD); open markers: from another source.
Writes top20_encounters.png, top20_past_encounters.png (with --past) and the matching .json.

Usage: python plot_combined.py [--past] [--survey DIR] [--lit DIR] [--out DIR] [--limit PC]
(defaults: ../encounters-300pc, ../encounters-lit-rv, this folder, 300)
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

HERE = Path(__file__).parent
ROOT = HERE.parent
PAST = "--past" in sys.argv


def opt(name, default):
    a = sys.argv
    return a[a.index(name) + 1] if name in a else default


SURVEY = Path(opt("--survey", ROOT / "encounters-300pc")).resolve()
LIT = Path(opt("--lit", ROOT / "encounters-lit-rv")).resolve()
OUT = Path(opt("--out", HERE)).resolve()
LIMIT_PC = opt("--limit", "300")
N = 20
INK, INK2, INK3, GRID = "#191919", "#666666", "#9c9c9c", "#ebebeb"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
PROXIMA_LY = 4.2465
plt.rcParams.update({
    "font.size": 10, "text.color": INK, "axes.labelcolor": INK2, "axes.edgecolor": INK3,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.7,
    "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "xtick.major.size": 0, "ytick.major.size": 0,
})

# where a literature RV or an older astrometric solution comes from (SIMBAD bibcodes)
SOURCES = {
    "1953GCRV..C......0W": "Wilson 1953", "2004A&A...424..727P": "SB9 catalogue", "2006AstL...32..759G": "Pulkovo",
    "2007AN....328..889K": "Kharchenko+ 2007", "2011A&A...531A...8J": "Jenkins+ 2011", "2015AJ....149..104B": "Burgasser+ 2015",
    "2015ApJS..220...16T": "Terrien+ 2015", "2018A&A...619A..81H": "CORAVEL", "2018MNRAS.475.1960F": "Fouqué+ 2018",
    "2019AJ....157..234S": "Schneider+ 2019", "2020AJ....160...83S": "RAVE DR6", "2020AJ....160..120J": "APOGEE DR16",
    "2021A&A...645A..30Z": "SACY", "2021ApJS..257...45H": "Hsu+ 2021", "2021MNRAS.506..150B": "GALAH DR3",
    "2022ApJS..259...35A": "SDSS DR17", "2023ApJS..264...17Z": "LAMOST", "2023MNRAS.519.5472M": "MEGASTAR",
    "2024Natur.628..511F": "Faherty+ 2024",
    "2020yCat.1350....0G": "Gaia EDR3", "2018yCat.1345....0G": "Gaia DR2", "1997A&A...323L..49P": "Hipparcos",
    "2007A&A...474..653V": "Hipparcos (2007)",
}
SHORT = {"LAMOST J045521.42+114441.2": "LAMOST J0455+1144", "HD 168442": "Gliese 710", "NAME Proxima Centauri": "Proxima Cen",
         "NAME Barnard's star": "Barnard's star"}


def source(s):
    s = str(s).replace("SIMBAD: ", "")
    return SOURCES.get(s, s)


def label(r):
    name = r["name"]
    if name and not name.startswith("Gaia DR"):
        return SHORT.get(name, name.replace("NAME ", ""))
    if name and (name.startswith("Gaia DR2") or int(r["source_id"]) < 0):     # no DR4 id: keep the catalog's
        rel, s = name.split()[1], name.split()[-1]
        return f"Gaia {rel} {s[:4]}…{s[-4:]}"
    s = str(r["source_id"])
    return f"Gaia DR4 {s[:4]}…{s[-4:]}"


def load():
    out = []
    tag = "mc_past30" if PAST else "mc_top30"
    arr = np.load(SURVEY / f"{tag}.npz")
    for r in json.loads((SURVEY / f"{tag}.json").read_text(encoding="utf-8")):
        sid = r["source_id"]
        out.append({**r, "set": "DR4 survey", "astrometry": "Gaia DR4", "rv_source": "Gaia DR4",
                    "d": arr[f"{sid}_d_full"], "t": arr[f"{sid}_t_full"]})
    tag = "mc_past_all" if PAST else "mc_top_all"
    arr = np.load(LIT / f"{tag}.npz")
    for r in json.loads((LIT / f"{tag}.json").read_text(encoding="utf-8")):
        sid = r["source_id"]
        out.append({**r, "set": "literature RV", "astrometry": source(r["astrometry"]).replace("Gaia DR4", "Gaia DR4"),
                    "rv_source": source(r["rv_source"]), "d": arr[f"{sid}_d_full"], "t": arr[f"{sid}_t_full"]})
    seen, keep = set(), []
    for r in sorted(out, key=lambda r: r["d_full_ly"]["p50"]):
        key = label(r)
        if key in seen:                       # the two lists exclude each other; guard anyway
            continue
        seen.add(key)
        keep.append(r)
    return keep[:N]


def ruwe_matters(r):
    """A likely binary (DR4 RUWE > 1.4) whose 68% range widens noticeably when its astrometric errors
    are scaled by its RUWE (lit_mc.py): by > 25% and > 0.05 ly."""
    q, w = r.get("d_full_ruwe_ly"), r["d_full_ly"]
    if not q:
        return False
    a, b = q["p84"] - q["p16"], w["p84"] - w["p16"]
    return a > 1.25 * b and (a - b) / 2 > 0.05


def fmt_t(myr):
    return f"{myr * 1000:,.0f} kyr" if myr < 1 else f"{myr:.2f} Myr"


def main():
    rec = load()
    n = len(rec)
    gaia_rv = [r["rv_source"].startswith("Gaia") for r in rec]

    fig = plt.figure(figsize=(17.5, 11.2))
    gs = fig.add_gridspec(1, 4, width_ratios=[1.0, 0.95, 0.05, 0.95], wspace=0.04,
                          left=0.125, right=0.98, top=0.82, bottom=0.065)
    ax1, axt, ax2 = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs[3])
    ys = np.arange(n)[::-1]

    # left: closest approach, three models
    SERIES = [("d_lin_ly", BLUE, 0.25, "o"), ("d_gal_ly", ORANGE, 0.0, "D"), ("d_full_ly", AQUA, -0.25, "s")]
    XMAX = max(4.6, min(7.0, max(r[k]["p97.5"] for r in rec for k, *_ in SERIES) + 0.2))
    for y, r, g in zip(ys, rec, gaia_rv):
        if ruwe_matters(r):      # gray: the all-effects range with astrometric errors scaled by RUWE
            q = r["d_full_ruwe_ly"]
            ax1.plot([q["p2.5"], q["p97.5"]], [y - 0.25] * 2, color=INK3, lw=1.0, alpha=0.6, solid_capstyle="round", zorder=1)
            ax1.plot([q["p16"], q["p84"]], [y - 0.25] * 2, color=INK3, lw=7.0, alpha=0.35, solid_capstyle="round", zorder=1)
        for key, col, dy, mk in SERIES:
            q = r[key]
            ax1.plot([q["p2.5"], q["p97.5"]], [y + dy] * 2, color=col, lw=1.0, alpha=0.5, solid_capstyle="round")
            ax1.plot([q["p16"], q["p84"]], [y + dy] * 2, color=col, lw=3.0, solid_capstyle="round")
            ax1.plot(min(q["p50"], XMAX), y + dy, mk, ms=5.2, zorder=3, mew=1.3,
                     mfc=col if g else "white", mec="white" if g else col)
            if q["p50"] > XMAX:
                ax1.text(XMAX - 0.12, y + dy + 0.05, f"median {q['p50']:.0f} ly →", ha="right", va="bottom",
                         fontsize=7.5, color=INK2, zorder=4)
    ax1.set_yticks(ys, [f"{label(r)}  {k + 1:>2}" for k, r in enumerate(rec)], fontsize=10)
    for t, r in zip(ax1.get_yticklabels(), rec):
        t.set_color(INK)
    ax1.axvline(PROXIMA_LY, ls=(0, (4, 3)), color=INK2, lw=1)
    ax1.text(PROXIMA_LY - 0.06, n - 0.5, "Proxima Cen\nis 4.25 ly away today", ha="right", va="top", color=INK2, fontsize=8)
    ax1.set(xlim=(0, XMAX), ylim=(-0.6, n - 0.4), xlabel="closest approach to the Sun (light years)")
    ax1.grid(axis="y", visible=False)
    ax1.spines["left"].set_visible(False)

    # middle: numbers and where the data come from
    axt.set(xlim=(0, 1), ylim=ax1.get_ylim())
    axt.axis("off")
    COLS = [(0.02, "left", "closest (all effects)"), (0.47, "right", "when"),
            (0.50, "left", "radial velocity from"), (0.795, "left", "astrometry (RUWE)\nitalic: not DR4; bold: RUWE widens range")]
    for x, ha, h in COLS:
        axt.text(x, n - 0.35, h, fontsize=8.5, color=INK2, va="bottom", ha=ha)
    for y, r, g in zip(ys, rec, gaia_rv):
        w = "normal"
        q = r["d_full_ly"]
        axt.text(0.02, y, f"{q['p50']:.2f} ± {(q['p84'] - q['p16']) / 2:.2f} ly", va="center", fontsize=9.5, fontweight=w)
        axt.text(0.47, y, fmt_t(abs(r["t_full_Myr"]["p50"])) + (" ago" if PAST else ""), va="center", ha="right",
                 fontsize=9.5, fontweight=w)
        axt.plot(0.512, y, "o", ms=6, mew=1.2, mfc=INK if g else "white", mec=INK, clip_on=False)
        axt.text(0.535, y, r["rv_source"], va="center", fontsize=9.5)
        ruwe = r.get("ruwe")
        astro = r["astrometry"] + (f" ({ruwe:.1f})" if ruwe is not None and r["astrometry"] == "Gaia DR4" else "")
        axt.text(0.795, y, astro, va="center", fontsize=9.5, color=INK,
                 fontstyle="normal" if r["astrometry"] == "Gaia DR4" else "italic",
                 fontweight="bold" if ruwe_matters(r) else "normal")

    # right: when vs how close, 1,000 draws per star, numbered as on the left
    rng = np.random.default_rng(0)
    tmax = max(max(abs(r["t_full_Myr"]["p97.5"]), abs(r["t_full_Myr"]["p2.5"])) for r in rec) * 1000
    XLIM2 = max(5000, tmax * 1.5)
    YMAX2 = max(4.6, max(r["d_full_ly"]["p50"] for r in rec) + 0.5)
    for k, (r, g) in enumerate(zip(rec, gaia_rv)):
        d, t = r["d"], np.abs(r["t"]) * 1000
        i = rng.choice(len(d), 1000, replace=False)
        ax2.scatter(t[i], d[i], s=2, lw=0, alpha=0.45, color=INK3, rasterized=True)
    placed = []
    for k, (r, g) in enumerate(zip(rec, gaia_rv)):       # medians on top of every cloud
        tm, dm = np.median(np.abs(r["t"])) * 1000, np.median(r["d"])
        ax2.plot(tm, dm, "o", ms=6.5, mew=1.3, mfc=INK if g else "white", mec=INK if g else INK, zorder=5)
        crowded = any(abs(np.log10(tm / a)) < 0.09 and abs(dm - b) < 0.12 for a, b in placed)
        placed.append((tm, dm))
        ax2.annotate(str(k + 1), (tm, dm), xytext=(-5, 4) if crowded else (5, 4), textcoords="offset points",
                     ha="right" if crowded else "left", fontsize=8.5, color=INK, zorder=6)
    ax2.axhline(PROXIMA_LY, ls=(0, (4, 3)), color=INK2, lw=1)
    ax2.text(7, PROXIMA_LY + 0.05, "Proxima Cen today", color=INK2, fontsize=8, va="bottom")
    ax2.set(xscale="log", xlim=(6, XLIM2), ylim=(0, YMAX2), xlabel="time " + ("ago" if PAST else "from now") + " (thousand years)")
    tk = [v for v in (10, 30, 100, 300, 1000, 3000, 10000, 30000) if v < XLIM2]
    ax2.set_xticks(tk, [f"{v:,}" for v in tk])
    ax2.minorticks_off()
    ax2.set_ylabel("closest approach (light years)")

    # titles and legends
    fig.text(0.012, 0.965, f"The {n} closest " + ("past" if PAST else "future") + " passes of the Sun", fontsize=15, fontweight="bold")
    fig.text(0.012, 0.905,
             f"Stars now within {LIMIT_PC} pc. Gaia DR4 survey (DR4 astrometry and radial velocity, clean solutions only) plus stars it misses, "
             "with a literature radial velocity from SIMBAD and DR4 or older astrometry.\n"
             "Monte Carlo over each star's astrometric covariance and RV error. 'All known effects' adds Gaia systematics, "
             "gravitational redshift, potential uncertainty, molecular clouds, field-star encounters and the Sun's gravity.",
             fontsize=9.5, color=INK2)
    ax1.set_title("Closest approach  (bars: 68% thick, 95% thin)", loc="left", fontsize=10.5, pad=44)
    h = [Line2D([], [], color=BLUE, marker="o", lw=3, ms=5, label="straight line"),
         Line2D([], [], color=ORANGE, marker="D", lw=3, ms=5, label="in Galactic potential"),
         Line2D([], [], color=AQUA, marker="s", lw=3, ms=5, label="all known effects"),
         Line2D([], [], color=INK3, lw=7, alpha=0.35, label="same, astrometric errors × RUWE")]
    ax1.legend(handles=h, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, fontsize=9, handlelength=1.8, borderaxespad=0.2)
    h2 = [Line2D([], [], ls="", marker="o", ms=6.5, mfc=INK, mec=INK, label="RV from Gaia (DR4, DR3 or DR2)"),
          Line2D([], [], ls="", marker="o", ms=6.5, mfc="white", mec=INK, mew=1.2, label="RV from another source")]
    axt.legend(handles=h2, loc="lower left", bbox_to_anchor=(0.0, 1.06), ncol=2, fontsize=9, handletextpad=0.3,
               columnspacing=1.2, borderaxespad=0.2)
    ax2.set_title("When, and how close  (all known effects; dots: medians)", loc="left", fontsize=10.5, pad=44)

    stem = "top20_past_encounters" if PAST else "top20_encounters"
    fig.savefig(OUT / f"{stem}.png", dpi=150)
    keys = ("source_id", "name", "set", "dist_pc", "astrometry", "ruwe", "rv_kms", "rv_err", "rv_source",
            "d_lin_ly", "d_gal_ly", "d_full_ly", "t_full_Myr", "d_full_ruwe_ly")
    (OUT / f"{stem}.json").write_text(json.dumps([{k: r.get(k) for k in keys} for r in rec], indent=2, ensure_ascii=False),
                                       encoding="utf-8")
    print("wrote", stem)


if __name__ == "__main__":
    main()
