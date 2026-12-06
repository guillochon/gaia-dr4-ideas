"""Figure for mc_top.json / mc_top.npz."""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).parent
# optional arguments: survey folder, distance limit in pc (for the subtitle)
# --past: plot mc_past.* (closest past passes) instead of mc_top.*
PAST = "--past" in sys.argv
ARGS = [a for a in sys.argv[1:] if a != "--past"]
DIR = Path(ARGS[0]).resolve() if ARGS else HERE
LIMIT_PC = ARGS[1] if len(ARGS) > 1 else "100"
STEM = "mc_past" if PAST else "mc_top"
INK, INK2, INK3, GRID = "#191919", "#666666", "#9c9c9c", "#ebebeb"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
TARGET = 3619192060701871872
PROXIMA_LY = 4.2465
plt.rcParams.update({
    "font.size": 10, "text.color": INK, "axes.labelcolor": INK2, "axes.edgecolor": INK3,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.7,
    "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "xtick.major.size": 0, "ytick.major.size": 0,
})

rec = json.loads((DIR / f"{STEM}.json").read_text(encoding="utf-8"))
arr = np.load(DIR / f"{STEM}.npz")
SHORT = {"LAMOST J045521.42+114441.2": "LAMOST J0455+1144", "HD 168442": "Gliese 710", "NAME Proxima Centauri": "Proxima Cen", "NAME Barnard's star": "Barnard's star"}


def label(r):
    if r["name"] and not r["name"].startswith("Gaia DR"):
        return SHORT.get(r["name"], r["name"].replace("NAME ", ""))
    if r["name"] and r["name"].startswith("Gaia DR2") or int(r["source_id"]) < 0:   # no DR4 id: keep the catalog's
        rel, s = r["name"].split()[1], r["name"].split()[-1]
        return f"Gaia {rel} {s[:4]}…{s[-4:]}"
    s = str(r["source_id"])
    return f"Gaia DR4 {s[:4]}…{s[-4:]}"


def fmt_t(myr):
    return f"{myr * 1000:,.0f} kyr" if myr < 1 else f"{myr:.2f} Myr"


fig = plt.figure(figsize=(14.5, 6.6))
gs = fig.add_gridspec(1, 4, width_ratios=[1.0, 0.44, 0.10, 1.0], wspace=0.04, left=0.135, right=0.975, top=0.78, bottom=0.11)
ax1, axt, ax2 = fig.add_subplot(gs[0]), fig.add_subplot(gs[1]), fig.add_subplot(gs[3])
n = len(rec)
ys = np.arange(n)[::-1]

# left: forest plot of closest approach, three models
SERIES = [("d_lin_ly", BLUE, 0.25, "o"), ("d_gal_ly", ORANGE, 0.0, "D"), ("d_full_ly", AQUA, -0.25, "s")]
FULL = all("d_full_ly" in r for r in rec)
DK, TK = ("d_full_ly", "t_full_Myr") if FULL else ("d_gal_ly", "t_gal_Myr")
XMAX = max(4.6, min(6.0, max(r[k]["p97.5"] for r in rec for k in ("d_lin_ly", "d_gal_ly", "d_full_ly") if k in r) + 0.2))
for y, r in zip(ys, rec):
    hi = r["source_id"] == TARGET
    if hi:
        ax1.axhspan(y - 0.45, y + 0.45, color="#f2f2f2", lw=0, zorder=0)
        axt.axhspan(y - 0.45, y + 0.45, color="#f2f2f2", lw=0, zorder=0)
    for key, col, dy, mk in SERIES:
        if key not in r:
            continue
        q = r[key]
        ax1.plot([q["p2.5"], q["p97.5"]], [y + dy] * 2, color=col, lw=1.1, alpha=0.5, solid_capstyle="round")
        ax1.plot([q["p16"], q["p84"]], [y + dy] * 2, color=col, lw=3.4, solid_capstyle="round")
        ax1.plot(q["p50"], y + dy, mk, color=col, ms=4.5, mec="white", mew=0.9, zorder=3)
        if q["p50"] > XMAX:                       # median off the axis: say where it is
            ax1.text(XMAX - 0.05, y + dy + 0.05, f"median {q['p50']:.0f} ly →", ha="right", va="bottom",
                     fontsize=7.5, color=INK2, zorder=4)
ax1.set_yticks(ys, [label(r) for r in rec], fontsize=10)
for t, r in zip(ax1.get_yticklabels(), rec):
    t.set_color(INK)
    if r["source_id"] == TARGET:
        t.set_fontweight("bold")
ax1.axvline(PROXIMA_LY, ls=(0, (4, 3)), color=INK2, lw=1)
ax1.text(PROXIMA_LY - 0.06, n - 0.5, "Proxima Cen\nis 4.25 ly away today", ha="right", va="top", color=INK2, fontsize=8)
ax1.set(xlim=(0, XMAX), ylim=(-0.6, n - 0.4), xlabel="closest approach to the Sun (light years)")
ax1.grid(axis="y", visible=False)
ax1.spines["left"].set_visible(False)

# middle: numbers (Galactic potential)
axt.set(xlim=(0, 1), ylim=ax1.get_ylim())
axt.axis("off")
axt.text(0.02, n - 0.35, "closest" + (" (all effects)" if FULL else ""), fontsize=8.5, color=INK2, va="bottom")
axt.text(0.95, n - 0.35, "when", fontsize=8.5, color=INK2, va="bottom", ha="right")
for y, r in zip(ys, rec):
    w = "bold" if r["source_id"] == TARGET else "normal"
    q = r[DK]
    axt.text(0.02, y, f"{q['p50']:.2f} ± {(q['p84'] - q['p16']) / 2:.2f} ly", va="center", fontsize=9.5, fontweight=w)
    axt.text(0.98, y, fmt_t(abs(r[TK]["p50"])) + (" ago" if PAST else ""), va="center", ha="right", fontsize=9.5, fontweight=w)

# right: when vs how close
tmax = max(max(abs(r[TK]["p97.5"]), abs(r[TK]["p2.5"])) for r in rec) * 1000
XLIM2 = max(5000, tmax * 1.8)
rng = np.random.default_rng(0)
OFFS = {"Proxima Cen": (8, 4), "Ross 248": (8, -10), "MCC 869": (8, 2), "Barnard's star": (8, 2),
        "LSPM J2146+3813": (8, -3), "Gliese 710": (8, -3), "UCAC4 464-006057": (8, -3),
        "UCAC4 470-061234": (-2, -26), "Gaia DR4 4312…6464": (-8, 4)}
if LIMIT_PC == "300" and not PAST:
    OFFS.update({"UCAC4 464-006057": (-8, 8), "LAMOST J0455+1144": (8, -13), "Ross 248": (8, 10), "UCAC4 869-006293": (-6, 13)})
if (DIR / "lit_ranked.ecsv").exists():          # literature-RV supplement
    OFFS.update({"Gaia DR4 3600…8080": (-8, 5), "Gaia DR4 3372…3392": (8, -5), "Gaia DR4 2184…0560": (-8, -9),
                 "UCAC4 131-156178": (8, -9), "Gaia DR2 4977…1776": (-8, 7), "θ Col": (8, -8),
                 "Gaia DR4 3218…4064": (-8, -3)})
elif LIMIT_PC == "300" and PAST:
    OFFS.update({"UPM J1121-5549": (-8, 4), "UCAC4 213-008644": (-8, -6), "UCAC2 21925028": (-8, 8),
                 "BD-21 1529": (-8, 3), "TYC 1662-1962-1": (-8, -4), "Gaia DR4 2773…0192": (-8, 0)})
for r in rec:
    sid, lab = r["source_id"], label(r)
    d, t = (arr[f"{sid}_d_full"], arr[f"{sid}_t_full"] * 1000) if FULL else (arr[f"{sid}_d_gal"], arr[f"{sid}_t_gal"] * 1000)
    t = np.abs(t)
    k = rng.choice(len(d), 1000, replace=False)
    hi = sid == TARGET
    ax2.scatter(t[k], d[k], s=3 if hi else 2, lw=0, alpha=0.5, color=(AQUA if FULL else ORANGE) if hi else INK3, rasterized=True)
    late = np.log10(np.median(t)) > np.log10(XLIM2) - 0.75
    dx, dy = (-10, 0) if hi else OFFS.get(lab, (-8, 0) if late else (8, 0))
    ax2.annotate(lab, (np.median(t), np.median(d)), xytext=(dx, dy), textcoords="offset points",
                 ha="right" if dx < 0 else "left", va="center", fontsize=8.5,
                 color=INK, fontweight="bold" if hi else "normal")
ax2.axhline(PROXIMA_LY, ls=(0, (4, 3)), color=INK2, lw=1)
ax2.text(7, PROXIMA_LY + 0.05, "Proxima Cen today", color=INK2, fontsize=8, va="bottom")
ax2.set(xscale="log", xlim=(6, XLIM2), ylim=(0, 4.6), xlabel="time " + ("ago" if PAST else "from now") + " (thousand years)")
tk = [v for v in (10, 30, 100, 300, 1000, 3000, 10000, 30000) if v < ax2.get_xlim()[1]]
ax2.set_xticks(tk, [f"{v:,}" for v in tk])
ax2.minorticks_off()
ax2.set_ylabel("closest approach (light years)")

# titles and legend
SUPP = (DIR / "lit_ranked.ecsv").exists()          # the literature-RV supplement
fig.text(0.015, 0.955, "The ten closest " + ("past" if PAST else "future") + " passes of the Sun"
         + (": stars without a usable DR4 radial velocity" if SUPP else " in Gaia DR4"), fontsize=14, fontweight="bold")
fig.text(0.015, 0.880, (f"Stars within {LIMIT_PC} pc that the DR4 survey misses, with a literature RV (SIMBAD) and DR4 or older astrometry. "
         if SUPP else f"Stars now within {LIMIT_PC} pc with a DR4 radial velocity, after astrometric and RV quality cuts. ")
         + "Monte Carlo over each star's full astrometric covariance and RV error.\n"
         + "'All known effects' adds Gaia systematics, gravitational redshift, potential uncertainty, molecular clouds, "
         "field-star encounters and the Sun's gravity.", fontsize=9.5, color=INK2)
ax1.set_title("Closest approach  (bars: 68% thick, 95% thin)", loc="left", fontsize=10.5, pad=24)
ax1.plot([], [], "o-", color=BLUE, lw=3, ms=5, label="straight line")
ax1.plot([], [], "D-", color=ORANGE, lw=3, ms=5, label="in Galactic potential")
ax1.plot([], [], "s-", color=AQUA, lw=3, ms=5, label="all known effects")
ax1.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=3, fontsize=9, handlelength=1.8, borderaxespad=0.2)
ax2.set_title("When, and how close  (" + ("all known effects" if FULL else "Galactic potential") + ", 1,000 draws each)", loc="left", fontsize=10.5, pad=24)
OUTPNG = "top10_past_encounters.png" if PAST else "top10_encounters.png"
fig.savefig(DIR / OUTPNG, dpi=170)
print("wrote", OUTPNG)
