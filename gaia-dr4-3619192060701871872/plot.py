"""Figures from samples.npz (run simulate.py first)."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from simulate import PC_LY, PROXIMA_PC, KMS

import sys
HERE = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else Path(__file__).parent
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"   # straight line, Galactic potential, all known effects
plt.rcParams.update({
    "font.size": 10, "text.color": INK, "axes.labelcolor": INK2, "axes.edgecolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.axisbelow": True, "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False,
})

d = np.load(HERE / "samples.npz")
res = json.loads((HERE / "results.json").read_text())
e2, e3 = d["e2"], d["e3"]
LY = PC_LY


def bplane(p):
    return (p @ e3) * LY, (p @ e2) * LY


fig, axes = plt.subplots(2, 2, figsize=(11, 9.2))
(ax1, ax2), (ax3, ax4) = axes

# (a) where the star is at closest approach, seen along its direction of motion
rng = np.random.default_rng(0)
sub = rng.choice(len(d["p_lin"]), 8000, replace=False)
SER = [(d["p_lin"][sub], BLUE, "straight line", 3), (d["p_gal"][:8000], ORANGE, "in Galactic potential", 2),
       (d["p_full"], AQUA, "all known effects", 1)]
for p, col, lab, z in SER:
    x, y = bplane(p)
    ax1.scatter(x, y, s=2, lw=0, alpha=0.35, color=col, rasterized=True, zorder=z)
    ax1.scatter([np.median(x)], [np.median(y)], s=40, color=col, edgecolor="white", lw=1.5, zorder=5, label=lab)
th = np.linspace(0, 2 * np.pi, 400)
for r, ls, txt in [(PROXIMA_PC * LY, "--", "Proxima Cen today (4.24 ly)")]:
    ax1.plot(r * np.cos(th), r * np.sin(th), ls, color=INK2, lw=1)
    ax1.text(0, -r - 0.12, txt, ha="center", va="top", color=INK2, fontsize=9)
ax1.plot(0, 0, marker="o", ms=9, color="#f2a600", mec=INK, mew=0.8, zorder=6)
ax1.text(0.12, 0.1, "Sun", color=INK, fontsize=9)
lim = PROXIMA_PC * LY * 1.15
ax1.set(xlim=(-lim, lim), ylim=(-lim - 0.45, lim), aspect="equal", adjustable="datalim",
        xlabel="offset across motion, in Galactic plane (ly)", ylabel="offset toward Galactic north (ly)")
ax1.set_title("Position at closest approach\n(view along the star's motion)", loc="left", fontsize=11)
ax1.legend(loc="upper right", markerscale=1, fontsize=9)

# (b) inset-style zoom of the clouds
for p, col, _, z in SER:
    x, y = bplane(p)
    ax2.scatter(x, y, s=3, lw=0, alpha=0.35, color=col, rasterized=True, zorder=z)
    for k, q in enumerate([0.68, 0.95]):
        # draw sample-covariance ellipses (68%, 95%)
        mu = np.array([x.mean(), y.mean()]); C = np.cov(x, y)
        w, V = np.linalg.eigh(C); s = np.sqrt(-2 * np.log(1 - q))
        ell = mu[:, None] + V @ (np.sqrt(w)[:, None] * s * np.stack([np.cos(th), np.sin(th)]))
        ax2.plot(*ell, color=INK, zorder=4, lw=1.0 if k == 0 else 0.8, ls="-" if k == 0 else ":")
XY = np.vstack([np.column_stack(bplane(p)) for p, *_ in SER])
lo2, hi2 = np.percentile(XY, 0.1, axis=0), np.percentile(XY, 99.9, axis=0)
pad = (hi2 - lo2) * 0.06
ax2.set(xlim=(lo2[0] - pad[0], hi2[0] + pad[0]), ylim=(lo2[1] - pad[1], hi2[1] + pad[1]))
ax2.set(xlabel="offset across motion, in Galactic plane (ly)", ylabel="offset toward Galactic north (ly)")
ax2.set_title("Zoom (axes not to scale)\n68% / 95% ellipses", loc="left", fontsize=11)

# (c) minimum distance
dl = np.linalg.norm(d["p_lin"], axis=1) * LY
dg = np.linalg.norm(d["p_gal"], axis=1) * LY
df = np.linalg.norm(d["p_full"], axis=1) * LY
allv = np.concatenate([dl, dg, df])
bins = np.linspace(*np.percentile(allv, [0.05, 99.95]), 90)
ax3.hist(df, bins, density=True, color=AQUA, alpha=0.6, label="all known effects", zorder=1)
ax3.hist(dl, bins, density=True, color=BLUE, alpha=0.7, label="straight line", zorder=2)
ax3.hist(dg, bins, density=True, color=ORANGE, alpha=0.7, label="in Galactic potential", zorder=2)
ax3.set_ylim(0, ax3.get_ylim()[1] * 1.55)
for k, (arr, col, nm) in enumerate([(dl, BLUE, "straight line"), (dg, ORANGE, "Galactic potential"), (df, AQUA, "all known effects")]):
    m = np.median(arr); lo, hi = np.percentile(arr, [16, 84])
    ax3.axvline(m, color=col, lw=1.5)
    yy = 0.96 - 0.075 * k
    ax3.plot([0.02, 0.06], [yy, yy], color=col, lw=3, transform=ax3.transAxes, solid_capstyle="butt")
    ax3.text(0.075, yy, f"{nm}: {m:.2f} +{hi - m:.2f}/−{m - lo:.2f} ly", transform=ax3.transAxes,
             color=INK, fontsize=9, va="center", zorder=6, bbox=dict(fc="white", ec="none", pad=1.5, alpha=0.85))
ax3.set(xlabel="closest approach to the Sun (ly)", ylabel="probability density")
ax3.set_title("Minimum distance", loc="left", fontsize=11)

# (d) distance vs time, straight-line paths for 300 samples + timing histogram
x0, vr = d["x0"], d["v_rel"]
tm = np.median(d["t_gal"])
sc = 34.4 / np.median(np.linalg.norm(vr, axis=1))      # time scale relative to the 3619... encounter
T0, T1 = tm - 0.45 * sc, tm + 0.45 * sc
t = np.linspace(T0, T1, 400)
for i in rng.choice(len(x0), 300, replace=False):
    r = np.linalg.norm(x0[i] + vr[i] * t[:, None], axis=1) * LY
    ax4.plot(t, r, color=BLUE, lw=0.4, alpha=0.15)
for r in d["track_d"]:
    ax4.plot(d["track_t"], r * LY, color=ORANGE, lw=0.4, alpha=0.15)
for r in d["track_full_d"]:
    ax4.plot(d["track_full_t"], r * LY, color=AQUA, lw=0.4, alpha=0.15)
ax4.plot([], [], color=BLUE, lw=1.5, label="straight line")
ax4.plot([], [], color=ORANGE, lw=1.5, label="in Galactic potential")
ax4.plot([], [], color=AQUA, lw=1.5, label="all known effects")
ax4.legend(loc="upper left", bbox_to_anchor=(0.0, 0.93), fontsize=9)
# inset: zoom on the bottom of the V, where the two models separate
ins = ax4.inset_axes([0.71, 0.36, 0.28, 0.50])
ins.set_facecolor("white"); ins.set_zorder(5)
IZ = (tm - 0.085 * sc, tm + 0.085 * sc)
IY = (max(0, min(np.percentile(a, 1) for a in (dl, dg, df)) - 0.2), max(np.percentile(a, 99) for a in (dl, dg, df)) + 0.3)
NI = 150 if sc > 0.8 else 40           # fewer lines when timing spread blurs the V
tz = np.linspace(*IZ, 300)
for i in rng.choice(len(x0), NI, replace=False):
    ins.plot(tz, np.linalg.norm(x0[i] + vr[i] * tz[:, None], axis=1) * LY, color=BLUE, lw=0.4, alpha=0.25)
for r in d["track_d"][:NI]:
    ins.plot(d["track_t"], r * LY, color=ORANGE, lw=0.4, alpha=0.25)
for r in d["track_full_d"][:NI]:
    ins.plot(d["track_full_t"], r * LY, color=AQUA, lw=0.4, alpha=0.25)
ins.set(xlim=IZ, ylim=IY, title="zoom at perihelion")
ins.title.set_fontsize(8)
ins.tick_params(labelsize=7)
ins.grid(True, color=GRID, lw=0.5)
ax4.indicate_inset_zoom(ins, edgecolor=INK2)
ax4.axhline(PROXIMA_PC * LY, ls="--", color=INK2, lw=1)
ax4.text(T0 + 0.01 * (T1 - T0), PROXIMA_PC * LY + 0.3, "Proxima Cen today", ha="left", color=INK2, fontsize=9)
ax4.set(xlim=(T0, T1), ylim=(0, 16), xlabel="time from now (Myr)", ylabel="distance from Sun (ly)")
tm = np.median(d["t_full"]); tlo, thi = np.percentile(d["t_full"], [16, 84])
ax4.axvspan(tlo, thi, color=AQUA, alpha=0.15, lw=0)
ax4.text(tm, 15.2, f"perihelion in {tm:.3f} ± {(thi - tlo) / 2:.3f} Myr", ha="center", color=INK, fontsize=9)
ax4.set_title("Approach (300 draws per model)\nband: perihelion time 16–84%, all known effects", loc="left", fontsize=11)

inp = res["inputs"]
fig.suptitle(f"Gaia DR4 {res['source_id']}: Monte Carlo of its solar encounter", x=0.01, ha="left",
             fontsize=13, fontweight="bold", color=INK)
fig.text(0.01, 0.94, va="top", s=
         f"ϖ = {inp['parallax_mas']:.3f} ± {inp['parallax_error']:.3f} mas,  "
         f"μ = ({inp['pmra']:.3f}, {inp['pmdec']:.3f}) mas/yr,  RV = {inp['radial_velocity_kms']:.2f} ± "
         f"{inp['radial_velocity_error']:.2f} km/s.  "
         f"{res['n_linear']:,} draws (straight line), {res['n_galaxy']:,} (Galactic potential), {res['n_full']:,} (all known effects).\n"
         "All known effects: Gaia errors ×1.2 and zero points, gravitational redshift, potential-parameter uncertainty, "
         "molecular clouds,\n"
         "unseen field-star encounters (star and Sun), the Sun's gravity.  All models sample the full 6-parameter astrometric covariance.",
         fontsize=9, color=INK2)
fig.tight_layout(rect=(0, 0, 1, 0.885))
fig.savefig(HERE / "encounter_montecarlo.png", dpi=160)
print("wrote encounter_montecarlo.png")
