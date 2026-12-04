"""Third category, 'all known effects', for the top 10 of a survey (effects.py), plus an error budget.

Usage: python mc_effects.py [SURVEY_DIR]   (default: this folder)
Reads SURVEY_DIR/mc_top.json (from mc_top.py) and the full DR4 rows; adds d_full_ly /
t_full_Myr to mc_top.json and the samples to mc_top.npz; writes effects_budget.json and
effects_budget.md. Each budget line adds one effect at a time to the nominal model
(measurement errors as published + fixed Galactic potential).
"""
import json
import sys
from pathlib import Path

import numpy as np
from astropy.table import Table

HERE = Path(__file__).parent
PAST = "--past" in sys.argv          # work on mc_past.* (backward integration) instead of mc_top.*
# --top N: work on mc_top<N>.* (from mc_top.py --top N); no error budget then
_argv = sys.argv[1:]
TOP = int(_argv[_argv.index("--top") + 1]) if "--top" in _argv else 10
ARGS = [a for i, a in enumerate(_argv) if a not in ("--past", "--top") and not (i and _argv[i - 1] == "--top")]
DIR = Path(ARGS[0]).resolve() if ARGS else HERE
OUT = ("mc_past" if PAST else "mc_top") + ("" if TOP == 10 else str(TOP))
BUDGET = "effects_budget_past" if PAST else "effects_budget"
sys.path.insert(0, str(HERE.parent / "gaia-dr4-3619192060701871872"))
import simulate as S  # noqa: E402
import effects as E  # noqa: E402
import parallel as P  # noqa: E402

N_FULL, N_BUDGET = 5000, 2000
LABELS = {"meas": "error inflation x1.2", "gaia_sys": "Gaia systematics (plx/pm/RV zero points)",
          "grav_z": "gravitational redshift", "potential": "Galactic potential parameters",
          "clouds": "molecular clouds", "field": "unseen field-star encounters", "sun_grav": "Sun's own gravity"}


def q(a):
    return dict(zip(["p2.5", "p16", "p50", "p84", "p97.5"], np.percentile(a, [2.5, 16, 50, 84, 97.5]).round(4).tolist()))


def main():
    S.below_normal_priority()
    rec = json.loads((DIR / f"{OUT}.json").read_text(encoding="utf-8"))
    full = Table.read(next([DIR / "candidates_full.ecsv"] if (DIR / "candidates_full.ecsv").exists() else DIR.glob("prefilter_*pc.ecsv")))
    full.add_index("source_id")
    arrays = dict(np.load(DIR / f"{OUT}.npz"))
    budget = []
    for r in rec:
        sid = r["source_id"]
        row = full.loc[sid]
        t_end = max(abs(r["t_gal_Myr"]["p97.5"]), abs(r["t_gal_Myr"]["p2.5"])) * 1.35 + 0.05
        d, t = P.perihelia_par(row, N_FULL, (S.SEED + 7, sid, 0), t_end, backward=PAST)
        d *= S.PC_LY
        r["d_full_ly"], r["t_full_Myr"] = q(d), q(t)
        arrays[f"{sid}_d_full"], arrays[f"{sid}_t_full"] = d, t
        if TOP != 10:
            print(f"{sid:>20} {r['name'] or '':<24} all effects {r['d_full_ly']['p50']:.3f} ly")
            continue
        b0, _ = P.perihelia_par(row, N_BUDGET, (S.SEED + 7, sid, 1), t_end, on=(), backward=PAST)
        b0 *= S.PC_LY
        line = {"source_id": sid, "name": r["name"], "nominal_p50": float(np.median(b0)),
                "nominal_width": float(np.subtract(*np.percentile(b0, [84, 16])) / 2)}
        for k, eff in enumerate(E.ALL):
            de, _ = P.perihelia_par(row, N_BUDGET, (S.SEED + 7, sid, 2 + k), t_end, on=(eff,), backward=PAST)
            de *= S.PC_LY
            w = float(np.subtract(*np.percentile(de, [84, 16])) / 2)
            line[eff] = {"shift_ly": float(np.median(de) - line["nominal_p50"]),
                         "extra_width_ly": float(np.sqrt(max(w * w - line["nominal_width"] ** 2, 0.0)))}
        line["all_p50"], line["all_width"] = float(np.median(d)), float(np.subtract(*np.percentile(d, [84, 16])) / 2)
        budget.append(line)
        print(f"{sid:>20} {r['name'] or '':<24} potential {r['d_gal_ly']['p50']:.3f}  "
              f"all effects {r['d_full_ly']['p50']:.3f} [{r['d_full_ly']['p16']:.3f}, {r['d_full_ly']['p84']:.3f}] ly")
    (DIR / f"{OUT}.json").write_text(json.dumps(rec, indent=2, ensure_ascii=False), encoding="utf-8")
    np.savez_compressed(DIR / f"{OUT}.npz", **arrays)
    if TOP != 10:
        return
    (DIR / f"{BUDGET}.json").write_text(json.dumps(budget, indent=2, ensure_ascii=False), encoding="utf-8")

    hdr = "| star | nominal | " + " | ".join(LABELS[e] for e in E.ALL) + " | all effects |\n"
    hdr += "|---|---|" + "---|" * len(E.ALL) + "---|\n"
    rows = []
    for b in budget:
        name = (b["name"] or f"Gaia DR4 {b['source_id']}").replace("NAME ", "")
        cells = [f"{b[e]['shift_ly']:+.3f} / ±{b[e]['extra_width_ly']:.3f}" for e in E.ALL]
        rows.append(f"| {name} | {b['nominal_p50']:.3f} ± {b['nominal_width']:.3f} | " + " | ".join(cells)
                    + f" | {b['all_p50']:.3f} ± {b['all_width']:.3f} |")
    (DIR / f"{BUDGET}.md").write_text(
        "# Error budget for closest approach" + (", past passes" if PAST else "") + " (light years)\n\n"
        "Nominal: published Gaia errors, fixed Galactic potential (median ± half the 16–84% width).\n"
        "Each effect column: median shift / extra spread (in quadrature) when that effect alone is added.\n"
        f"Draws: {N_BUDGET:,} per budget line, {N_FULL:,} for 'all effects'.\n\n" + hdr + "\n".join(rows) + "\n",
        encoding="utf-8")
    print(f"wrote {BUDGET}.md")


if __name__ == "__main__":
    main()
