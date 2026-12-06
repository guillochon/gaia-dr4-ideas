"""Stage 2: quality cuts, SIMBAD names, ranked list.

Cuts (all must hold):
  unreliable_astrometry == False, ruwe < 1.4, parallax_over_error > 10   (astrometry)
  rv_expected_sig_to_noise >= 10                                         (RV: below this DR4
      RVs pile up at -300..-900 km/s, i.e. noise that fakes approaching stars)
  not a white dwarf (bp_rp < 1 and M_G > 10): RVS velocities of white dwarfs are meaningless
Writes ranked.ecsv (passes cuts) and rejected_rv.ecsv (astrometry ok, RV failed).
"""
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.table import Table

HERE = Path(__file__).parent
FLAGS = ["source_id", "ra", "dec", "unreliable_astrometry", "ruwe", "parallax_error", "parallax_over_error",
         "radial_velocity_error", "rv_nb_transits", "rv_expected_sig_to_noise", "rvs_spec_sig_to_noise",
         "rv_renormalised_gof", "grvs_mag", "teff"]


def simbad_names(ids):
    """Main SIMBAD identifiers via TAP (Harvard mirror; the CDS endpoint was down), keyed on Gaia DR3 ids
    (DR4 source_ids of these stars are their DR3 ids)."""
    import pyvo
    svc = pyvo.dal.TAPService("https://simbad.harvard.edu/simbad/sim-tap")
    from concurrent.futures import ThreadPoolExecutor

    def one(chunk):
        lst = ",".join(f"'Gaia DR3 {x}'" for x in chunk)
        return svc.search(f"SELECT b.main_id, i.id FROM ident i JOIN basic b ON b.oid = i.oidref WHERE i.id IN ({lst})").to_table()

    out = {}
    with ThreadPoolExecutor(max_workers=4) as ex:
        for tab in ex.map(one, [ids[i:i + 200] for i in range(0, len(ids), 200)]):
            for row in tab:
                out[int(str(row["id"]).split()[-1])] = " ".join(str(row["main_id"]).split())
    return out


def main():
    c = Table.read(HERE / "candidates.ecsv").to_pandas()
    f = Table.read(HERE / "candidates_full.ecsv")[FLAGS].to_pandas()
    m = c.merge(f, on="source_id")
    m["M_G"] = m.G + 5 * np.log10(m.parallax / 100)
    astro = (m.unreliable_astrometry == False) & (m.ruwe < 1.4) & (m.parallax_over_error > 10)  # noqa: E712
    wd = (m.bp_rp < 1.0) & (m.M_G > 10)
    rv_ok = (m.rv_expected_sig_to_noise >= 10) & ~wd
    good = m[astro & rv_ok].sort_values("d_gal_pc")
    bad_rv = m[astro & ~rv_ok].sort_values("d_gal_pc")
    print(f"{len(m)} candidates -> astrometry ok {astro.sum()} -> RV ok {len(good)}")
    print(f"rejected for RV: median RV {bad_rv.rv.median():.0f} km/s, "
          f"{(bad_rv.rv < 0).mean():.0%} negative (vs {(good.rv < 0).mean():.0%} for the kept ones)")

    names = simbad_names([int(i) for i in good.source_id])
    good["simbad"] = good.source_id.map(lambda i: names.get(int(i), ""))
    Table.from_pandas(good).write(HERE / "ranked.ecsv", format="ascii.ecsv", overwrite=True)
    Table.from_pandas(bad_rv).write(HERE / "rejected_rv.ecsv", format="ascii.ecsv", overwrite=True)
    cols = ["source_id", "simbad", "dist_pc", "G", "bp_rp", "rv", "radial_velocity_error", "rv_expected_sig_to_noise",
            "ruwe", "t_gal_Myr", "d_gal_pc", "d_gal_ly", "d_lin_pc"]
    with pd.option_context("display.width", 250, "display.max_columns", 20):
        print("\nFUTURE")
        print(good[good.t_gal_Myr > 0][cols].head(20).round(3).to_string(index=False))
        print("\nPAST")
        print(good[good.t_gal_Myr < 0][cols].head(12).round(3).to_string(index=False))


if __name__ == "__main__":
    main()
