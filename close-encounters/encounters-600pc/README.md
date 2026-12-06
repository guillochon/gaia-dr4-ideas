# Close encounters out to 600 pc: DR4 survey plus literature-RV supplement

This folder is the [300 pc combined figure](../encounters-combined/README.md) with the search volume doubled in radius. It holds both the Gaia DR4 survey and the literature-RV supplement out to 600 pc.

![future](top20_encounters.png)
![past](top20_past_encounters.png)

## What changes beyond 300 pc: almost nothing

- **One new star in the future list:** Gaia DR3 6913732624445112832, now 317 pc away. It passes at **2.2 ± 0.9 ly in 2.9 Myr** and enters at #9. Its RV is from Gaia DR3; it has no usable DR4 RV.
- **No change in the past list,** which is identical to the 300 pc one.
- **Few close passes from the shell:**
  - **DR4 survey:** of the 561 stars in the 300–600 pc shell that pass the cuts and the straight-line prefilter, 23 come within 3 pc (9.8 ly). The closest of them reaches 3.25 ly, which isn't enough for the top 20.
  - **Supplement:** 10 shell stars come within 3 pc, and only the one above makes it into the top 20.

The 300–600 pc shell is 7× the volume, so why does it add so little?

- **Quality cuts favour bright stars.** A DR4 RV with S/N ≥ 10 needs G_RVS ≲ 14. At 450 pc that means absolute magnitude ≲ 5.7: G dwarfs and brighter. The M dwarfs that dominate encounters close to the Sun drop out. The parallax/error > 10 cut has a similar effect.
- **The time window is ±20 Myr.** A star 450 pc away needs to approach at > 22 km/s to reach perihelion within it. Passes from the shell are therefore mostly 5–20 Myr away, where the Monte Carlo ranges are wide.
- **Encounters within a few light years are rare.** The expected number scales with the time window, not the volume, and passes within ±5 Myr are already covered by stars inside 300 pc.

## Pipeline (run from the repository root)

1. `python encounters-600pc/fetch600.py`: Gaia@AIP query for the 300–600 pc shell, with the same server-side prefilter as `fetch300.py`. It is stacked with the 300 pc rows into `prefilter_600pc.ecsv` (git-ignored, rebuilt from the two cached files).
2. `python encounters-300pc/survey300.py encounters-600pc`: Galactic-potential perihelia, writing `ranked.ecsv`.
3. `python encounters-lit-rv/fetch_simbad.py encounters-600pc/lit-rv 600`, then `python encounters-lit-rv/lit_survey.py encounters-600pc/lit-rv encounters-600pc`: the supplement, for SIMBAD stars within 600 pc that are not in the DR4 sample.
4. `python encounters-100pc/mc_top.py encounters-600pc --top 30 [--past]` and `python encounters-100pc/mc_effects.py encounters-600pc --top 30 [--past]`; then `python encounters-lit-rv/lit_mc.py encounters-600pc/lit-rv` and `python encounters-lit-rv/lit_vizier.py encounters-600pc/lit-rv`.
5. `python encounters-combined/plot_combined.py --survey encounters-600pc --lit encounters-600pc/lit-rv --out encounters-600pc --limit 600 [--past]`.
