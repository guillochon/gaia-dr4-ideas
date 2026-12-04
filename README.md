# Close stellar encounters with the Sun in Gaia DR4

This project looks for stars that will pass, or have passed, within a few light years of the Sun. It uses Gaia DR4 astrometry and radial velocities, queried from the Gaia@AIP TAP service.

It started from one star, **Gaia DR4 3619192060701871872**. That M dwarf is now 160 ly away and passes about 2.3 ly from the Sun in about 1.4 Myr. The work then grew into surveys of every DR4 star with a radial velocity within 100 pc and within 300 pc.

![Monte Carlo of the encounter of Gaia DR4 3619192060701871872](gaia-dr4-3619192060701871872/encounter_montecarlo.png)

## Contents

| folder | what is in it |
|---|---|
| [`gaia-dr4-3619192060701871872/`](gaia-dr4-3619192060701871872/) | the original star. Data fetch, Monte Carlo (`simulate.py`), 4-panel figure (`plot.py`), neighbour and perturber checks, sensitivity to the Galactic potential and molecular clouds. |
| [`gaia-dr4-1132123559268892288/`](gaia-dr4-1132123559268892288/) | the same 4-panel analysis for the closest pass that only appears once the survey reaches 300 pc: 1.3 ly in 2.6 Myr, with a large model uncertainty. Already in Bailer-Jones 2022 (0.90 pc), flagged there as a known binary |
| [`encounters-100pc/`](encounters-100pc/) | survey of all 190,751 DR4 stars within 100 pc that have a radial velocity: ranking, top-10 Monte Carlo, "all known effects" model (`effects.py`), error budget, comparison with published catalogs (`catalog_check.md`) |
| [`encounters-combined/`](encounters-combined/) | the 20 closest future and past passes from the DR4 survey and the literature-RV supplement together, marking which RVs are from Gaia |
| [`encounters-600pc/`](encounters-600pc/) | the combined DR4 + literature-RV top 20 with the search extended to 600 pc; only one new star makes the list |
| [`encounters-lit-rv/`](encounters-lit-rv/) | stars the DR4 surveys miss (no usable DR4 radial velocity, or a binary's RUWE), using literature RVs from SIMBAD, checked against VizieR; future and past top 10 |
| [`encounters-300pc/`](encounters-300pc/) | the survey extended to 300 pc (3,400 candidates after a server-side prefilter), with the same top-10 analysis and a cross-check against the catalogs, for future and past passes |

Each folder has its own README with the method details and results tables.

## Three levels of modelling

Every encounter is computed three ways. Each Monte Carlo draw samples the full 6-parameter Gaia astrometric covariance and the radial-velocity error.

1. **Straight line.** Unaccelerated motion relative to the Sun.
2. **Galactic potential.** The star and the Sun are integrated together in a Miyamoto–Nagai disc + Plummer bulge + NFW halo model.
3. **All known effects.** Every source of uncertainty we know how to model, drawn independently in each draw:
   - Gaia errors inflated ×1.2;
   - parallax, proper-motion frame and radial-velocity zero points;
   - gravitational redshift;
   - uncertainty in the potential's parameters;
   - ten nearby molecular-cloud complexes;
   - random encounters with unseen field stars, applied to both the star and the Sun;
   - the Sun's own gravity.

   Each draw has its own copy of the Sun, so the star and the Sun always feel the same Galaxy.

## Headline results

**Gaia DR4 3619192060701871872** (all known effects): closest approach **2.29 ± 0.08 ly** in **1.42 Myr**.
- In a straight line it would pass at 2.03 ly. The Galactic tide pushes the encounter about 0.3 ly further out.
- Among DR4 stars within 100 pc, it is the third-closest future pass after Gliese 710 and LSPM J2146+3813.
- It is the closest pass not in any published catalog. DR3 measured its astrometry but not its radial velocity, so it could not have been found before DR4.

**Within 300 pc** it ranks 6th. Five of the top ten are stars 100–210 pc away, beyond the 100 pc survey, that arrive in 2–9 Myr. Three of them are already in published catalogs; 526024298511536640 and 4480158353016525056 are not.
- For these long trips the Galactic tide changes the result by several light years. The remaining uncertainty is dominated by the Galaxy model, not by Gaia.
- Two of them disagree with published integrations; see [`encounters-300pc/README.md`](encounters-300pc/README.md).

**Past passes within 300 pc.** The same stars integrated backward 20 Myr ([details](encounters-300pc/README.md#past-passes)).

![The ten closest past passes](encounters-300pc/top10_past_encounters.png)

- The best-determined close pass is UCAC4 237-008148, 0.69 ± 0.02 ly 1.17 Myr ago, in agreement with Bailer-Jones 2018.
- HD 32816 (an A0 star now 249 pc away, 1.6 ± 1.4 ly 5.2 Myr ago) and Gaia DR4 2773250629157880192 (2.5 ± 3.4 ly 8.4 Myr ago) are in no catalog. Both would miss by 13–17 ly in a straight line, so they depend entirely on the Galactic tide model.
- Eight of the ten past passes are in Bailer-Jones 2018 or 2022, and agree for the short trips.
- Of the bright stars in the sky-color-history list, only ζ Lep (1.27 pc, 820 kyr ago) has good enough DR4 data to be in the survey; it agrees with that list. θ Col has no DR4 radial velocity; with its Hipparcos-era RV our potential puts it at 0.97 pc 5.1 Myr ago.

**Both lists together** ([details](encounters-combined/README.md)): the 20 closest future and past passes. Filled markers show an RV from Gaia, open markers an RV from another source. A gray bar marks a likely binary whose range widens when its astrometric errors are scaled by its RUWE. Extending the search to 600 pc ([details](encounters-600pc/README.md)) adds one star to the future top 20 and none to the past list.

![closest 20 future passes](encounters-combined/top20_encounters.png)

**Stars without a usable DR4 radial velocity** ([details](encounters-lit-rv/README.md)). The DR4 surveys need a DR4 RV and RUWE < 1.4. A supplement with literature RVs adds back stars such as:
- **Scholz's Star:** 1.38 ± 0.03 ly (0.42 pc) 75 kyr ago, with DR4 astrometry, farther than the 0.25 pc of Mamajek et al. 2015. Its DR4 solution has RUWE 35, so the error is optimistic.
- **HD 7977:** published as passing under 0.05 pc 2.8 Myr ago (BJ22, Gaia DR3). With DR4 astrometry it is 2.2 ± 0.1 ly (0.68 pc), because its tiny proper motion changed between releases. It is a likely astrometric binary (RUWE 2.4).
- **UCAC4 574-064555:** 0.59 ± 0.16 ly in 1.16 Myr, but with RUWE 19 (BJ22 flagged it as dubious).

## Prior work on finding close stellar encounters

This summary covers the papers read for the catalog comparison (full texts retrieved via SciX). The [Gliese 710](https://en.wikipedia.org/wiki/Gliese_710) flyby, about 0.05–0.06 pc from the Sun in about 1.3 Myr, is the benchmark every study recovers.

- **Bailer-Jones et al. 2018, A&A 616, A37** ([2018A&A...616A..37B](https://scixplorer.org/abs/2018A%26A...616A..37B/abstract)). Uses all 7.2 million Gaia DR2 stars with full 6D phase-space data.
  - **Method:** orbits are integrated through a Galactic potential, and the correlated uncertainties are propagated by Monte Carlo resampling. Spurious data are then filtered out.
  - **Results:** 694 stars have median closest-approach distances under 5 pc, all within 15 Myr from now. 26 have at least a 50% chance of coming within 1 pc, and 7 within 0.5 pc. All but one were new.
  - **Gliese 710:** it has a 95% probability of coming within 0.08 pc, and the largest impulse on the Oort cloud.
  - **Earlier claims:** several encounters claimed before Gaia DR2 are refuted.
- **Bobylev & Bajkova 2020, Astron. Lett. 46, 245** ([2020AstL...46..245B](https://scixplorer.org/abs/2020AstL...46..245B/abstract)). Recomputes 36 candidates from the literature (mostly DR2 kinematics) with three methods: straight line, epicyclic approximation, and orbit integration in an axisymmetric potential.
  - The epicyclic approximation is reliable only within ±1 Myr.
  - New: Gaia DR2 3130033734235815424 passed at 0.30 ± 0.10 pc, 0.62 Myr ago.
- **Bobylev & Bajkova 2021, Astron. Lett. 47, 180** ([2021AstL...47..180B](https://scixplorer.org/abs/2021AstL...47..180B/abstract)). Repeats the analysis with Gaia EDR3 kinematics.
  - **Method:** compares straight-line motion, an axisymmetric potential, and a potential with a spiral density wave. All three give similar answers.
  - **Results:** Gliese 710 passes at 0.020 ± 0.007 pc in 1.320 Myr. Gaia EDR3 510911618569239040 passed at about 0.06 pc, 2.86 Myr ago.
- **Bailer-Jones 2022, ApJL 935, L9** ([2022ApJ...935L...9B](https://scixplorer.org/abs/2022ApJ...935L...9B/abstract)). The Gaia DR3 search, over about 30 million stars with radial velocities.
  - **Method:**
    - screen all stars with the straight-line approximation on 50 resampled surrogates each;
    - for anything that comes within 5 pc, integrate the surrogates through a three-component axisymmetric potential;
    - refine with 1,000 surrogates.
  - **Results:** 1,768 stars have median closest approaches under 5 pc, and 59 under 1 pc. Gliese 710 comes to 0.064 pc in 1.29 Myr.
  - **Assumption:** the paper argues that encounters with other individual stars along the way can be neglected, so a smooth potential is enough.
- **Bobylev & Bajkova 2022, Astron. Lett. 48, 542** ([2022AstL...48..542B](https://scixplorer.org/abs/2022AstL...48..542B/abstract)). Gaia DR3.
  - 31 stars come within 1 pc, 15 of them reported as candidates for the first time.
  - Gliese 710 passes at 0.052 ± 0.002 pc in 1.324 Myr. HD 7977 passed at 0.071 pc, 2.83 Myr ago.
  - The white dwarf WD 0810-353 is listed at 0.150 pc in 29 kyr.
- **Fernandez-Puig et al. 2026, arXiv:2605.16496** ([2026arXiv260516496F](https://scixplorer.org/abs/2026arXiv260516496F/abstract)). Straight-line encounters for a complete sample of nearby stars, combining Gaia DR3 with additional radial velocities.
  - **Corrections:** radial velocities are corrected for gravitational redshift and convective blueshift. Binaries and common-proper-motion pairs are handled explicitly.
  - **Rate:** for stars within 25 pc, there are 10.6 ± 4.5 encounters within 1 pc per Myr, or one every ~95 kyr.
  - **Gliese 710:** 0.0621 pc in about 1.3 Myr. A pass that close happens only about once per ~50 Myr.

**What this project adds:**
- **DR4 radial velocities.** A SciX full-text search found no published encounter study using Gaia DR4 yet. DR4 adds radial velocities for stars that had none in DR3, and that is how Gaia DR4 3619192060701871872 turns up.
- **The "all known effects" model.** Earlier studies propagate Gaia's measurement errors and some of them compare Galaxy models. Here, molecular clouds, field-star encounters (acting on the Sun too), potential-parameter uncertainty, zero points and redshift are all sampled in the same Monte Carlo.
- **Agreement:** where the samples overlap, results match BJ22 to about 0.02 pc for short trips.
- **Disagreement:** for the multi-Myr trips of distant stars, our integrated distances differ substantially from the published ones. That is still unresolved.

## Reproducing

Python 3 with `numpy`, `astropy`, `matplotlib`, `pandas`, `pyvo` and `requests`.

1. **Get a token.** Gaia DR4 queries need a Gaia@AIP token in the environment variable `GAIA_AIP`, or in a `.env` file at the repository root containing `GAIA_AIP=...`. `.env` is git-ignored.
2. **Single star.** In `gaia-dr4-3619192060701871872/`, run `fetch.py`, then `simulate.py`, then `plot.py`. `simulate.py` and `plot.py` also take another star's folder as an argument. That folder must contain a `gaia_dr4_source.ecsv` with the star's row.
3. **Surveys.** Run the scripts in each survey folder in the order listed in that folder's README.
4. **Parallel runs.** The Monte Carlo scripts spread their draws over all cores (`gaia-dr4-3619192060701871872/parallel.py`; set `GAIA_DR4_WORKERS` to change the count), at below-normal priority. The 'all known effects' model runs about 8× faster on 16 cores. The Galactic-potential integration is already fast as vectorised numpy and stays serial unless the job is large. Batched Gaia@AIP queries run two at a time with retries, since the service answers 504 under load. The random streams are seeded per star and per chunk, so a rerun reproduces itself but not the numbers committed before this change, which came from one serial stream; they agree within the Monte Carlo noise.

Not committed, because they are large and can be regenerated:
- the Monte Carlo sample files (`*.npz`);
- the full 100 pc DR4 extract (`dr4_rv_within_100pc.ecsv`, made by `perturbers.py` / `survey.py`);
- the 100 pc straight-line perihelia table (`perihelia_linear.parquet`).

Figures, rankings, summary JSON and the inputs of the 300 pc prefilter are committed.
