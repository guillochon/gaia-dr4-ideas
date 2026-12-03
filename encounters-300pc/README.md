# Close stellar encounters with the Sun: Gaia DR4, stars within 300 pc

This extends `../encounters-100pc` out to 300 pc. It reuses that folder's scripts, and the integrator and star loader from `../gaia-dr4-3619192060701871872/simulate.py`.

![top 10](top10_encounters.png)

## Pipeline

1. **`fetch300.py`** runs a server-side prefilter on Gaia@AIP:
   - parallax > 3.333 mas;
   - a DR4 radial velocity;
   - the same quality cuts as the 100 pc survey: RUWE < 1.4, parallax/error > 10, expected RV S/N ≥ 10;
   - straight-line closest approach < 10 pc, within 20 Myr.

   It returns 3,401 stars and writes `prefilter_300pc.ecsv`, with all columns.
2. **`survey300.py`** drops stars with unreliable astrometry and white dwarfs (3,400 remain). It then:
   - integrates each star and the Sun through the Galactic potential, 20 Myr forward and 20 Myr back;
   - drops passes at the edge of that window;
   - keeps closest approaches under 3 pc (296 stars);
   - names the stars from SIMBAD.

   Writes `ranked.ecsv`.
3. **`../encounters-100pc/mc_top.py ../encounters-300pc`** runs the straight-line and Galactic-potential Monte Carlo for the 10 closest future passes.
4. **`../encounters-100pc/mc_effects.py ../encounters-300pc`** runs the "all known effects" Monte Carlo (5,000 draws) and the error budget (`effects_budget.md`).
5. **`../encounters-100pc/plot_top.py ../encounters-300pc 300`** draws the figure.

## The three models

| model | what it includes |
|---|---|
| straight line | Gaia astrometry and RV with their full covariance, unaccelerated motion |
| Galactic potential | the same draws, with star and Sun integrated in a fixed disc + bulge + halo potential |
| all known effects | everything that can move the answer, each drawn independently in every Monte Carlo draw (list below) |

The "all known effects" model adds:
- Gaia errors inflated by ×1.2;
- Gaia zero-point systematics: parallax, proper-motion frame and RV;
- gravitational redshift;
- uncertainty in the potential parameters: disc mass ±10%, disc thickness ±15%, halo mass ±20%;
- ten nearby molecular-cloud complexes with uncertain masses, distances and motions;
- random encounters with unseen field stars, applied to both the star and the Sun;
- the Sun's own gravity.

See `../encounters-100pc/effects.py` for the details.

## Ten closest future passes (light years; median, ± half the 68% range)

| # | star | now at | straight line | Galactic potential | all known effects | when |
|---|---|---|---|---|---|---|
| 1 | Gliese 710 (HD 168442) | 19 pc | 0.17 | 0.175 | **0.171 ± 0.008** | 1.28 Myr |
| 2 | Gaia DR4 1132123559268892288 | 208 pc | 3.11 | 1.38 | **1.33 ± 0.47** | 2.6 Myr |
| 3 | LSPM J2146+3813 | 7 pc | 1.85 | 1.85 | **1.84 ± 0.01** | 82 kyr |
| 4 | LAMOST J045521.42+114441.2 | 108 pc | 1.89 | 1.89 | **1.81 ± 0.08** | 1.7 Myr |
| 5 | UCAC4 869-006293 | 170 pc | 7.13 | 2.03 | **1.91 ± 1.22** | 4.4 Myr |
| 6 | **Gaia DR4 3619192060701871872** | 49 pc | 2.03 | 2.33 | **2.29 ± 0.08** | 1.42 Myr |
| 7 | Gaia DR4 526024298511536640 | 120 pc | 13.8 | 2.67 | **2.98 ± 1.40** | 9 Myr |
| 8 | UCAC4 464-006057 | 31 pc | 2.84 | 2.74 | **2.69 ± 0.04** | 0.92 Myr |
| 9 | Gaia DR4 4480158353016525056 | 197 pc | 10.5 | 2.98 | **2.56 ± 0.73** | 5.1 Myr |
| 10 | Ross 248 | 3.2 pc | 2.99 | 2.99 | **2.97 ± 0.01** | 36 kyr |

The straight-line and Galactic-potential columns are for the nominal (published) Gaia values, from `ranked.ecsv`. The Monte Carlo medians of those two models are in `mc_top.json`.

**Past** passes found in the same run: HD 32816 (A0 star, now at 249 pc) passed 0.25 ly from the Sun 5.2 Myr ago. UCAC4 237-008148 passed 0.69 ly away 1.2 Myr ago. Both are in `ranked.ecsv`.

### What changes going out to 300 pc

- **Five of the ten were not in the 100 pc list.** They are all 100–210 pc away now and take 2–9 Myr to arrive. Three are already published: 1132… (BJ22), LAMOST J0455+1144 (BJ22, BB22) and UCAC4 869-006293 (BJ18). Only 526… and 4480… appear in no catalog (see below).
- **The target drops from 3rd to 6th place**, but it is still the closest pass *found only in DR4*: it is the only top-10 star without a DR3 radial velocity.
- **The four longest trips are uncertain.** For 1132…, UCAC4 869, 526… and 4480…:
  - The Galactic tide changes the answer by several light years. Under straight-line motion they would miss by 3–14 ly.
  - Their uncertainty is dominated by what we don't know about the Galaxy, not by Gaia. In `effects_budget.md` the largest terms for these stars are the potential parameters and, for 526… and 4480…, the molecular clouds.
  - Their 95% ranges span roughly 0.3–5 ly. Treat them as candidates.
- The vertical tide alone shifts a star by about 4πGρ₀·|z|·t²/3. For 1132… (z ≈ 118 pc, t = 2.6 Myr) that is about 1.5 pc, and for UCAC4 869 about 3.5 pc. Shifts of this size are what the integration shows.

## Comparison with published catalogs

The comparison uses Bailer-Jones 2018 (DR2), Bailer-Jones 2022 (DR3), Bobylev & Bajkova 2020/2021/2022, and Fernandez-Puig et al. 2026. See `../encounters-100pc/catalog_check.md` for the stars within 100 pc.

| star | published | this work (Galactic potential) |
|---|---|---|
| LAMOST J0455+1144 (3295253979286613376) | BJ22: 0.559 pc at 1.69 Myr; BB22: 0.556–0.596 pc at 1.74 Myr | 0.579 pc at 1.71 Myr: **agrees** |
| 1132123559268892288 | BJ22: 0.90 pc (0.78–1.03) at 2.58 Myr, flagged as a known binary | 0.42 pc at 2.63 Myr: same time, **closer by 0.5 pc** |
| UCAC4 869-006293 (1722612190157591680) | BJ18 (DR2): 1.77 pc (1.43–2.17) at 4.48 Myr | 0.62 pc at 4.50 Myr: same time, **much closer** |
| 526024298511536640 | not in any catalog | 0.77 pc at 9.5 Myr |
| 4480158353016525056 | not in any catalog | 0.91 pc at 5.2 Myr |

Notes:
- All five stars had a DR3 RV as well as a DR4 one. They agree within errors, except 526…: DR3 gives −9.9 km/s and DR4 gives −12.3 km/s.
- 526… and 4480… are probably absent from BJ22 because:
  - their DR3 RV puts them past BJ22's 1 pc cut;
  - or they were filtered out as too long-range; at 9.5 Myr, 526… is at the edge of what anyone integrates.
- **Open discrepancy.** For 1132… and UCAC4 869, the published integrations give distances close to *our straight-line* numbers. Our integration pulls them much closer.
  - Our integrator reproduces straight-line motion with gravity off, and converges in time step.
  - It agrees with BJ22 to about 0.02 pc for the short trips, where the potential barely matters.
  - The tide estimate above says pulls of this size are physical.
  - The difference in the Sun's and the star's height above the plane is the likely cause. It depends on the adopted solar z (astropy default 20.8 pc) and on how the vertical tide is modelled.

  Until that is resolved, treat these two distances as model dependent. The "all known effects" spread (±0.5 and ±1.2 ly) only partly covers it.

## Caveats

- **Completeness.** The survey only sees stars that are within 300 pc *now* and have a DR4 RV with S/N ≥ 10. A star 300 pc away moving at 50 km/s takes about 6 Myr to arrive, so beyond about 5 Myr the list is increasingly incomplete. Faint M dwarfs at 200–300 pc mostly lack good RVs.
- **Binaries.** Orbital motion of an unresolved companion biases the measured velocity. The RUWE cut removes the worst cases, but not all. BJ22 flags 1132… as a known binary.
- **The Sun is not pulled by the listed stars themselves.** Each draw's Sun feels the Galaxy, the clouds and random field-star kicks, but not the specific stars in this table. The largest such effect is Gliese 710's pass at 1.28 Myr. It changes the Sun's velocity by about 2Gm/(bv) ≈ 7 m/s, which moves the Sun by about 0.03 ly by the time of the 1132… pass (2.6 Myr) and about 0.2 ly by the time of the 526… pass (9 Myr). Both are small against those stars' uncertainties. The star's own mass is also left out of the two-body focusing term, which is itself negligible.
- **Not modelled:** the bar and spiral arms (a time-dependent, non-axisymmetric Galaxy), stellar mass loss, and clouds beyond the ten largest nearby complexes.
