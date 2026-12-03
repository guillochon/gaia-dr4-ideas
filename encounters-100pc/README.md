# Closest future stellar passes of the Sun: Gaia DR4, within 100 pc

![top 10](top10_encounters.png)

Same model as `../gaia-dr4-3619192060701871872/` (whose `simulate.py` this folder imports).

## Pipeline

1. `survey.py`: all **190,751** DR4 stars with parallax > 10 mas and an RV
   (`dr4_rv_within_100pc.ecsv`, from Gaia@AIP). Straight-line perihelion for all of them.
   The 1,182 whose straight-line perihelion is < 3 pc within ±15 Myr are integrated with the
   Sun in the Milky Way potential (`candidates.ecsv`).
2. `fetch_candidates.py`: full DR4 rows (covariances, flags) for those 1,182.
3. `rank.py`: quality cuts, then SIMBAD names (Harvard TAP mirror; the CDS one returned 404):
   - `unreliable_astrometry == False`, `ruwe < 1.4`, `parallax_over_error > 10`
     (removes many spurious "stars" at 5–7 pc with G ≈ 16–17 and BP−RP ≈ 1)
   - `rv_expected_sig_to_noise >= 10` and not a white dwarf. Below S/N ≈ 10, DR4 RVs of
     faint stars pile up at −300 to −900 km/s. That is noise, and it fakes close approaching
     passes: in the raw list these took most of the top 30.

   1,182 → 578 (astrometry) → **173** (RV). `ranked.ecsv` holds the kept stars; `rejected_rv.ecsv`
   holds those with good astrometry but a bad RV.
4. `mc_top.py`: Monte Carlo (50k straight-line, 5k Galactic-potential draws from the full
   covariance) for the 10 closest future passes → `mc_top.json`, `mc_top.npz`.
5. `mc_effects.py` → third category, **all known effects** (`effects.py`): each of 5,000 draws
   also gets its own Gaia systematics (parallax / proper-motion / RV zero points), inflated
   errors (×1.2), gravitational-redshift correction, Galactic-potential parameters, molecular
   clouds (10 complexes, uncertain masses, distances and motions), unseen field-star
   encounters (impulse kicks to star and Sun within 1 pc) and the Sun's own gravity. Each
   draw has its own copy of the Sun, so star and Sun always feel the same Galaxy.
   `effects_budget.md` adds one effect at a time to show what each contributes.
6. `plot_top.py [DIR] [LIMIT_PC]` → `top10_encounters.png` (all three categories).

`mc_top.py`, `mc_effects.py` and `plot_top.py` take a survey folder as their first argument;
`../encounters-300pc` uses them the same way.

## Top 10 future passes (Galactic potential, median [16–84%])

| # | star | dist now | closest approach | when |
|---|---|---|---|---|
| 1 | Gliese 710 (HD 168442) | 19.1 pc | 0.175 ly (0.054 pc, ~11,000 AU) | 1.280 Myr |
| 2 | LSPM J2146+3813 | 7.05 pc | 1.853 [1.849, 1.856] ly | 82 kyr |
| 3 | **Gaia DR4 3619192060701871872** | 49.2 pc | 2.33 [2.28, 2.38] ly | 1.443 Myr |
| 4 | UCAC4 464-006057 | 31.2 pc | 2.74 [2.72, 2.76] ly | 933 kyr |
| 5 | Ross 248 | 3.16 pc | 2.98 ly | 36 kyr |
| 6 | Proxima Centauri | 1.30 pc | 3.19 ly | 26 kyr |
| 7 | MCC 869 | 26.7 pc | 3.42 ly | 91 kyr |
| 8 | UCAC4 470-061234 | 77.3 pc | 3.74 [3.70, 3.78] ly (straight line: 4.35) | 2.00 Myr |
| 9 | Barnard's star | 1.83 pc | 3.77 ly | 10 kyr |
| 10 | Gaia DR4 4312544849139966464 | 52.4 pc | 3.86 [3.76, 3.96] ly | 548 kyr |

Validation: Gliese 710, Proxima, Ross 248 and Barnard's star land where published work
puts them (e.g. Gliese 710 at ~0.05 pc in ~1.3 Myr).

## Caveats

- **Only stars now within 100 pc with a DR4 RV.** A star farther than 100 pc can still pass
  within a few ly over the next ~15 Myr, and stars without an RV (most faint M dwarfs, all
  brown dwarfs) are missing. The future list is complete to only ~1–2 Myr even for bright stars.
- The RV cut is blunt. A real high-velocity faint star would be thrown out with the noise;
  `rejected_rv.ecsv` has them.
- Comparison with the published catalogs: see `catalog_check.md`. Gaia DR4 3619192060701871872
  is the only star in the top 10 that comes within 1 pc and isn't already listed; it had no DR3 RV.
- Unnamed stars may still have names under their DR3 ids where DR3 and DR4 ids differ
  (Barnard's star is one; it was named through `gaiadr4.dr3_neighbourhood`).
