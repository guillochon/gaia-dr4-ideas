# The 20 closest future and past passes: DR4 survey and literature-RV supplement together

These figures merge two lists of stars now within 300 pc:
- the **DR4 survey** ([`../encounters-300pc`](../encounters-300pc/README.md)), which uses DR4 astrometry and the DR4 radial velocity and keeps only clean solutions;
- the **literature-RV supplement** ([`../encounters-lit-rv`](../encounters-lit-rv/README.md)), which adds the stars the survey misses: no usable DR4 RV, or binary-like astrometry. Their RVs come from SIMBAD, and their astrometry from DR4 where it is significant, otherwise from an older catalog.

The merged list is ranked by the median closest approach in the "all known effects" model.

![future](top20_encounters.png)
![past](top20_past_encounters.png)

## Reading the figures

- **Filled markers:** the radial velocity is from Gaia (DR4, or DR2/DR3 as adopted by SIMBAD).
- **Open markers:** the radial velocity is from another source, named in the "radial velocity from" column. These are ground-based surveys such as LAMOST, SDSS DR17 and GALAH, or individual papers.
- **Italic astrometry:** the astrometry is not DR4 (Gaia EDR3, Gaia DR2 or Hipparcos). These solutions are treated without correlations and with older systematics. For DR4 astrometry the RUWE is given in parentheses, and values above 1.4 suggest a binary.
- **Gray bar under the all-effects bar, and the RUWE in bold:** the star is a likely binary (DR4 RUWE > 1.4), and its range widens noticeably (by > 25% and > 0.05 ly) when its astrometric errors are multiplied by the RUWE. This is a rough upper scale for how much a binary's quoted errors understate its uncertainty, because orbital motion leaks into the proper motion. Parallax draws below a fifth of the nominal value are redrawn. The largest effects are:
  - UCAC4 574-064555 (RUWE 19): 0.59 ± 0.16 ly becomes 3.9 ± 4.9 ly, i.e. its close pass is not established;
  - Scholz's Star (RUWE 35): ± 0.03 becomes ± 1.1 ly;
  - 3600… (RUWE 7.5): ± 0.13 becomes ± 0.45 ly.
- **Rank numbers** on the right-hand panel match the numbers on the left.

## Pipeline

1. `../encounters-100pc/mc_top.py ../encounters-300pc --top 30 [--past]`, then `../encounters-100pc/mc_effects.py ../encounters-300pc --top 30 [--past]`. These run the 30 closest DR4-survey stars by nominal Galactic-potential pass, enough to fill a merged top 20. They write `mc_top30.*` / `mc_past30.*` and skip the error budget.
2. `../encounters-lit-rv/lit_mc.py` writes `mc_top_all.*` / `mc_past_all.*`. It covers every supplement candidate with a nominal pass < 1.5 pc.
3. `plot_combined.py [--past]` (options `--survey`, `--lit`, `--out`, `--limit` point it at another survey, e.g. [`../encounters-600pc`](../encounters-600pc/README.md)) merges the two lists, ranks them, and writes `top20_encounters.png` / `top20_past_encounters.png`, plus the matching `.json` with the numbers.

Of the 20 closest future passes, 7 come from the supplement. Of the 20 closest past passes, 6 do, including Scholz's Star (#3) and HD 7977 (#7).
