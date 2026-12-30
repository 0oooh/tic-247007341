# TIC 247007341 · tracing a 7.787710-day eclipse signal

A shallow dip in the TESS light curve of **TIC 247007337** led to a much deeper signal at the position of **TIC 247007341**. Two observations point to the same source. In five TESS sectors the flux deficit is displaced towards 341, and ground-based ZTF photometry resolves a dip on 341 at the predicted times.

This repository documents a **candidate eclipsing binary** and an independent measurement of its eclipse times. [Kostov et al. (2025), Table 2](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/279/50&TIC=247007341) already lists this star among the targets flagged for eclipse-like features without a validated classification or period in that table. This exploratory analysis has not been peer reviewed and makes no claim of discovery priority.

| Quantity | Estimate |
|---|---|
| Source | TIC 247007341 · Gaia DR3/DR4 87721378421788288 · 2MASS J02274447+2114537 |
| J2000 position | 02 27 44.478, +21 14 53.68 |
| Primary ephemeris, barycentric | BJD (TDB) = 2459482.791386 + 7.787709735 × E |
| Primary ephemeris, heliocentric | HJD (UTC) = 2459482.790601 + 7.787710045 × E |
| Period sensitivity | About 0.34 s from resampling 13 primary events. Up to 0.68 s when dropping a season |
| Primary duration | 3.06 h median |
| Secondary | Phase ≈ 0.382, about 71.3 hours after primary |
| ZTF g magnitude | 15.07 outside eclipse, about 15.18 at minimum based on two points |

E is an integer cycle count. The two expressions use different reference frames and time scales for the same events. The digits support numerical reproduction. Use the uncertainty estimates when predicting minima. Only **TESS observations from 2019, 2021 and 2023** enter the fit. The TESS primary timing baseline is 1,456 days.

![Phase-folded ZTF and TESS data with enlarged primary and secondary minima](figures/TIC247007341-phase.png)

## Where the light disappeared

The archive product is a postage stamp centred on TIC 247007337. The public [input manifest](inputs/products.csv) therefore contains **337** in all five TESS filenames. The aperture extracted here for **341** uses pixels with centres less than one pixel from its projected Gaia position. Both stars contribute light to nearby pixels.

In [13 events](results/pixel-events.csv) the largest pixel deficit was closer to 341 than to 337, with and without pointing terms. Sector-averaged [difference centroids](results/pixel-localization.csv) were 0.4–4.7 arcsec from 341 and 43.7–47.7 arcsec from 337. These are descriptive signed moments near the peak. A finite mask and the pixel response can bias them.

In sectors 70 and 71 the mean deficit around 341 changed from 22.0 to 18.6 electrons per second, while the deficit inside the SPOC aperture of 337 changed from 1.95 to 10.30. This aperture dependence explains the changing depth in the original target.

![Sector 42, ZTF multiband measurements and offsets in five TESS sectors](figures/TIC247007341-source.png)

The independent [ZTF comparison](results/ztf-primary.csv) uses 1,485 unflagged PSF measurements at 341, subtracting each object's median measured more than two hours from both eclipses. All eight measurements within 51 minutes of primary minimum were fainter, on six dates from 2018 to 2024. Their median flux loss was 9.51%. Relative TESS losses are diluted and depend on aperture. The shallow secondary is supported primarily by TESS.

## Could a different period explain the dips?

The [window measurements](results/alias-events.csv) compare the median loss of light across events. Each event depth is the mean over a 102-minute window in the TESS aperture on 341, relative to a local linear baseline. Only windows with enough data in the centre and on both sides are counted.

| Phase | Sampled windows | Median flux loss |
|---|---:|---:|
| 0.000 · primary | 13 | 5.813% |
| 0.382 · secondary | 14 | 0.686% |
| 0.500 · half-cycle control | 13 | 0.036% |
| 0.882 · half-cycle control | 13 | 0.002% |

A **3.893855 d** period predicts a repeat at each control phase. Neither control shows comparable dimming. With **15.575420 d**, the deep and shallow dips would each repeat twice per orbit. Both appear on even and odd cycles of the shorter clock. In the [four sectors with both primary parities](results/parity.csv), odd primaries are 0.021–0.436 percentage points shallower. Each sector has only two or three primaries. The data favour **7.787710 d** as the repeating pattern, with limited power to rule out alternating depths.

For the [secondary check](results/eclipse-secondary.csv), the phase was estimated from four sectors and applied to the omitted sector, cycling through all five. The primary ephemeris was fixed using the full dataset. All 14 sampled windows showed a deficit. Within each sector, the largest mean deficit was on the same pixel for both eclipses. This supports an eclipsing binary interpretation. Unresolved blending remains possible, and the masses have not been measured.

## Does the period change?

![Observed minus calculated TESS midpoints, quadratic fit, control phases and cycle parity](figures/timing.png)

The [observed minus calculated times](results/oc.csv) scatter by **1.17 min RMS** about a straight line in BJD (TDB). Adding a quadratic term reduces this to 1.11 min. The [quadratic fit](results/clock.json) gives −6.68 × 10⁻⁸ d per cycle² with a formal 95% interval of [−2.01 × 10⁻⁷, +6.77 × 10⁻⁸]. Its sign changes when sector 18 is omitted. The quadratic model has a slightly higher BIC (ΔBIC = +1.06). Three observing seasons give no convincing evidence of a period change and cannot settle whether there is a third body.

### How precise is the period?

The [HJD fit and resampling results](results/period.json) use the 13 primary timings with equal weights and fixed cycle assignments.

| Check | Result |
|---|---|
| Least-squares standard error | 0.30 s |
| 50,000 event bootstrap draws, 16th–84th percentiles | 7.78770591–7.78771384 d, half-width 0.34 s |
| 3,060 ordered sector resamples spanning multiple seasons, same percentiles | 7.78770473–7.78771392 d |
| [Drop one season at a time](results/period-seasons.csv) | Largest shift 0.68 s |

These estimates describe sensitivity to sampling. Correlated errors, eclipse shape and cycle-count ambiguity can affect predictions beyond the TESS baseline.

## How far back can we check the predictions?

The predicted primary window extends 51 minutes to either side of minimum. In the Catalina and ASAS-SN archives, **30 of 31 exposures** in that window were fainter than their local baseline. Grouping exposures by date gives **11 of 12** fainter medians. The earliest and latest core visits are **2006 August 29 and 2025 September 20**. That gives about 19 years of checks, with no additional mid-eclipse times used in the fit.

![Catalina and ASAS-SN measurements around the predicted primary](external/archival/archival.png)

| Archive | What the data show |
|---|---|
| [Catalina and ASAS-SN](external/archival/) | 474 and 3,352 measurements retained respectively. Partial coverage and possible blends limit timing and depth estimates. |
| [Gaia DR3 and DR4](external/gaia/) | Neither release has a row for this source in `vari_eclipsing_binary`. DR4 reports SOLARLIKE and 7.23858068 d in the rotation table, based on one valid segment. The closest of 68 G observations was 6.41 h from primary centre. The physical relation between the two periods is unknown. |
| [Pan-STARRS1 DR2](external/ps1/) | 62 detections in 2010–2014. None within two hours of either predicted minimum. Two further images near secondary had no valid pixels at the source. |
| [ATLAS](external/archival/) | No match in the DR1 variable-star table within 300 arcsec. No forced photometry was used. |

A [VSX cone search via VizieR](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/vsx&-c=36.93532561%20%2B21.24824407&-c.rs=600&-out.add=_r&-sort=_r&-out=OID,Name,RAJ2000,DEJ2000) on 2026 December 30 within 10 arcmin of the J2000 position returned two other objects, [Gaia DR3 87716666842082560](https://vsx.aavso.org/index.php?view=detail.top&oid=2812506) at 263.7 arcsec and [ZTF J022814.85+211707.2](https://vsx.aavso.org/index.php?view=detail.top&oid=2202393) at 445.1 arcsec. This and the Gaia queries are limited catalogue checks. An earlier period measurement may still exist.

## How to reproduce the measurements

This repository starts at the **follow-up** of one signal. In an earlier search of 508 cool dwarfs, none of 55 predictions passed a check using separate sectors. The initial 7.78840064 d estimate for TIC 247007337 from sectors 70 and 71 caught only one of five expected dips in sectors 42 and 43. A post hoc fit to all four sectors gave 7.78778832 d. This placed all three dips in sector 18 within the expected windows. Sector 18 was already available. These selection steps are exploratory and the original survey is outside the scope of this repository.

1. [Localize](src/locate247.py) each deficit on the two-minute pixel stamps, starting at BTJD 2856.600585 with period 7.78778832 d. Fit a box and a linear background to each pixel with and without pointing terms. Use the proper-motion-corrected Gaia positions for the two apertures.
2. [Fit the events](src/eclipse247.py) using linear baselines 1.9–5 h either side of each predicted minimum. Fit a symmetric trapezoid to each primary and search for the secondary with a two-hour box at fixed period. [Repeat the secondary search](src/secondary247.py) with each sector omitted.
3. [Correct the timestamps](src/ephemeris.py) for the source direction and fit the [primary times](results/period-events.csv). The zero of E is the fitted midpoint of a sector 43 eclipse. The [ZTF comparison](src/plots.py) and other ground-based checks use HJD (UTC) 2459482.7906 + 7.787710 × E. The [timing and alias checks](src/timing.py) use TESS alone.

Tested with Python 3.10. Run from the repository root in a clean environment.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python src/verify.py
```

The last command checks the published results offline. Run `python src/ephemeris.py` to rerun the timing fit and bootstrap directly from [the 13 measured minima](results/eclipse-timings.csv).

For the full TESS and ZTF analysis, run the following command. It downloads about 223 MB into `.cache/`, checks the file sizes and SHA-256 digests, rebuilds the main tables and figures, then runs the consistency checks.

```bash
python src/reproduce.py --fetch
```

Omit `--fetch` for a cached run. The ZTF query specifies DR24. IRSA serves a limited number of releases and the response format may change. The script stops if a file differs from the [manifest](inputs/products.csv). The [Gaia](external/gaia/), [Pan-STARRS1](external/ps1/) and [Catalina, ASAS-SN and ATLAS](external/archival/) checks have separate download instructions.

## Data and references

- The [TESS mission](https://doi.org/10.1117/1.JATIS.1.1.014003) is funded by the NASA Science Mission Directorate. The SPOC target pixel files are distributed through [MAST at STScI](https://registry.opendata.aws/mast-tess/).
- [Zwicky Transient Facility](https://www.ztf.caltech.edu/page/acknowledgments) observations from Palomar Observatory were processed at IPAC and accessed via the [NASA/IPAC Infrared Science Archive](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html). See [Masci et al. (2019)](https://doi.org/10.1088/1538-3873/aae8ac).
- [Kostov et al. (2025), The TESS Ten Thousand Catalog](https://arxiv.org/abs/2506.05631). The [VizieR queries](inputs/catalogue.csv) found this TIC in Table 2 and no matching TIC in the 10,001 entries in Tables 3 and 4. Survey-specific credits and methods accompany each external comparison above.
