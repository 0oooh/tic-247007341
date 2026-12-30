# TIC 247007341, an eclipsing binary candidate with a 7.787710-day period

A search for planetary transits turned up a shallow dip in the TESS light curve of TIC 247007337. The dip was much deeper in sector 71 than in sector 70. In both sectors, and in three earlier ones, the largest drop in light came from the direction of **TIC 247007341**, a star about 51 arcseconds away.

In an aperture centered on TIC 247007341, the dip is much deeper and repeats every 7.787710 days. A shallower dip follows about 71.3 hours later. ZTF resolves the two stars and recorded TIC 247007341 below its usual brightness on six dates at the predicted eclipse times.

[Kostov et al. (2025)](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/279/50&TIC=247007341) listed this star in Table 2 among their unvetted candidates, without a period or confirmed classification. The timing measurements here come from an independent analysis of the TESS pixels. This exploratory analysis has not been peer reviewed and makes no claim of discovery priority.

![Folded ZTF and TESS light curves with close-ups of the primary and secondary eclipses](figures/TIC247007341-phase.png)

| TIC 247007341 | Observed and fitted values |
|---|---|
| Gaia DR3 and DR4 | 87721378421788288 |
| 2MASS | J02274447+2114537 |
| J2000 position | 02 27 44.478, +21 14 53.68 |
| Primary minimum, barycentric | BJD (TDB) = 2459482.791386 + 7.787709735 × E |
| Primary minimum, heliocentric | HJD (UTC) = 2459482.790601 + 7.787710045 × E |
| Median primary duration | 3.06 h |
| Secondary eclipse | Phase ≈ 0.382 |
| ZTF g magnitude | 15.07 outside eclipse, about 15.18 at minimum based on two measurements |

Both ephemerides use the same 13 primary minima observed by TESS in 2019, 2021 and 2023. The first and last were 1,456 days apart. The two fits express the times in different reference frames and time scales. E counts whole cycles from the fitted midpoint of an eclipse in sector 43.

The extra digits are included for reproducibility. Resampling individual eclipses gives a period uncertainty of about 0.34 s. Omitting a whole observing season shifts the period by up to 0.68 s.

## Locating the source

All five [TESS target pixel files](inputs/products.csv) carry the ID of TIC 247007337, the star at the center of the field. The two stars contribute light to some of the same pixels. A separate aperture for TIC 247007341 includes pixels whose centers lie less than one pixel from its projected Gaia position.

The change in depth depends on the aperture. Between sectors 70 and 71, the mean light loss in the original SPOC aperture for TIC 247007337 rose from 1.95 to 10.30 electrons per second. Over the same interval, the loss around TIC 247007341 fell slightly, from 22.0 to 18.6 electrons per second.

In [all 13 primary eclipses](results/pixel-events.csv), the pixel that lost the most light was closer to TIC 247007341. Correcting for spacecraft pointing made no difference to that result. The [centroids of the sector-averaged difference images](results/pixel-localization.csv) fell 0.4 to 4.7 arcsec from TIC 247007341 and 43.7 to 47.7 arcsec from TIC 247007337. These estimates use signed first moments near the peak of each difference image. The mask size and pixel response can bias the positions.

![Sector 42 images, ZTF photometry and centroid offsets in five TESS sectors](figures/TIC247007341-source.png)

The [ZTF comparison](results/ztf-primary.csv) uses 1,485 unflagged PSF measurements of TIC 247007341. Each ZTF object ID has its own baseline, the median magnitude measured more than two hours from both predicted eclipses.

Between 2018 and 2024, eight measurements fell within 51 minutes of a predicted primary minimum. All eight were fainter than baseline, with a median flux loss of 9.51%. Blended light dilutes the TESS depths by different amounts in each aperture. Most of the evidence for the secondary eclipse comes from TESS.

## Testing the period

A period of 3.893855 d would place a second pair of dips at phases 0.500 and 0.882. The table compares [102-minute windows](results/alias-events.csv) at all four phases. Each depth is the mean flux loss in the aperture on TIC 247007341 relative to a local linear baseline. The calculation requires enough measurements in the center and on both sides of each window.

| Phase | Windows | Median flux loss |
|---|---:|---:|
| 0.000 (primary) | 13 | 5.813% |
| 0.382 (secondary) | 14 | 0.686% |
| 0.500 (half a cycle after primary) | 13 | 0.036% |
| 0.882 (half a cycle after secondary) | 13 | 0.002% |

Neither control phase shows a comparable dip. A period of 15.575420 d would require two deep and two shallow dips per orbit. Both dips appear on even and odd cycles of 7.787710 d.

In the [four sectors with both odd and even primary eclipses](results/parity.csv), odd primaries were 0.021 to 0.436 percentage points shallower. The data favor a period of 7.787710 d, although two or three primary eclipses per sector are too few to rule out alternating depths.

For each sector, the [secondary eclipse check](results/eclipse-secondary.csv) used the other four sectors to predict when the shallower dip should occur. All five tests used the same primary ephemeris fitted to the full TESS sample. All 14 windows showed a dip. In each sector, the same pixel lost the most light on average during both eclipses. This supports the eclipsing binary interpretation. An unresolved blend remains possible, and the stellar masses have not been measured.

## Eclipse timing

![Observed minus calculated TESS eclipse times, quadratic fit and comparisons at four phases](figures/timing.png)

The [observed minus calculated times](results/oc.csv) scatter by 1.17 min RMS around the linear fit in BJD (TDB). A [quadratic fit](results/clock.json) reduces the scatter to 1.11 min, but the quadratic coefficient changes sign when sector 18 is omitted.

With all five sectors, the coefficient is −6.68 × 10⁻⁸ d per cycle². Its formal 95% interval runs from −2.01 × 10⁻⁷ to +6.77 × 10⁻⁸. The quadratic model has a slightly higher BIC (ΔBIC = +1.06). These three seasons show no convincing evidence of a period change. The timings alone cannot establish or rule out a third body.

The [HJD fit and bootstrap](results/period.json) give all 13 minima equal weight and keep their cycle numbers fixed. The ranges below cover the 16th to 84th percentiles of the resampled periods.

| Method | Result |
|---|---|
| Least squares | Standard error of 0.30 s |
| 50,000 bootstrap samples of individual eclipses | 7.78770591 to 7.78771384 d, half-width 0.34 s |
| 3,060 ordered resamples of whole sectors spanning multiple seasons | 7.78770473 to 7.78771392 d |
| [One season omitted at a time](results/period-seasons.csv) | Largest shift of 0.68 s |

These checks measure sensitivity to sampling. Correlated errors, eclipse shape and uncertainty in the cycle count can also affect predictions outside the TESS interval.

## Ground observations back to 2006

Of the [474 Catalina and 3,352 ASAS-SN measurements](external/archival/) that passed the quality cuts, 31 fell within 51 minutes of a predicted primary minimum. The earliest was on August 29, 2006, and the latest on September 20, 2025.

The star was fainter than its local baseline in 30 of those 31 exposures. The median brightness was also below baseline on 11 of the 12 dates. These visits check the TESS predictions over roughly 19 years. They cover only parts of the eclipses, so none supplied an additional midpoint for the period fit. Light from nearby stars can also affect the measured depths.

![Catalina and ASAS-SN measurements around the predicted primary eclipse](external/archival/archival.png)

## Other catalog checks

Neither [Gaia DR3 nor DR4](external/gaia/) lists this star in `vari_eclipsing_binary`. DR4 classifies it as `SOLARLIKE` and reports a rotation period of 7.23858068 d from one valid segment. Its relation to the eclipse period is unclear. Even the closest of 68 Gaia G observations was 6.41 hours from a predicted primary minimum.

None of the 62 [Pan-STARRS1 DR2 detections](external/ps1/) from 2010 to 2014 fell within two hours of either predicted minimum. Two other images near secondary eclipse had no valid pixels at the source.

The [ATLAS DR1 variable star table](external/archival/) has no match within 300 arcsec. The analysis does not include ATLAS forced photometry.

A [VSX search through VizieR](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/vsx&-c=36.93532561%20%2B21.24824407&-c.rs=600&-out.add=_r&-sort=_r&-out=OID,Name,RAJ2000,DEJ2000) on December 30, 2026, returned two other stars within 10 arcmin of the J2000 position, [Gaia DR3 87716666842082560](https://vsx.aavso.org/index.php?view=detail.top&oid=2812506) at 263.7 arcsec and [ZTF J022814.85+211707.2](https://vsx.aavso.org/index.php?view=detail.top&oid=2202393) at 445.1 arcsec. These catalog checks could still miss an earlier period measurement.

## Reproducing the analysis

### Starting period

The original transit search covered 508 cool dwarfs. None of 55 predictions passed a check against separate TESS sectors. For TIC 247007337, the period from sectors 70 and 71 (7.78840064 d) matched just one of five expected dips in sectors 42 and 43.

Refitting all four sectors after that check gave 7.78778832 d. All three dips in sector 18 then fell inside the predicted windows. Sector 18 was already available, so this was an exploratory check. The code here starts with the four-sector estimate and covers the follow-up of this signal. It does not repeat the original survey.

### From pixels to eclipse times

1. [Locate the dips](src/locate247.py) in the two-minute TESS images using BTJD 2856.600585 and a period of 7.78778832 d. Fit a box and a linear background to each pixel with and without pointing corrections. Correct the Gaia positions for proper motion to place the two apertures.
2. [Fit each primary eclipse](src/eclipse247.py) with a symmetric trapezoid. Use the data 1.9 to 5 h on either side of each predicted minimum to fit a linear baseline. Search for the secondary with a two-hour box at the period fitted to the primary minima, then [repeat the search](src/secondary247.py) with each sector omitted in turn.
3. [Correct the timestamps](src/ephemeris.py) for the direction of TIC 247007341 and fit the [primary minima](results/period-events.csv). The [ZTF comparison](src/plots.py) and the other ground observations use HJD (UTC) 2459482.7906 + 7.787710 × E. Only TESS data enter the [timing and alias checks](src/timing.py).

### Running the code

The analysis was tested with Python 3.10. Run these commands from the repository root. The last command checks the published results offline.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python src/verify.py
```

To rerun just the timing fit and bootstrap, use `python src/ephemeris.py`. It reads [the 13 measured minima](results/eclipse-timings.csv).

This command rebuilds the main tables and figures from TESS and ZTF observations.

```bash
python src/reproduce.py --fetch
```

The first run downloads about 223 MB to `.cache/`. The script stops if any file's size or SHA-256 digest differs from the [manifest](inputs/products.csv). After rebuilding the tables and figures, it runs the same consistency checks. For later runs with cached files, use `python src/reproduce.py`.

The ZTF query requests DR24. IRSA keeps a limited number of releases available, and the response format can change. Each of the other checks has its own download instructions in [Gaia](external/gaia/), [Pan-STARRS1](external/ps1/) and [Catalina, ASAS-SN and ATLAS](external/archival/).

## Data and references

- The [TESS mission](https://doi.org/10.1117/1.JATIS.1.1.014003) is funded by the NASA Science Mission Directorate. The SPOC target pixel files are distributed through [MAST at STScI](https://registry.opendata.aws/mast-tess/).
- [Zwicky Transient Facility](https://www.ztf.caltech.edu/page/acknowledgments) observations from Palomar Observatory were processed at IPAC and accessed via the [NASA/IPAC Infrared Science Archive](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html). See [Masci et al. (2019)](https://doi.org/10.1088/1538-3873/aae8ac).
- [Kostov et al. (2025), The TESS Ten Thousand Catalog](https://arxiv.org/abs/2506.05631). The [VizieR queries](inputs/catalogue.csv) found this TIC in Table 2 and no matching TIC in the 10,001 entries in Tables 3 and 4. Survey-specific credits and methods accompany each external comparison above.
