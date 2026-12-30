# TIC 247007341, an eclipsing binary candidate with a 7.787710-day period

A search for planetary transits in TESS data revealed a shallow dip in the light curve of TIC 247007337. Although the dip was much deeper in sector 71 than in sector 70, the difference images pointed to the same neighboring star in both sectors and in three earlier ones. That star, **TIC 247007341**, lies about 51 arcseconds from the original target.

Centering the aperture on TIC 247007341 reveals a deeper eclipse every 7.787710 days, followed about 71.3 hours later by a shallower one. ZTF resolves the two stars and recorded TIC 247007341 below its usual brightness at the predicted eclipse times on six separate dates.

[Kostov et al. (2025)](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/ApJS/279/50&TIC=247007341) list TIC 247007341 among the unvetted candidates in Table 2, which gives neither a period nor a confirmed classification for the star. The eclipse times reported here come from an independent analysis of the TESS pixels. This exploratory work has not been peer reviewed and makes no claim of discovery priority.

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

The two ephemerides describe the same 13 primary minima in different reference frames and time scales. TESS observed these eclipses in 2019, 2021 and 2023, with 1,456 days between the first and last. In both equations, E counts whole cycles from the fitted midpoint of an eclipse in sector 43.

The equations retain extra digits so the fits can be reproduced. Resampling individual eclipses gives a period uncertainty of about 0.34 s, while dropping a whole observing season shifts the period by as much as 0.68 s.

## Locating the source

All five [TESS target pixel files](inputs/products.csv) carry the ID of TIC 247007337 because the images are centered on that star. Since light from both stars falls on some of the same pixels, the comparison uses a second aperture centered on the projected Gaia position of TIC 247007341. It includes every pixel whose center lies less than one pixel from that position.

Between sectors 70 and 71, the mean loss of light in the original SPOC aperture for TIC 247007337 rose from 1.95 to 10.30 electrons per second. Over the same interval, the loss in the aperture around TIC 247007341 fell from 22.0 to 18.6 electrons per second.

In [all 13 primary eclipses](results/pixel-events.csv), the pixel that lost the most light was closer to TIC 247007341, both before and after correcting for spacecraft pointing. Averaging the difference images within each sector placed the [centroid of the light loss](results/pixel-localization.csv) 0.4 to 4.7 arcsec from TIC 247007341 and 43.7 to 47.7 arcsec from TIC 247007337. Because these positions come from signed first moments near the peak, they are sensitive to the mask size and the pixel response.

![Sector 42 images, ZTF photometry and centroid offsets in five TESS sectors](figures/TIC247007341-source.png)

Of the 1,485 unflagged [ZTF PSF measurements](results/ztf-primary.csv) of TIC 247007341, eight fell within 51 minutes of a predicted primary minimum between 2018 and 2024. All eight were fainter than their respective baselines, with a median flux loss of 9.51%. For each ZTF object ID, the baseline is the median magnitude measured more than two hours from both predicted eclipses.

Blended light dilutes the TESS eclipses by different amounts in each aperture, so the depths are hard to compare directly with ZTF. Most of the evidence for the shallow secondary comes from TESS.

## Testing the period

If the period were half as long (3.893855 d), the two dips would repeat at phases 0.500 and 0.882. The table compares all four phases using [102-minute windows](results/alias-events.csv) with enough measurements in the center and on both sides. For each window, the depth is the mean flux loss in the aperture on TIC 247007341 relative to a local linear baseline.

| Phase | Windows | Median flux loss |
|---|---:|---:|
| 0.000 (primary) | 13 | 5.813% |
| 0.382 (secondary) | 14 | 0.686% |
| 0.500 (half a cycle after primary) | 13 | 0.036% |
| 0.882 (half a cycle after secondary) | 13 | 0.002% |

Neither control phase shows a comparable dip. Doubling the period to 15.575420 d would put two deep and two shallow dips in each orbit, since both features appear on even and odd cycles of 7.787710 d.

In the [four sectors that sampled both odd and even primary eclipses](results/parity.csv), the odd ones were 0.021 to 0.436 percentage points shallower. The observations favor a period of 7.787710 d, though with only two or three primary eclipses per sector, alternating depths are hard to rule out.

For each of the five sectors, the [secondary eclipse test](results/eclipse-secondary.csv) used the phase measured in the other four to predict when the shallower dip would occur. The primary ephemeris stayed fixed throughout the test, using the fit to all five sectors.

A dip appeared in all 14 predicted windows. Within each sector, the same pixel lost the most light on average during both eclipses, which supports the eclipsing binary interpretation. An unresolved blend remains possible, and the stellar masses have not been measured.

## Eclipse timing

![Observed minus calculated TESS eclipse times, quadratic fit and comparisons at four phases](figures/timing.png)

The [observed minus calculated eclipse times](results/oc.csv) scatter by 1.17 min RMS around the linear fit in BJD (TDB). Adding a [quadratic term](results/clock.json) reduces the scatter to 1.11 min, but the coefficient changes sign when sector 18 is left out.

With all five sectors included, the quadratic coefficient is −6.68 × 10⁻⁸ d per cycle², with a formal 95% interval from −2.01 × 10⁻⁷ to +6.77 × 10⁻⁸. The interval includes zero, and the quadratic model has a slightly higher BIC (ΔBIC = +1.06). These three seasons show no convincing evidence of a period change and cannot establish or rule out a third body.

The [HJD fit and bootstrap](results/period.json) give all 13 minima equal weight and keep their cycle numbers fixed. The two resampling intervals below run from the 16th to the 84th percentile.

| Method | Result |
|---|---|
| Least squares | Standard error of 0.30 s |
| 50,000 bootstrap samples of individual eclipses | 7.78770591 to 7.78771384 d, half-width 0.34 s |
| 3,060 ordered resamples of whole sectors spanning multiple seasons | 7.78770473 to 7.78771392 d |
| [One season omitted at a time](results/period-seasons.csv) | Largest shift of 0.68 s |

The spread in these estimates reflects the choice of observations. Predictions outside the TESS interval also depend on the assumed eclipse shape, any correlated timing errors and the accuracy of the cycle count.

## Ground observations back to 2006

Of the [474 Catalina and 3,352 ASAS-SN measurements](external/archival/) that passed the quality cuts, 31 fell within 51 minutes of a predicted primary minimum. The star was fainter than its local baseline in 30 of those 31 exposures. Grouping observations from the same date gives a similar result, with a median brightness below baseline on 11 of 12 dates.

The visits span roughly 19 years, from August 29, 2006, to September 20, 2025. Each caught only part of an eclipse, so these data provide a long baseline for checking the TESS predictions without adding independent midpoints to the timing fit. Light from nearby stars may also have diluted the measured depths.

![Catalina and ASAS-SN measurements around the predicted primary eclipse](external/archival/archival.png)

## Other catalog checks

Neither [Gaia DR3 nor DR4](external/gaia/) lists TIC 247007341 in `vari_eclipsing_binary`. DR4 classifies the star as `SOLARLIKE` and reports a rotation period of 7.23858068 d based on one valid segment. Whether that signal is related to the eclipse period remains unclear. Of the 68 Gaia G observations, even the closest fell 6.41 hours from a predicted primary minimum.

None of the 62 [Pan-STARRS1 DR2 detections](external/ps1/) from 2010 to 2014 fell within two hours of either predicted minimum. Two additional images taken near a predicted secondary eclipse had no valid pixels at the star's position.

The [ATLAS DR1 variable star table](external/archival/) contains no match within 300 arcsec, and the analysis does not include ATLAS forced photometry.

A [VSX search through VizieR](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=B/vsx&-c=36.93532561%20%2B21.24824407&-c.rs=600&-out.add=_r&-sort=_r&-out=OID,Name,RAJ2000,DEJ2000) on December 30, 2026, returned two stars within 10 arcmin of the J2000 position. The closer one, [Gaia DR3 87716666842082560](https://vsx.aavso.org/index.php?view=detail.top&oid=2812506), lies 263.7 arcsec away, and [ZTF J022814.85+211707.2](https://vsx.aavso.org/index.php?view=detail.top&oid=2202393) lies 445.1 arcsec away. Neither coincides with TIC 247007341, though these catalog checks could still miss an earlier period measurement.

## Reproducing the analysis

### Starting period

The original search for transits in 508 cool dwarfs produced 55 predictions, none of which passed a check against separate TESS sectors. For TIC 247007337, the period estimated from sectors 70 and 71 (7.78840064 d) matched just one of the five expected dips in sectors 42 and 43.

Refitting all four sectors gave a period of 7.78778832 d, which placed all three dips in sector 18 inside the predicted windows. The sector 18 observations were already available at the time, so this was an exploratory check. The code in this repository starts with the four-sector estimate and reproduces the follow-up of this signal only.

### From pixels to eclipse times

1. [Locate the dips](src/locate247.py) in the two-minute TESS images, starting from BTJD 2856.600585 and a period of 7.78778832 d. Fit a box and a linear background to each pixel with and without pointing corrections, then place the two apertures using Gaia positions corrected for proper motion.
2. Use the data 1.9 to 5 h on either side of each predicted minimum to estimate a linear baseline before [fitting a symmetric trapezoid to each primary eclipse](src/eclipse247.py). Search for the secondary with a two-hour box at the period fitted to the primary minima, then [repeat the search](src/secondary247.py) with each sector omitted in turn.
3. [Correct the timestamps](src/ephemeris.py) for the direction of TIC 247007341 and fit the [primary minima](results/period-events.csv). The [timing and alias checks](src/timing.py) use TESS alone, while the [ZTF comparison](src/plots.py) and other ground observations use the resulting ephemeris rounded to HJD (UTC) 2459482.7906 + 7.787710 × E.

### Running the code

Run these commands from the repository root to set up a virtual environment and check the published results. The analysis was tested with Python 3.10, and the last command runs offline once the dependencies are installed.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python src/verify.py
```

To repeat just the timing fit and bootstrap from [the 13 measured minima](results/eclipse-timings.csv), run `python src/ephemeris.py`.

The full analysis rebuilds the main tables and figures from the TESS and ZTF observations, then runs the same consistency checks.

```bash
python src/reproduce.py --fetch
```

On the first run, the script downloads about 223 MB to `.cache/` and checks each file against the [manifest](inputs/products.csv), stopping if the size or SHA-256 digest differs. Once the files are cached, run `python src/reproduce.py` to reuse them.

The ZTF query specifies DR24. IRSA serves a limited number of releases, and the response format may change. Separate download instructions accompany the [Gaia](external/gaia/), [Pan-STARRS1](external/ps1/) and [Catalina, ASAS-SN and ATLAS](external/archival/) checks.

## Data and references

- The [TESS mission](https://doi.org/10.1117/1.JATIS.1.1.014003) is funded by the NASA Science Mission Directorate. The SPOC target pixel files are distributed through [MAST at STScI](https://registry.opendata.aws/mast-tess/).
- [Zwicky Transient Facility](https://www.ztf.caltech.edu/page/acknowledgments) observations from Palomar Observatory were processed at IPAC and accessed via the [NASA/IPAC Infrared Science Archive](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html). See [Masci et al. (2019)](https://doi.org/10.1088/1538-3873/aae8ac).
- [Kostov et al. (2025), The TESS Ten Thousand Catalog](https://arxiv.org/abs/2506.05631). The [VizieR queries](inputs/catalogue.csv) found this TIC in Table 2 and no matching TIC in the 10,001 entries in Tables 3 and 4. Survey-specific credits and methods accompany each external comparison above.
