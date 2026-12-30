# Gaia cross-check for TIC 247007341

Queried the [ESA Gaia Archive](https://gea.esac.esa.int/archive/) on 2026-12-30. Each release returned exactly one source within 5.04 arcsec of the J2000 position (36.93532561°, +21.24824407°). Both matches have source ID **87721378421788288**, within 0.14 arcsec of the query centre. The Gaia source is the likely source of the eclipses in the TIC 247007337 TESS pixel stamp.

| Quantity | Gaia DR3 | Gaia DR4 |
|---|---|---|
| Photometric variability flag | NOT_AVAILABLE | VARIABLE |
| Automated classification | No row | SOLARLIKE |
| Eclipsing-binary solution | No row | No row |
| Rotational modulation | No row | 7.23858068 d, one valid segment |
| Epoch photometry available | No | Yes |

Both [DR3](https://gaia.aip.de/metadata/gaiadr3/vari_eclipsing_binary/) and [DR4](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_variability/ssec_dm_vari_eclipsing_binary.html) queries included the geometric model frequency and its uncertainty. Both returned headers with zero data rows, so Gaia provides no eclipse frequency for this source in those tables. The 7.23858 d period comes from [rotational modulation](https://doi.org/10.17876/gaia/dr.4/96). It could describe a different phenomenon. These checks do not establish a classification error or discovery priority.

## What Gaia observed

![Gaia DR4 G band at the TESS period](gaia-g-phase.png)

The Gaia DR4 data span 2014-09-01 to 2020-01-12. The nearest G observation was **6.41 hours** from predicted primary mid-eclipse. The median TESS primary lasts 3.06 hours in total. No Gaia point covers that interval. The closest G point to the secondary was 0.95 hours after the predicted centre, just outside the ±0.85 h core used in the TESS and ZTF comparison. This one observation cannot establish a shallow secondary eclipse. The earlier dates therefore add no primary eclipse timings to the period fit.

| Band | Finite measurements | Closest primary offset (h) | Closest secondary offset (h) |
|---|---:|---:|---:|
| G | 68 | 6.41 | 0.95 |
| BP | 53 | 10.20 | 0.96 |
| RP | 55 | 10.20 | 0.96 |

The counts cover 68 spacecraft field transits, with up to three bands per visit. The sampling check includes every finite time and magnitude with a finite, positive flux-to-error ratio. This deliberately broad selection gives an upper bound on coverage. No clipping by brightness was applied. The plot shows each G measurement relative to its median. Approximate error bars use 2500 / (ln(10) × flux-to-error ratio) in millimagnitudes and omit systematic effects.

We converted each band's [Gaia epoch time](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html) from BJD(TCB) − 2455197.5 to BJD(TDB). We used the TESS-only primary ephemeris BJD(TDB) 2459482.791385542 + 7.78770973536377 × cycle and secondary phase 0.38163174. The extra digits reproduce the calculation. No Gaia measurement enters this fit.

## Reproduce

Run from this directory with NumPy, pandas, Astropy, requests and Matplotlib installed. The first command downloads small public CSV responses. The second reuses them offline. Use a fresh cache path to repeat the archive requests.

```sh
python check_gaia.py --cache .cache --download
python check_gaia.py --cache .cache
```

[Request parameters, ADQL and SHA-256 hashes](gaia-inputs.json) · [Results](gaia-check.json) · [Derived G measurements](gaia-g-phase.csv). The CSV phase column is in [0, 1). The plot wraps these phases to [−0.25, 0.75). The script rejects ambiguous matches and non-CSV error pages. The archive may return HTTP 503 when busy. In that case it waits between attempts.

## Data credit

Gaia measurements and catalog information are from the European Space Agency's [Gaia mission](https://www.cosmos.esa.int/gaia), processed by the [Gaia Data Processing and Analysis Consortium](https://www.cosmos.esa.int/web/gaia/dpac/consortium). National institutions, particularly participants in the Gaia Multilateral Agreement, fund DPAC. The [Gaia DR4 table credit and license information](https://gaia.aip.de/metadata/gaiadr4/vari_rotation_modulation/) applies to the original data. Times, phases, and relative magnitudes were transformed here.
