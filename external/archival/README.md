# Independent ground-based checks of TIC 247007341

The TESS-only prediction was held fixed at HJD (UTC) = 2459482.7906 + 7.787710 × E. Catalina and ASAS-SN together span 2005-09-24 to 2026-11-16, but the first and last measurements inside predicted primary cores are **2006-08-29 and 2025-09-20**. These partial visits test the clock over 19 years. They do not measure new eclipse centres or establish a period derivative.

![Photometry at predicted primary eclipses](archival.png)

| Survey | Measurements retained | Fainter in primary core | Dates with fainter median | Median Δmag in core |
|---|---:|---:|---:|---:|
| Catalina, unfiltered | 474 | 5/5 | 2/2 | 0.087 |
| ASAS-SN V | 748 | 3/3 | 1/1 | 0.116 |
| ASAS-SN g | 2,604 | 22/23 | 8/9 | 0.096 |

A core covers ±51 minutes. Outside both eclipses, defined here as more than two hours from each predicted centre, the median magnitude defines zero. The secondary phase was fixed at 0.381632. Positive Δmag means fainter. The table uses the median across exposures in the core. Visit counts group by HJD calendar date within each band. The figure uses all points within two hours and groups the ASAS-SN points by date and band. Successive exposures can share systematic errors.

In 2006, Catalina saw the source brighten from 0.107 to 0.079 mag below baseline between 20 and 43 min after predicted minimum. In 2014, it faded from 0.012 to 0.065 mag below baseline between 83 and 44 min before predicted minimum. The trends are consistent with opposite sides of an eclipse. Each sequence covers only one flank and its individual error bars are large. The secondary windows have sparse observations or high scatter. The evidence for a secondary still rests primarily on TESS.

[Full counts and noise estimates](summary.csv) · [Core dates](core-dates.csv) · [Visits within two hours](visits.csv)

## Reproduce

Run from this directory with Python 3.10, NumPy, pandas, Astropy, requests, and Matplotlib. Keep downloaded survey files outside the repository.

```bash
python check.py --cache "$HOME/.cache/tic247007341-archival" --fetch --plot
```

The first run retrieves three public files. Omit `--fetch` to repeat offline. [check.py](check.py) prints input hashes, including the timestamp-dependent VizieR header. The 2026-12-30 snapshots have these SHA-256 digests.

| File | SHA-256 |
|---|---|
| css-lightcurve.csv | 5bc28e64c78a26ea7d94ff0f81517ed912ebeb49bc3ca9f653c1430f3903b56d |
| v3pinned.csv | 3e3efb51fb335d537c1c5bae8bac13f659842a3ff401a50a0a1ac5ca13a98058 |
| atlasvars.tsv | 1c519e9ff5f5f9d24984bb8056886d3fd555fb0c3230678a864a8bc0b2b66a48 |

- [Catalina CSDR3 cone search](http://nunuku.caltech.edu/cgi-bin/getcssconedb_release_imgN.cgi) at 36.9353256 +21.2482441, radius 0.12 arcmin, Photcat, ASCII, long format. The legacy HTTP service sometimes returned incomplete pages on repeat queries. If needed, save its generated CSV in the cache as `css-lightcurve.csv`. All 474 rows match MasterID 1121013032081, lie within 2 arcsec and have Blend = 0 and Flags = 2. Retaining this common flag means deblending effects cannot be excluded. The timing conversion assumes UTC exposure start and uses the exposure midpoint and an approximate Catalina site. Shifting by half an exposure changes no primary-core memberships.
- [ASAS-SN Sky Patrol V3](https://asassn-v3.ifa.hawaii.edu/star/464865) returned a unique [Gaia DR3 crossmatch](https://asassn-v3.ifa.hawaii.edu/v3/stars/gaia/dr3/87721378421788288). The [pinned release](https://asassn-v3.ifa.hawaii.edu/v3/r/59a069d24cd114b7/stars/464865/lc?format=csv) provides 5,554 measurements in the default 1.5-pixel aperture. Require quality = 0, detected = 1 and 0 < mag_err ≤ 0.10 mag. Convert BJD (TDB) to HJD (UTC) with the projected solar barycentric position. Compute baselines separately by band, camera and field. Blending and detection selection may affect depths.
- No candidate returned within 300 arcsec in [ATLAS DR1 Table 4](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/156/241/table4&-c=36.9353256%20%2B21.2482441&-c.rs=300&-out.add=_r&-sort=_r&-out=ATOID,RAJ2000,DEJ2000&-out.max=10). The [ATLAS forced photometry queue](https://fallingstar-data.com/forcedphot/) requires sign-in. No forced photometry was requested and no ATLAS time series was used.

## Survey credits

Catalina data are described by [Drake et al. 2009](https://doi.org/10.1088/0004-637X/696/1/870). CSS received NASA funding under NNG05GF22G. CRTS received NSF support under AST-0909182 and AST-1313422. See [Catalina acknowledgments](http://nesssi.cacr.caltech.edu/DataRelease/FAQ2.html#reference).

ASAS-SN Sky Patrol V3, release 85548276addd484b, serve ID 59a069d24cd114b7. See [Shappee et al., in preparation](https://asassn-v3.ifa.hawaii.edu/docs/citation.html), [Kochanek et al. 2017](https://doi.org/10.1088/1538-3873/aa80d9) and [Shappee et al. 2014](https://doi.org/10.1088/0004-637X/788/1/48). Support includes Moore Foundation grants GBMF5490 and GBMF10501, Sloan Foundation grants G-2021-14192 and G-2026-79678, and NSF AST-2407205. The ATLAS crossmatch uses [Heinze et al. 2018](https://doi.org/10.3847/1538-3881/aae47f) via CDS VizieR.
