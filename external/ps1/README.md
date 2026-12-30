# Pan-STARRS1 DR2 coverage of TIC 247007341

Pan-STARRS1 resolves a persistent source at the expected position. **None of its 62 detections falls within two hours of either predicted eclipse centre.** This archive adds historical photometry but does not extend the measured eclipse timing baseline.

## Identification and timing

The [MAST catalog API](https://catalogs.mast.stsci.edu/docs/panstarrs.html) returned three mean objects within 3.6 arcsec of the Gaia DR3 position propagated to J2000. PS1 object 133490369353158451 is 0.103 arcsec from that position. Both other entries have only a single detection each and lie about 3 arcsec away. The [offsets](field.csv) use the catalog mean coordinates without matching the observation epochs, so they only serve to identify the source.

The [detection times](detections.csv) run from 2010 August to 2014 September. The [PS1 timing documentation](https://outerspace.stsci.edu/pages/viewpage.action?pageId=442401391) specifies mid-exposure MJD in TAI. Astropy converts these to UTC and applies the heliocentric correction for Haleakalā. Predicted centres use HJD (UTC) 2459482.7906 + 7.787710 × E for integer E and an offset of 0.38163 cycles for the secondary. The symmetric two-hour windows are coverage checks, wider than the measured primary half-duration. The calculation assumes a constant period.

[Band summaries](coverage.csv) use the 50 positive, finite PSF measurements with the [PHOTOM_PSF flag](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812465/PS1%2BDetection%2BFlags). The nearest primary and secondary offsets are 3.26 h and 2.52 h. All 62 detections, including the other 12, enter the coverage test to avoid excluding faint measurements. The [PSF fluxes](https://outerspace.stsci.edu/spaces/PANSTARRS/pages/298812388/PS1%2BPSF%2Bphotometry%2Bof%2Bdetections) in Jy were converted to AB magnitudes using 3631 Jy as zero point. Formal errors propagate the catalog flux error only.

## Image-level check

Of 104 indexed [single-epoch images](https://outerspace.stsci.edu/pages/viewpage.action?pageId=428053074), two g-band frames on 2011 November 22 lie close to predicted secondary minimum. The initial index search allowed an extra six minutes for timestamp conventions. We recomputed times using the FITS start times and exposure lengths. Both images have **zero finite pixels** in a 51 × 51 box centred on the source using the FITS world coordinate system. These frames cannot constrain the secondary eclipse. [File locations, hashes, pixel positions and times](warp-windows.csv) are provided.

## Reproduction

Run `python ps1.py --cache /path/to/cache` from this directory with NumPy, pandas, Astropy and requests. The script retrieves [three public metadata and catalog files](inputs.csv) and two FITS images (about 60 MB total) when missing. Outputs go next to the script. Cached inputs allow offline reruns. Original observations are from the Pan-STARRS1 Surveys and PS1 Science Consortium, distributed by STScI via MAST.
