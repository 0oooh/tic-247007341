"""Check Pan-STARRS1 archive coverage of the TESS ephemeris for TIC 247007341."""

import argparse
import re
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS

OUT = Path(__file__).resolve().parent
STAR = SkyCoord(36.93532561, 21.24824407, unit="deg")
SITE = EarthLocation.from_geodetic(-156.257, 20.707, 3052)
OBJ = 133490369353158451
API = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/"
URL = {
    "mean.csv": API + "mean.csv?ra=36.93532561&dec=21.24824407&radius=0.001",
    "detection.csv": API + f"detection.csv?objID={OBJ}",
    "warps.csv": (
        "https://ps1images.stsci.edu/cgi-bin/ps1filenames.py"
        "?ra=36.93532561&dec=21.24824407&type=warp&format=csv"
    ),
}
EPOCH = 2459482.7906  # HJD (UTC)
PERIOD = 7.787710
SECONDARY = 0.38163
iers.conf.auto_download = False


def download(cache):
    cache.mkdir(parents=True, exist_ok=True)
    manifest = []
    for name, url in URL.items():
        path = cache / name
        if not path.exists():
            r = requests.get(url, timeout=60)
            r.raise_for_status()
            if not r.content.startswith((b"objName,", b"objID,", b"projcell ")):
                raise ValueError(f"Unexpected response for {name}")
            path.write_bytes(r.content)
        manifest.append(
            dict(file=name, url=url, sha256=sha256(path.read_bytes()).hexdigest())
        )
    return pd.DataFrame(manifest)


def relative_time(mjd):
    """Input is mid-exposure MJD (TAI)."""
    t = Time(np.asarray(mjd), format="mjd", scale="tai", location=SITE)
    h = t.utc.jd + t.light_travel_time(STAR, "heliocentric", ephemeris="builtin").jd

    def dt(phase):
        return 24 * ((h - EPOCH - PERIOD * phase + PERIOD / 2) % PERIOD - PERIOD / 2)

    return pd.DataFrame(
        dict(utc=t.utc.isot, hjd_utc=h, primary_h=dt(0), secondary_h=dt(SECONDARY))
    )


def inspect_warp(cache, filename):
    if not re.fullmatch(r"/rings\.v3\.skycell/\d+/\d+/[a-z0-9_.]+\.fits", filename):
        raise ValueError("Unexpected PS1 warp identifier")
    url = "https://ps1images.stsci.edu" + filename
    path = cache / Path(filename).name
    if not path.exists():
        r = requests.get(url, timeout=90)
        r.raise_for_status()
        if not r.content.startswith(b"SIMPLE  =") or len(r.content) % 2880:
            raise ValueError("Invalid FITS file")
        path.write_bytes(r.content)
    with fits.open(path) as hd:
        image = hd[1]
        hdr = image.header
        mjd = hdr["MJD-OBS"] + hdr["EXPTIME"] / 172800
        x, y = WCS(hdr).all_world2pix(STAR.ra.deg, STAR.dec.deg, 0)
        i, j = int(np.rint(x)), int(np.rint(y))
        pixels = image.section[j - 25 : j + 26, i - 25 : i + 26]
        if pixels.shape != (51, 51):
            raise ValueError("Source too close to skycell edge")
        return dict(
            file=path.name,
            x0=float(x),
            y0=float(y),
            finite_pixels_51x51=np.isfinite(pixels).sum(),
            **relative_time([mjd]).iloc[0].to_dict(),
            url=url,
            sha256=sha256(path.read_bytes()).hexdigest(),
        )


def analyze(cache):
    manifest = download(cache)
    sky = pd.read_csv(cache / "mean.csv")
    sep = STAR.separation(SkyCoord(sky.raMean, sky.decMean, unit="deg")).arcsec
    sky["offset_j2000_arcsec"] = sep
    hit = sky.loc[sep.argmin()]
    if hit.objID != OBJ or sep.min() > 0.3:
        raise ValueError("The nearest mean position failed the identity check")
    sky[
        ["objID", "raMean", "decMean", "nDetections", "offset_j2000_arcsec"]
    ].sort_values("offset_j2000_arcsec").to_csv(
        OUT / "field.csv", index=False, float_format="%.9f"
    )

    d = pd.read_csv(cache / "detection.csv")
    if (
        len(d) != hit.nDetections
        or not d.detectID.is_unique
        or not d.objID.eq(OBJ).all()
    ):
        raise ValueError("Incomplete detection table or unexpected association")
    a = relative_time(d.obsTime)
    a["detectID"] = d.detectID
    a["band"] = d.filterID.map(dict(enumerate("grizy", start=1)))
    valid = (d.psfFlux > 0) & (d.psfFluxErr > 0) & np.isfinite(d.psfFlux + d.psfFluxErr)
    a["photom_psf"] = ((d.infoFlag3 & 0x00100000) != 0) & valid
    a["psf_ab_mag"] = -2.5 * np.log10(d.psfFlux.where(valid) / 3631)
    a["formal_err_mag"] = (
        2.5 / np.log(10) * d.psfFluxErr.where(valid) / d.psfFlux.where(valid)
    )
    a.sort_values("hjd_utc").to_csv(
        OUT / "detections.csv", index=False, float_format="%.8f"
    )

    rows = []
    for key, group in [("all", a), *a.groupby("band")]:
        good = group[group.photom_psf]
        rows.append(
            dict(
                band=key,
                detections=len(group),
                photom_psf=len(good),
                median_psf_ab_mag=good.psf_ab_mag.median() if key != "all" else np.nan,
                nearest_primary_h=good.primary_h.abs().min(),
                nearest_secondary_h=good.secondary_h.abs().min(),
                within_2h_all=int(
                    (
                        (group.primary_h.abs() <= 2) | (group.secondary_h.abs() <= 2)
                    ).sum()
                ),
            )
        )
    summary = pd.DataFrame(rows)
    summary.to_csv(OUT / "coverage.csv", index=False, float_format="%.5f")
    # The image index lists exposures over a whole sky cell. Some will be blank here.
    w = pd.read_csv(cache / "warps.csv", sep=r"\s+")
    b = relative_time(w.mjd)
    # Allow six minutes for index time conventions. Use FITS start + half the
    # actual exposure, in TAI, for the two selected frames.
    near = (b.primary_h.abs() <= 2.1) | (b.secondary_h.abs() <= 2.1)
    frames = [inspect_warp(cache, name) for name in w.loc[near, "filename"]]
    pd.DataFrame(frames).to_csv(
        OUT / "warp-windows.csv", index=False, float_format="%.8f"
    )
    manifest.to_csv(OUT / "inputs.csv", index=False)
    print(summary.to_string(index=False))
    print(f"{near.sum()} of {len(w)} warp timestamps near predicted eclipses")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path(".cache"))
    analyze(parser.parse_args().cache)
