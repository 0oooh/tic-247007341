"""Test the published-for-review TESS clock against earlier and later public photometry.

Use --fetch once to populate a local cache. This script does not optimize the period.
"""

from pathlib import Path
import argparse
import hashlib
import json
import re
import os

import numpy as np
import pandas as pd
import requests
from astropy import units as u
from astropy.constants import c
from astropy.coordinates import EarthLocation, SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
OUT = Path(__file__).resolve().parent
SOURCE = SkyCoord(36.9353256, 21.2482441, unit="deg")
PERIOD, EPOCH = 7.787710, 2459482.7906  # HJD UTC
SECONDARY = 0.381632
CSS_FORM = "http://nunuku.caltech.edu/cgi-bin/getcssconedb_release_imgN.cgi"
CSS_PARAMS = dict(
    RADec="36.9353256 +21.2482441",
    Rad="0.12",
    IMG="nun",
    DB="photcat",
    OUT="csv",
    SHORT="long",
)
ASAS_URL = (
    "https://asassn-v3.ifa.hawaii.edu/v3/r/59a069d24cd114b7/stars/464865/lc?format=csv"
)
ATLAS_URL = (
    "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/156/241/table4"
    "&-c=36.9353256%20%2B21.2482441&-c.rs=300&-out.add=_r&-sort=_r"
    "&-out=ATOID,RAJ2000,DEJ2000&-out.max=10"
)


def get(url):
    resp = requests.get(url, timeout=60)
    resp.raise_for_status()
    return resp.content


def fetch(cache):
    cache.mkdir(exist_ok=True, parents=True)
    for name, url, marker in [
        ("v3pinned.csv", ASAS_URL, b"# serve_id: 59a069d24cd114b7"),
        ("atlasvars.tsv", ATLAS_URL, b"#Name: J/AJ/156/241/table4"),
    ]:
        dest = cache / name
        if not dest.exists():
            raw = get(url)
            if marker not in raw:
                raise ValueError("Unexpected archive product " + name)
            dest.write_bytes(raw)
    dest = cache / "css-lightcurve.csv"
    if not dest.exists():
        args = {key: (None, val) for key, val in CSS_PARAMS.items()}
        args[".submit"] = (None, "Submit")
        reply = requests.post(CSS_FORM, files=args, timeout=60)
        reply.raise_for_status()
        link = re.search(
            r"http://nunuku[.]caltech[.]edu/DataRelease/upload/result_web_[a-zA-Z0-9_-]+[.]csv",
            reply.text,
        )
        if not link:
            raise RuntimeError(
                "CSDR3 returned no data link. See README for the manual query."
            )
        raw = get(link[0])
        if not raw.startswith(b"MasterID,ID,Mag,Magerr,"):
            raise ValueError("Unexpected CSDR3 file format")
        dest.write_bytes(raw)


def timed(tab):
    t = tab.hjd.to_numpy()
    tab["date"] = [s[:10] for s in Time(t, format="jd", scale="utc").iso]
    for key, ph in [("hours", 0.0), ("secondary_hours", SECONDARY)]:
        q = (t - EPOCH) / PERIOD - ph
        tab[key] = (q - np.rint(q)) * PERIOD * 24
    tab["out"] = (abs(tab.hours) > 2.0) & (abs(tab.secondary_hours) > 2.0)
    return tab


def catalina(cache):
    x = pd.read_csv(cache / "css-lightcurve.csv")
    assert (x.MasterID == 1121013032081).all() and x.ID.is_unique
    offsets = SOURCE.separation(SkyCoord(x.RA, x.Dec, unit="deg")).arcsec
    x = x[
        (offsets < 2)
        & (x.Blend == 0)
        & (x.Magerr > 0)
        & np.isfinite(x.Mag + x.Magerr + x.MJD)
    ].copy()
    # CSDR3 lists MJD. Assume exposure start in UTC. A half-exposure
    # ambiguity (7.5 to 22.5 seconds) does not change core membership.
    site = EarthLocation.from_geodetic(-110.79, 32.42, 2500)
    t = Time(
        x.MJD.values + x.exposure.values / 172800,
        format="mjd",
        scale="utc",
        location=site,
    )
    x["hjd"] = (t + t.light_travel_time(SOURCE, kind="heliocentric")).jd
    x = timed(x)
    assert (abs(abs(x.hours) - 0.85) > x.exposure / 7200).all()
    x["mag_err"] = x.Magerr
    x["dmag"] = x.Mag - x.loc[x.out, "Mag"].median()
    x["survey"] = "Catalina unfiltered"
    return x


def asassn(cache):
    text = (cache / "v3pinned.csv").read_text()
    meta = json.loads(
        next(row[10:] for row in text.splitlines() if row.startswith("# object: "))
    )
    assert meta["star_id"] == 464865 and "# serve_id: 59a069d24cd114b7" in text
    assert SOURCE.separation(SkyCoord(meta["ra"], meta["dec"], unit="deg")).arcsec < 1
    x = pd.read_csv(cache / "v3pinned.csv", comment="#")
    x = x[
        (x.quality == 0)
        & (x.detected == 1)
        & (x.mag_err > 0)
        & (x.mag_err <= 0.10)
        & np.isfinite(x.mag + x.mag_err + x.bjd)
    ].copy()
    # BJD(TDB) to HJD(UTC). The Sun correction varies slowly over the
    # light travel time. This approximation suffices for 51 min windows.
    b = Time(x.bjd.to_numpy(), format="jd", scale="tdb")
    sun = get_body_barycentric("sun", b, ephemeris="builtin").xyz
    x["hjd"] = b.utc.jd - SOURCE.cartesian.xyz.value @ (sun / c).to_value(u.day)
    x = timed(x)
    groups = x.groupby(["band", "camera", "field"])
    x["dmag"] = x.mag - groups.mag.transform(lambda y: y[x.out.loc[y.index]].median())
    assert x.dmag.notna().all()
    x["survey"] = "ASAS-SN " + x.band
    return x


def statistics(series):
    counts, nights, profiles = [], [], []
    for name, x in series.groupby("survey", sort=False):
        y = x.loc[x.out, "dmag"]
        for label, offset in [("primary", "hours"), ("secondary", "secondary_hours")]:
            core = x[abs(x[offset]) < 0.85]
            by_date = core.groupby("date").dmag.median()
            counts.append(
                dict(
                    survey=name,
                    event=label,
                    first=x.date.min(),
                    last=x.date.max(),
                    kept=len(x),
                    core_n=len(core),
                    fainter=int(sum(core.dmag > 0)),
                    dates=len(by_date),
                    dates_fainter=int(sum(by_date > 0)),
                    median_dmag=core.dmag.median(),
                    median_of_date_medians=by_date.median(),
                    outside_n=len(y),
                    outside_scaled_mad=1.4826 * np.median(abs(y - y.median())),
                )
            )
            for date, u0 in core.groupby("date"):
                nights.append(
                    dict(
                        survey=name,
                        event=label,
                        date=date,
                        count=len(u0),
                        hours_min=u0[offset].min(),
                        hours_max=u0[offset].max(),
                        median_dmag=u0.dmag.median(),
                        median_catalog_error=u0.mag_err.median(),
                    )
                )
        for date, block in x[abs(x.hours) < 2].groupby("date"):
            b = block.sort_values("hours")
            profiles.append(
                dict(
                    survey=name,
                    date=date,
                    n=len(b),
                    start_hours=b.hours.iloc[0],
                    end_hours=b.hours.iloc[-1],
                    start_dmag=b.dmag.iloc[0],
                    end_dmag=b.dmag.iloc[-1],
                    median_dmag=b.dmag.median(),
                    median_error=b.mag_err.median(),
                )
            )
    for fname, rows in [
        ("summary", counts),
        ("core-dates", nights),
        ("visits", profiles),
    ]:
        pd.DataFrame(rows).to_csv(
            OUT / (fname + ".csv"), index=False, float_format="%.6f"
        )
    print(pd.DataFrame(counts).round(4).to_string(index=False))


def plot(series, cache):
    os.environ.setdefault("MPLCONFIGDIR", str(cache / "mpl"))
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ink = "#1b3448"
    settings = {
        "font.size": 9.5,
        "axes.labelcolor": ink,
        "axes.edgecolor": "#96a7af",
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
    }
    with plt.rc_context(settings):
        fig, (left, right) = plt.subplots(1, 2, figsize=(11.4, 5.25), sharey=True)
        fig.subplots_adjust(left=0.081, right=0.98, wspace=0.09, top=0.76, bottom=0.24)
        fig.text(0.081, 0.913, "TIC 247007341", weight="bold", fontsize=17)
        fig.text(
            0.98,
            0.92,
            "Archival photometry  /  TESS-only prediction",
            ha="right",
            fontsize=11,
        )
        fig.text(
            0.081,
            0.85,
            "Primary minima at HJD (UTC) 2459482.7906 + 7.787710 E     ·     Shaded interval ±51 min",
            fontsize=10,
        )
        for axis in (left, right):
            axis.set_xlim(-2.15, 2.15)
            axis.set_ylim(0.26, -0.17)
            axis.axvspan(-0.85, 0.85, color="#f6f0e4", zorder=-2)
            axis.axhline(0, color="#8f9da5", lw=0.9, ls="--")
            axis.grid(axis="y", color="#dce5e7", lw=0.5)
            axis.set_xlabel("Hours from predicted mid-eclipse")
            axis.set_xticks(range(-2, 3))
        left.set_ylabel("Magnitude relative to local survey baseline")
        left.set_title(
            "Catalina   /   individual exposures", loc="left", pad=11, weight="bold"
        )
        right.set_title(
            "ASAS-SN   /   one median per visit", loc="left", pad=11, weight="bold"
        )
        for date, mark, color in [
            ("2006-08-29", "o", "#006f74"),
            ("2014-10-13", "s", "#aa4226"),
        ]:
            b = series[
                (series.date == date) & (series.survey == "Catalina unfiltered")
            ].sort_values("hours")
            left.errorbar(
                b.hours,
                b.dmag,
                yerr=b.mag_err,
                fmt=mark + "-",
                lw=1,
                color=color,
                ms=4.3,
                capsize=2,
                label=date,
            )
        for band, mark, color in [("g", "o", "#006f74"), ("V", "s", "#aa4226")]:
            x = series[(series.survey == "ASAS-SN " + band) & (abs(series.hours) < 2)]
            b = x.groupby("date")[["hours", "dmag", "mag_err"]].median()
            right.errorbar(
                b.hours,
                b.dmag,
                yerr=b.mag_err,
                fmt=mark,
                color=color,
                ms=4.3,
                lw=0.85,
                capsize=1.5,
                label=band + " band",
            )
        for axis in (left, right):
            axis.legend(loc="lower left", fontsize=8.5, ncol=2, frameon=False)
        fig.text(
            0.081,
            0.083,
            "The vertical bars show catalog errors for Catalina and median per-exposure errors for ASAS-SN. Fainter is down.",
            fontsize=9,
        )
        fig.text(
            0.081,
            0.047,
            "Connected points share the same visit. These partial visits supply no independent eclipse centres.",
            fontsize=9,
        )
        fig.savefig(OUT / "archival.png", dpi=150)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path(".archive-cache"))
    parser.add_argument(
        "--fetch", action="store_true", help="Fetch public archives when missing"
    )
    parser.add_argument(
        "--plot", action="store_true", help="Also render the comparison figure"
    )
    args = parser.parse_args()
    if args.fetch:
        fetch(args.cache)
    atlas = (args.cache / "atlasvars.tsv").read_text()
    if "#Name: J/AJ/156/241/table4" not in atlas or "Error=" in atlas:
        raise ValueError("Unexpected VizieR response")
    if re.search(r"^\s*\d+[.]\d+\t", atlas, flags=re.MULTILINE):
        raise ValueError("Recheck ATLAS crossmatch before using these results.")
    for name in ("css-lightcurve.csv", "v3pinned.csv", "atlasvars.tsv"):
        print(name, hashlib.sha256((args.cache / name).read_bytes()).hexdigest())
    series = pd.concat([catalina(args.cache), asassn(args.cache)], ignore_index=True)
    statistics(series)
    if args.plot:
        plot(series, args.cache)


if __name__ == "__main__":
    main()
