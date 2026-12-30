"""Cross-match Gaia DR3 and DR4 and fold DR4 photometry on a frozen TESS clock."""

import argparse
import hashlib
import io
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.time import Time

SOURCE = 87721378421788288
RA, DEC = 36.93532561, 21.24824407  # Propagated Gaia DR3 J2000, degrees
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
DATALINK = "https://gea.esac.esa.int/data-server/data"
BASE = Path(__file__).resolve().parent

# Only TESS enters this clock (primary midpoints, cycle 0 in sector 43).
# These are BJD_TDB values, not the VSX HJD_UTC fit.
EPOCH = 2459482.791385542
PERIOD = 7.78770973536377
SECONDARY = 0.38163174320107
WIDTH_H = 3.05878033446256
CORE_H = 0.85


def queries():
    cone = f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{RA},{DEC},0.0014))"
    for release in ("gaiadr3", "gaiadr4"):
        dr4 = release == "gaiadr4"
        fields = {
            "gaia_source": "ra,dec,phot_g_mean_mag,phot_variable_flag",
            "vari_eclipsing_binary": "frequency,frequency_error",
            "vari_classifier_result": "classifier_name,"
            + ("classifier_best_class_name" if dr4 else "best_class_name"),
            "vari_rotation_modulation": "best_rotation_period,best_rotation_period_error"
            + (",num_valid_segments" if dr4 else ""),
            "flags": "has_epoch_photometry",
        }
        for key, cols in fields.items():
            table = key
            if key == "flags":
                table = "all_source_flags" if dr4 else "gaia_source"
            where = cone if key == "gaia_source" else f"source_id={SOURCE}"
            adql = f"SELECT source_id,{cols} FROM {release}.{table} WHERE {where}"
            yield (
                f"{release}_{key}.csv",
                TAP,
                dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=adql),
            )
    yield (
        "gaiadr4_epochs.csv",
        DATALINK,
        dict(
            RETRIEVAL_TYPE="EPOCH_PHOTOMETRY",
            RELEASE="Gaia DR4",
            ID=str(SOURCE),
            DATA_STRUCTURE="DATAMODEL_STANDARD",
            FORMAT="CSV",
            VALID_DATA="FALSE",
        ),
    )


def validate(payload, url, params):
    # A server error or an error message must never count as an empty EB table.
    header = (
        "solution_id,source_id,transit_id,"
        if url == DATALINK
        else params["QUERY"].split(" FROM ")[0][len("SELECT ") :]
    )
    if not payload.startswith(header.encode()) or not payload.endswith(b"\n"):
        raise ValueError(f"Unexpected or incomplete CSV: {payload[:150]!r}")
    df = pd.read_csv(io.BytesIO(payload), dtype={"source_id": "int64"})
    if len(df) and not (df.source_id == SOURCE).all():
        raise ValueError("Ambiguous cone match or unexpected identifier")
    return df


def read_inputs(cache, download):
    sources, tables = {}, {}
    for name, url, params in queries():
        path = cache / name
        if path.exists():
            payload = path.read_bytes()
            table = validate(payload, url, params)
        elif not download:
            raise FileNotFoundError(
                f"Missing {name}. To query ESA explicitly, add --download."
            )
        else:
            cache.mkdir(parents=True, exist_ok=True)
            for attempt in range(5):
                try:
                    response = requests.get(url, params=params, timeout=(15, 100))
                    response.raise_for_status()
                    payload = response.content
                    table = validate(payload, url, params)
                    break
                except requests.RequestException:
                    if attempt == 4:
                        raise
                    time.sleep(5 * 2**attempt)
            path.write_bytes(payload)
        sources[name] = dict(
            endpoint=url,
            parameters=params,
            rows=len(table),
            sha256=hashlib.sha256(payload).hexdigest(),
        )
        tables[name] = table
    return tables, sources


def catalogs(tables):
    rows = {}
    center = SkyCoord(RA, DEC, unit="deg")
    for dr in ("gaiadr3", "gaiadr4"):

        def select(key):
            return tables[f"{dr}_{key}.csv"]

        star = select("gaia_source")
        if len(star) != 1 or len(select("flags")) != 1:
            raise ValueError(f"No unique {dr} source and flag row")
        sky = SkyCoord(star.ra.iloc[0], star.dec.iloc[0], unit="deg")
        distance = center.separation(sky).arcsec
        if distance > 0.3:
            raise ValueError("Check source match and proper motion")
        rows[dr] = dict(
            source_id=str(SOURCE),
            ra_deg=sky.ra.deg,
            dec_deg=sky.dec.deg,
            offset_from_J2000_arcsec=float(distance),
            variable_flag=star.phot_variable_flag.iloc[0],
            epoch_available=bool(select("flags").has_epoch_photometry.iloc[0]),
        )
        for key in (
            "vari_eclipsing_binary",
            "vari_classifier_result",
            "vari_rotation_modulation",
        ):
            records = select(key).drop(columns=["source_id"]).to_dict("records")
            for item in records:
                if key == "vari_eclipsing_binary" and item["frequency"] > 0:
                    item["period_days"] = 1.0 / item["frequency"]
            rows[dr][key] = records
    return rows


def fold(epochs):
    if not len(epochs) or not epochs.transit_id.is_unique:
        raise ValueError("Missing or duplicated Gaia transits")
    summary = dict(
        epoch_bjd_tdb=EPOCH,
        period_days=PERIOD,
        phase_secondary=SECONDARY,
        primary_duration_hours=WIDTH_H,
        core_halfwidth_hours=CORE_H,
        field_transits=len(epochs),
        bands={},
    )
    for band in ("g", "bp", "rp"):
        values = epochs[
            [f"{band}_{col}" for col in ("obs_time", "mag", "flux_over_error")]
        ].to_numpy(float)
        use = np.isfinite(values).all(axis=1) & (values[:, 2] > 0)
        days, mag, snr = values[use].T
        # Gaia reports BJD(TCB) - 2455197.5 d. Convert scales before differencing.
        t = Time(2455197.5, days, format="jd", scale="tcb").tdb
        cycles = ((t.jd1 - EPOCH) + t.jd2) / PERIOD
        dt_pri = (cycles - np.rint(cycles)) * (PERIOD * 24)
        dt_sec = (cycles - SECONDARY - np.rint(cycles - SECONDARY)) * (PERIOD * 24)
        summary["bands"][band] = dict(
            n=len(t),
            first_date_tdb=t.min().iso,
            last_date_tdb=t.max().iso,
            primary_nearest_h=float(np.min(abs(dt_pri))),
            secondary_nearest_h=float(np.min(abs(dt_sec))),
            primary_in_duration=int((abs(dt_pri) <= WIDTH_H / 2).sum()),
            primary_in_core=int((abs(dt_pri) <= CORE_H).sum()),
            secondary_in_core=int((abs(dt_sec) <= CORE_H).sum()),
        )
        if band == "g":
            g = pd.DataFrame(
                dict(
                    transit_id=epochs.loc[use, "transit_id"].to_numpy(),
                    bjd_tdb=t.jd,
                    phase=cycles % 1.0,
                    hours_from_primary=dt_pri,
                    hours_from_secondary=dt_sec,
                    g_mmag_from_median=(mag - np.median(mag)) * 1e3,
                    error_mmag=2500 / (np.log(10) * snr),
                    g_n_obs=epochs.loc[use, "g_n_obs"].to_numpy(),
                )
            ).sort_values("bjd_tdb")
            summary["g_mad_scaled_mmag"] = float(
                1.4826 * np.median(abs(g.g_mmag_from_median))
            )
    return g, summary


def figure(g, dest):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=(10, 4.6), facecolor="white")
    ax = fig.add_axes([0.091, 0.215, 0.875, 0.575])
    fig.text(
        0.091,
        0.919,
        "TIC 247007341    /    Gaia DR4 sampling of the TESS ephemeris",
        fontsize=15,
        weight="bold",
        color="#182e42",
    )
    fig.text(
        0.091,
        0.855,
        f"{len(g)} field transits    ·    G band    ·    "
        f"P = {PERIOD:.8f} d    ·    Primary epoch BJD (TDB) {EPOCH:.6f}",
        fontsize=10,
        color="#54667b",
    )
    ax.set_axisbelow(True)
    ax.grid(axis="y", lw=0.65, color="#dbe4ed")
    for center, width, name, color in [
        (0, WIDTH_H / 2, "Primary", "#ad4718"),
        (SECONDARY, CORE_H, "Secondary core", "#005593"),
    ]:
        half = width / (24 * PERIOD)
        ax.axvspan(center - half, center + half, color=color, alpha=0.18, lw=0)
        ax.text(
            center + 0.014,
            0.933,
            name,
            color=color,
            transform=ax.get_xaxis_transform(),
            fontsize=9,
        )
    phase = (g.phase + 0.25) % 1 - 0.25
    ax.errorbar(
        phase,
        g.g_mmag_from_median,
        yerr=g.error_mmag,
        fmt="o",
        color="#006f74",
        ecolor="#518c93",
        ms=4,
        lw=0.85,
        capsize=1.3,
    )
    ax.set(
        xlim=(-0.259, 0.759),
        ylim=(29, -32),
        ylabel="G minus median (mmag)",
        xlabel="Phase at the TESS period",
    )
    ax.tick_params(direction="in", top=True, right=True)
    for spine in ax.spines.values():
        spine.set_color("#617788")
    fig.text(
        0.091,
        0.044,
        f"Closest G point to primary minimum is {g.hours_from_primary.abs().min():.2f} h away. "
        "Bars propagate reported flux errors only. Data from ESA Gaia / DPAC.",
        fontsize=9,
        color="#54667b",
    )
    fig.savefig(dest, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=BASE / ".cache")
    parser.add_argument(
        "--download",
        action="store_true",
        help="Fetch missing files from the Gaia Archive",
    )
    parser.add_argument("--out", type=Path, default=BASE)
    args = parser.parse_args()
    tables, manifest = read_inputs(args.cache, args.download)
    result = catalogs(tables)
    g, stats = fold(tables["gaiadr4_epochs.csv"])
    result["fold"] = stats
    args.out.mkdir(exist_ok=True, parents=True)
    for name, obj in [("gaia-check", result), ("gaia-inputs", manifest)]:
        payload = json.dumps(obj, indent=2, allow_nan=False)
        (args.out / f"{name}.json").write_text(payload + "\n", encoding="utf-8")
    g.to_csv(args.out / "gaia-g-phase.csv", index=False, float_format="%.9f")
    figure(g, args.out / "gaia-g-phase.png")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
