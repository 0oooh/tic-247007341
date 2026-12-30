"""Clock for the source of the eclipses in the TIC 247007337 pixel stamp.

Run with python src/ephemeris.py.
The published numerical input is results/eclipse-timings.csv. The ZTF data play
no part in this timing solution. Built-in solar-system coordinates suffice.
"""

import json
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.constants import c
from astropy import units as u
from astropy.utils import iers

from common import S as OUT

iers.conf.auto_download = False

REF = -48  # Sector 43, an observed primary eclipse
TESS = SkyCoord(36.929542273514, 21.2614434962709, unit="deg")  # RA_OBJ, DEC_OBJ
SOURCE = SkyCoord(36.93534893787, 21.24821646498, unit="deg")  # Gaia DR3 at 2016.0


def to_hjd(btjd):
    """Return HJD_UTC and BJD_TDB for the off-target source.

    TESS times in this product are referred to the stamp's target. Use the
    Earth as observer ONLY in the *differential* projection for the ~51 arcsec
    offset. A 2 light-second observer displacement changes this by <0.001 s.
    Proper-motion effects on this correction are immaterial for minute errors.
    """
    b = Time(2457000.0, np.asarray(btjd, float), format="jd", scale="tdb")
    a = TESS.cartesian.xyz.value
    n = SOURCE.cartesian.xyz.value

    def light_days(body, t):
        return (get_body_barycentric(body, t, ephemeris="builtin").xyz / c).to_value(
            u.day
        )

    arrival = b - (a @ light_days("earth", b)) * u.day
    earth = light_days("earth", arrival)
    sun = light_days("sun", arrival)
    dt = (n - a) @ earth
    utc = (arrival.utc.jd1 - arrival.tdb.jd1) + (arrival.utc.jd2 - arrival.tdb.jd2)
    hjd = btjd + dt + utc - n @ sun
    assert np.allclose(
        hjd, arrival.utc.jd - 2457000 + n @ (earth - sun), rtol=0, atol=1.0e-6
    )
    return hjd, btjd + dt


def clock(x, t):
    X = np.column_stack([np.ones(len(x)), x])
    ep, p = np.linalg.lstsq(X, t, rcond=None)[0]
    errors = t - (ep + p * x)
    cov = np.linalg.inv(X.T @ X) * (errors @ errors) / (len(x) - 2)
    se_ep, se_p = np.sqrt(np.diag(cov))
    return dict(
        epoch=float(ep + 2457000.0),
        period_d=float(p),
        se_epoch_d=float(se_ep),
        se_period_d=float(se_p),
        rms_min=float(np.sqrt(np.mean(errors**2)) * 1440),
    )


def run():
    OUT.mkdir(exist_ok=True)
    t = pd.read_csv(OUT / "eclipse-timings.csv")
    k = t.cycle.to_numpy() - REF
    assert len(np.unique(k)) == len(t) == 13 and 0 in k
    hjd, bjd = to_hjd(t.btjd.to_numpy())
    fit = clock(k, hjd)
    e = fit["epoch"] - 2457000.0
    p = fit["period_d"]
    t["cycle_vsx"] = k
    t["hjd_utc"] = hjd + 2457000
    t["bjd_tdb_neighbor"] = bjd + 2457000
    t["residual_hjd_min"] = (hjd - e - p * k) * 1440
    t["stamp_to_hjd_s"] = (hjd - t.btjd) * 86400
    t.to_csv(OUT / "period-events.csv", index=False)

    # Event resampling keeps the position and timing of each event together.
    rng = np.random.default_rng(247007341)
    jj = rng.integers(0, len(k), size=(50000, len(k)))
    x, y = k[jj], hjd[jj]
    xc = x - x.mean(axis=1, keepdims=True)
    bp = (xc * (y - y.mean(axis=1, keepdims=True))).sum(axis=1) / (xc**2).sum(axis=1)
    be = y.mean(axis=1) - bp * x.mean(axis=1)
    boot = dict(
        replicates=len(bp),
        period_quantiles_16_50_84_d=np.quantile(bp, [0.16, 0.5, 0.84]).tolist(),
        epoch_quantiles_16_50_84_hjd=(
            2457000 + np.quantile(be, [0.16, 0.5, 0.84])
        ).tolist(),
    )
    # Stress test shared within-sector noise. Enumerate every ordered draw
    # of five sectors with replacement. Exclude draws with one season only.
    from itertools import product

    sectors = np.asarray(t.sector)
    draw = []
    for seq in product(np.unique(sectors), repeat=5):
        idx = np.concatenate([np.flatnonzero(sectors == s) for s in seq])
        if np.ptp(k[idx]) < 50:
            continue
        xx = k[idx] - k[idx].mean()
        draw.append((xx @ (hjd[idx] - hjd[idx].mean())) / (xx @ xx))
    boot["sector_draws_with_long_baseline"] = len(draw)
    boot["sector_period_quantiles_16_50_84_d"] = np.quantile(
        draw, [0.16, 0.5, 0.84]
    ).tolist()
    rows = []
    for season in [[18], [42, 43], [70, 71]]:
        m = t.sector.isin(season).to_numpy()
        f = clock(k[~m], hjd[~m])
        delta = hjd[m] - (f["epoch"] - 2457000) - f["period_d"] * k[m]
        rows.append(
            dict(
                omitted="+".join(map(str, season)),
                **f,
                period_shift_s=(f["period_d"] - p) * 86400,
                epoch_shift_s=(f["epoch"] - fit["epoch"]) * 86400,
                max_abs_omitted_error_min=max(abs(delta)) * 1440,
            )
        )
    pd.DataFrame(rows).to_csv(OUT / "period-seasons.csv", index=False)
    summary = dict(
        reference_original_cycle=REF,
        observed_hjd_utc=float(t.loc[k == 0, "hjd_utc"].iloc[0]),
        hjd_utc_fit=fit,
        bjd_tdb_fit=clock(k, bjd),
        bootstrap=boot,
        max_season_period_shift_s=max(abs(r["period_shift_s"]) for r in rows),
        max_season_epoch_shift_s=max(abs(r["epoch_shift_s"]) for r in rows),
        median_width_h=float(t.width_hr.median()),
        median_width_pct=float(t.width_hr.median() * 100 / (24 * p)),
    )
    text = json.dumps(summary, indent=2, allow_nan=False)
    print(text)
    (OUT / "period.json").write_text(text + "\n")


if __name__ == "__main__":
    run()
