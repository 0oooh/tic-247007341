"""Offline consistency and numerical regression checks on published results."""

import json
import numpy as np
import pandas as pd
from common import S, FIG, ROOT, wrap
from PIL import Image


def check_archives(clock):
    ext = ROOT / "external"
    gaia = json.loads((ext / "gaia/gaia-check.json").read_text())
    for key in ("gaiadr3", "gaiadr4"):
        assert gaia[key]["source_id"] == "87721378421788288"
        assert gaia[key]["vari_eclipsing_binary"] == []
    g = pd.read_csv(ext / "gaia/gaia-g-phase.csv")
    offset = 24 * wrap(g.bjd_tdb, clock["period_days"], clock["epoch_bjd_tdb"])
    np.testing.assert_allclose(offset, g.hours_from_primary, rtol=0, atol=1e-6)
    assert len(g) == 68 and 6.40 < offset.abs().min() < 6.42
    ps1 = pd.read_csv(ext / "ps1/detections.csv")
    assert len(ps1) == 62 and ps1[["primary_h", "secondary_h"]].abs().min().min() > 2
    arch = pd.read_csv(ext / "archival/core-dates.csv").query("event == 'primary'")
    assert arch["count"].sum() == 31 and arch.date.nunique() == 12
    assert (arch.median_dmag > 0).sum() == 11
    assert (arch.date.min(), arch.date.max()) == ("2006-08-29", "2025-09-20")
    summary = pd.read_csv(ext / "archival/summary.csv").query("event == 'primary'")
    assert summary.fainter.sum() == 30 and summary.core_n.sum() == 31
    for path in [ext / "archival/archival.png", ext / "gaia/gaia-g-phase.png"]:
        with Image.open(path) as im:
            im.verify()


def check():
    if not __debug__:
        raise RuntimeError("Run without -O to enable checks")

    def read(name):
        return pd.read_csv(S / (name + ".csv"))

    def summary(name):
        return json.loads((S / (name + ".json")).read_text())

    ev = read("period-events")
    actual = read("oc")
    assert (
        set(ev.sector) == {18, 42, 43, 70, 71}
        and len(ev) == ev.cycle_vsx.nunique() == 13
    )
    np.testing.assert_array_equal(ev.cycle_vsx, actual.cycle_vsx)
    p = summary("period")
    for times, key in [("hjd_utc", "hjd_utc_fit"), ("bjd_tdb_neighbor", "bjd_tdb_fit")]:
        b, a = np.polyfit(ev.cycle_vsx, ev[times] - 2457000, 1)
        np.testing.assert_allclose(
            [a + 2457000, b], [p[key]["epoch"], p[key]["period_d"]], rtol=0, atol=1e-9
        )
        resid = (ev[times] - 2457000 - a - b * ev.cycle_vsx) * 1440
        np.testing.assert_allclose(
            resid,
            ev.residual_hjd_min if times == "hjd_utc" else actual.oc_bjd_min,
            atol=2e-6,
        )
    fit = summary("clock")
    assert 1.16 < fit["rms_linear_min"] < 1.18
    assert abs(fit["period_days"] - 7.787709735) < 1e-8
    check_archives(fit)
    assert abs(p["hjd_utc_fit"]["period_d"] - 7.787710045) < 1e-8
    assert p["bootstrap"]["replicates"] == 50000
    assert p["bootstrap"]["sector_draws_with_long_baseline"] == 3060
    assert len(read("period-seasons")) == 3
    loc = read("pixel-localization")
    pix = read("pixel-events")
    assert loc.events.sum() == len(pix) == 13
    assert (loc.centroid_to_neighbor_arcsec < 4.71).all() and (
        loc.centroid_to_target_arcsec > 43
    ).all()
    for prefix in ("", "unadjusted_"):
        assert (
            pix[prefix + "peak_to_neighbor_px"] < pix[prefix + "peak_to_target_px"]
        ).all()
    sec = read("eclipse-secondary").merge(loc, on="sector", validate="one_to_one")
    np.testing.assert_array_equal(
        sec[["peak_x_x", "peak_y_x"]].values, sec[["peak_x_y", "peak_y_y"]].values
    )
    assert sec.n.sum() == 14 and (sec.neighbor_px < sec.target_px).all()
    alias = read("alias-events")
    for key, expected in [
        ("primary", (13, 5.813)),
        ("secondary", (14, 0.686)),
        ("half", (13, 0.036)),
        ("half_plus_secondary", (13, 0.002)),
    ]:
        subset = alias[alias.window == key]
        assert len(subset) == expected[0] and subset.parity.nunique() == 2
        assert abs(subset.depth_pct.median() - expected[1]) < 0.002
    z = read("ztf-primary")
    assert z.night_mjd.nunique() == 6 and len(z) == 8 and z.drop_pct.min() > 5
    np.testing.assert_allclose(100 * (1 - 10 ** (-0.4 * z.dmag)), z.drop_pct, atol=1e-6)
    for file in ("timing", "TIC247007341-phase", "TIC247007341-source"):
        with Image.open(FIG / (file + ".png")) as im:
            im.verify()
    print(
        "Passed timing, localization, alias, ZTF, external archive and figure checks."
    )


if __name__ == "__main__":
    check()
