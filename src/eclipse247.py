"""Explore the off-target TESS signal. No ZTF observations enter the fit."""

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from common import S
from common import wrap, sigma
from locate247 import FILES, EPOCH, PERIOD, gaia_pos, load


def lightcurves():
    curves = []
    for sec in sorted(FILES):
        t, f, _, sap, w = load(sec)
        coords = w.all_world2pix(gaia_pos(np.median(t)), 0)
        yy, xx = np.indices(sap.shape)
        masks = [np.hypot(xx - x, yy - y) < 1 for x, y in coords]
        df = pd.DataFrame(dict(t=t, sector=sec))
        for m, k in zip([*masks, sap], ["target", "neighbor", "sap"]):
            df[k] = f[:, m].sum(axis=1)
        curves.append(df)
    return pd.concat(curves, ignore_index=True)


def local(a, p, e):
    h = wrap(a.t.values, p, e) * 24
    n = np.rint((a.t.values - e) / p).astype(int)
    for k in np.unique(n[np.abs(h) < 0.85]):
        sel = (n == k) & (np.abs(h) < 5)
        t = h[sel]
        if min(sum(t < -1.9), sum(t > 1.9), sum(abs(t) < 0.85)) < 25:
            continue
        x = a.loc[sel].copy()
        x["hours"] = t
        x["cycle"] = k
        out = abs(t) > 1.9
        for col in ["target", "neighbor", "sap"]:
            f = x[col].values
            keep = out.copy()
            for _ in range(3):
                base = np.polyval(np.polyfit(t[keep], f[keep], 1), t)
                dev = f / base - 1
                keep = out & (abs(dev) < 5 * sigma(dev[out]))
            x[col] = dev * 100
        yield x


def primary(a):
    rows = []
    for x in local(a, PERIOD, EPOCH):
        t = x.hours.to_numpy()

        def residual(par):
            t0, r, flat, depth = par
            pred = -depth * np.clip((r - abs(t - t0)) / (r * (1 - flat)), 0, 1)
            return pred - x.neighbor.to_numpy()

        fit = least_squares(
            residual,
            [0, 1.5, 0.15, 7],
            bounds=([-0.7, 0.55, 0, 1], [0.7, 2.15, 0.85, 15]),
            loss="soft_l1",
        )
        k = int(x.cycle.iloc[0])
        dt, r, flat, depth = fit.x
        rows.append(
            dict(
                sector=x.sector.iloc[0],
                cycle=k,
                btjd=EPOCH + PERIOD * k + dt / 24,
                width_hr=2 * r,
                flat_frac=flat,
                aperture_depth_pct=depth,
            )
        )
    tab = pd.DataFrame(rows)
    p, e = np.polyfit(tab.cycle, tab.btjd, 1)
    tab["residual_min"] = (tab.btjd - e - p * tab.cycle) * 1440
    tab.to_csv(S / "eclipse-timings.csv", index=False)
    print(tab.round(5).to_string(index=False))
    return p, e


def secondary(a, p, e):
    # Exploratory fixed-period scan of a 2 hr box at 5 minute intervals.
    b = a.copy()
    g = (b.t.diff() > 0.1).cumsum()
    b["y"] = (
        b.neighbor
        / b.neighbor.groupby(g).transform(
            lambda x: x.rolling(451, center=True, min_periods=50).median()
        )
        - 1
    ) * 100
    m = int(round(p * 288))
    idx = np.floor(((b.t - e) / p % 1) * m).astype(int)
    hist = b.groupby(idx).y.median().reindex(range(m)).values
    score = np.nanmean([np.roll(hist, i) for i in range(-11, 13)], axis=0)
    i = 48 + np.nanargmin(score[48:-48])
    return i / m


def follow():
    a = lightcurves()
    p, e = primary(a)
    phase = secondary(a, p, e)
    print("TESS P, epoch, secondary phase, delay h", p, e, phase, p * phase * 24)
    pd.DataFrame([dict(period=p, epoch=e, secondary_phase=phase)]).to_csv(
        S / "eclipse-model.csv", index=False
    )
    event_rows = []
    bins = []
    for label, delay in [("primary", 0), ("secondary", phase)]:
        stack = pd.concat(local(a, p, e + delay * p), ignore_index=True)
        for k, x in stack.groupby("cycle"):
            m = abs(x.hours) < 0.85
            event_rows.append(
                dict(
                    kind=label,
                    sector=int(x.sector.iloc[0]),
                    cycle=k,
                    btjd=e + (k + delay) * p,
                    n=int(m.sum()),
                    **{
                        key + "_pct": -x.loc[m, key].mean()
                        for key in ["neighbor", "target", "sap"]
                    },
                )
            )
        for sec, u in [("all", stack), *stack.groupby("sector")]:
            for i, b in u.groupby(np.floor(u.hours * 4)):
                bins.append(
                    dict(
                        kind=label,
                        sector=sec,
                        hours=(i + 0.5) / 4,
                        n=len(b),
                        **{
                            key + "_pct": b[key].mean()
                            for key in ["neighbor", "target", "sap"]
                        },
                    )
                )
    tab = pd.DataFrame(event_rows)
    print(tab.round(4).to_string(index=False))
    tab.to_csv(S / "eclipse-apertures.csv", index=False)
    pd.DataFrame(bins).to_csv(S / "eclipse-fold.csv", index=False)


if __name__ == "__main__":
    follow()
