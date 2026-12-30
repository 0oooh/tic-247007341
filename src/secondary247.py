"""Vary secondary search by omitting one TESS sector, keeping the primary clock fixed."""

import pandas as pd
import numpy as np
from eclipse247 import lightcurves, secondary, local
from locate247 import FILES, load, gaia_pos
from common import S


def compare():
    model = pd.read_csv(S / "eclipse-model.csv").iloc[0]
    p, e = model.period, model.epoch
    a = lightcurves()
    rows = []
    for s in sorted(FILES):
        ph = secondary(a[a.sector != s].copy(), p, e)
        t, f, pointing, _, w = load(s)
        target, nb = w.all_world2pix(gaia_pos(np.median(t)), 0)
        maps = []
        flux = []
        for x in local(a[a.sector == s], p, e + ph * p):
            hrs = (t - (e + (x.cycle.iloc[0] + ph) * p)) * 24
            mask = (abs(hrs) < 0.85) | ((abs(hrs) < 5) & (abs(hrs) > 1.9))
            h = hrs[mask]
            X = np.column_stack(
                [np.ones(len(h)), h, -(abs(h) < 0.85).astype(float), pointing[mask]]
            )
            maps.append(np.einsum("i,ijk->jk", np.linalg.pinv(X)[2], f[mask]))
            flux.append(-x.neighbor[abs(x.hours) < 0.85].mean())
        avg = np.mean(maps, axis=0)
        pk = np.array(np.unravel_index(np.nanargmax(avg), avg.shape))[::-1]
        rows.append(
            dict(
                sector=s,
                phase_from_other_4=ph,
                delay_hours=ph * p * 24,
                n=len(flux),
                dips=sum(v > 0 for v in flux),
                median_drop_pct=np.median(flux),
                peak_x=pk[0],
                peak_y=pk[1],
                peak_eps=np.nanmax(avg),
                target_px=np.linalg.norm(pk - target),
                neighbor_px=np.linalg.norm(pk - nb),
            )
        )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    tab = compare()
    print(tab.round(4).to_string(index=False))
    tab.to_csv(S / "eclipse-secondary.csv", index=False)
