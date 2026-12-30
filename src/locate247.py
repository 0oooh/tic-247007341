"""TIC 247007337. Localize primary minima on the 2-minute TESS pixel data.

Coordinates are zero-based within the TPF. Positive drops are deficits in electrons
per second. The 1-pixel-radius aperture depths include blended flux and are not
intrinsic eclipse depths. A signed difference centroid is not a PRF fit.
"""

import csv

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS


from common import S as OUT, D, ROOT

TIC = 247007337
EPOCH, PERIOD, HOURS = 2856.6005851718296, 7.787788319842725, 1.901258


with (ROOT / "inputs/products.csv").open() as fh:
    FILES = {
        int(v["name"].split("-")[1][1:]): v["name"]
        for v in csv.DictReader(fh)
        if v["name"].endswith("_tp.fits")
    }


def path(name):
    return D / name


def load(s):
    with fits.open(path(FILES[s])) as hd:
        if hd[0].header["SECTOR"] != s or hd[0].header["TICID"] != TIC:
            raise ValueError(s)
        d = hd[1].data
        w = WCS(hd[2].header)
        sap = (hd[2].data & 2) != 0
        ok = (d["QUALITY"] == 0) & np.isfinite(
            d["TIME"] + d["POS_CORR1"] + d["POS_CORR2"]
        )
        ok &= np.isfinite(d["FLUX"][:, sap]).all(axis=1)
        t = d["TIME"][ok]
        f = d["FLUX"][ok].astype(float)
        p = np.column_stack([d[k][ok] for k in ("POS_CORR1", "POS_CORR2")]).astype(
            float
        )
    return t, f, p, sap, w


def measure(t, f, p, mid, pointing=True):
    # Local linear baseline and cadence-level spacecraft pointing, common design for every pixel.
    dt = (t - mid) * 24.0
    inside = np.abs(dt) < 0.46 * HOURS
    side = (np.abs(dt) > 0.75 * HOURS) & (np.abs(dt) < 2.0 * HOURS)
    if min(inside.sum(), (side & (dt > 0)).sum(), (side & (dt < 0)).sum()) < 25:
        return None
    k = inside | side
    x = np.column_stack([np.ones(k.sum()), dt[k], -inside[k].astype(float)])
    if pointing:
        x = np.column_stack([x, p[k] - p[k].mean(axis=0)])
    fit = np.linalg.pinv(x)
    baseline, delta = np.einsum("ij,jab->iab", fit[[0, 2]], f[k])
    return baseline, delta, int(inside.sum())


def gaia_pos(t):
    # Gaia DR3 I/355/gaiadr3 epoch 2016.0 from VizieR. pmRA includes cos(dec).
    # Target and nearby TIC 247007341. Ignore parallax (<0.04") and perspective.
    years = (t + 2457000 - 2451545) / 365.25 + 2000 - 2016
    rd = np.array([[36.92929448600, 21.26027438714], [36.93534893787, 21.24821646498]])
    pm = np.array([[-51.814, -263.167], [4.892, -6.211]])
    pm[:, 0] /= np.cos(np.radians(rd[:, 1]))
    return rd + years * pm / 3.6e6


def inspect(s):
    t, f, p, sap, w = load(s)
    sky = gaia_pos(np.median(t))
    target, other = w.all_world2pix(sky, 0)
    y, x = np.indices(sap.shape)

    def radius(xy):
        return np.hypot(x - xy[0], y - xy[1])

    masks = {
        "target": radius(target) < 1.0,
        "neighbor": radius(other) < 1.0,
        "sap": sap,
    }
    rows, images = [], []
    for k in range(
        int(np.floor((t.min() - EPOCH) / PERIOD)),
        int(np.ceil((t.max() - EPOCH) / PERIOD)) + 1,
    ):
        mid = EPOCH + PERIOD * k
        r = measure(t, f, p, mid)
        if r is None:
            continue
        base, diff, n = r
        images.append(diff)
        row = dict(sector=s, cycle=k, btjd=mid, n=n)
        for tag, image in [
            ("", diff),
            ("unadjusted_", measure(t, f, p, mid, False)[1]),
        ]:
            xy = np.array(np.unravel_index(np.nanargmax(image), image.shape))[::-1]
            row[tag + "peak_to_target_px"] = np.linalg.norm(xy - target)
            row[tag + "peak_to_neighbor_px"] = np.linalg.norm(xy - other)
        for label, mask in masks.items():
            row[label + "_pixels"] = int(mask.sum())
            row[label + "_baseline_eps"] = base[mask].sum()
            row[label + "_drop_eps"] = diff[mask].sum()
            row[label + "_ppm"] = 1e6 * diff[mask].sum() / base[mask].sum()
        rows.append(row)
    avg = np.mean(images, axis=0)
    # Max of entire stamp. Signed first moments within 1.8 px around the peak.
    # Descriptive offsets only, biased by the finite mask, spacecraft motion and PRF.
    peak = np.array(np.unravel_index(np.nanargmax(avg), avg.shape))[::-1]
    around = radius(peak) < 1.8
    center = np.array([np.average(v[around], weights=avg[around]) for v in (x, y)])
    ra, dec = w.all_pix2world([center], 0)[0]
    dist = np.hypot((ra - sky[:, 0]) * np.cos(np.radians(dec)), dec - sky[:, 1]) * 3600
    summary = dict(
        sector=s,
        events=len(rows),
        target_x=target[0],
        target_y=target[1],
        neighbor_x=other[0],
        neighbor_y=other[1],
        peak_x=peak[0],
        peak_y=peak[1],
        peak_to_target_px=np.linalg.norm(peak - target),
        peak_to_neighbor_px=np.linalg.norm(peak - other),
        centroid_x=center[0],
        centroid_y=center[1],
        centroid_ra_deg=ra,
        centroid_dec_deg=dec,
        centroid_to_target_arcsec=dist[0],
        centroid_to_neighbor_arcsec=dist[1],
    )
    for label in masks:
        summary[label + "_mean_drop_eps"] = np.mean(
            [r[label + "_drop_eps"] for r in rows]
        )
    pixels = [
        dict(sector=s, x=j, y=i, in_sap=int(sap[i, j]), mean_drop_eps=avg[i, j])
        for i, j in np.ndindex(sap.shape)
    ]
    print(
        s,
        len(rows),
        "peak",
        peak,
        "target and neighbor distances (arcsec)",
        dist.round(2),
        "drops [target, neighbor, SAP] (e-/s)",
        [round(summary[label + "_mean_drop_eps"], 2) for label in masks],
    )
    return rows, [summary], pixels


if __name__ == "__main__":
    results = [inspect(s) for s in sorted(FILES)]
    for label, batches in zip(("events", "localization", "images"), zip(*results)):
        with (OUT / ("pixel-" + label + ".csv")).open("w", newline="") as out:
            writer = csv.DictWriter(
                out, fieldnames=batches[0][0].keys(), lineterminator="\n"
            )
            writer.writeheader()
            for batch in batches:
                writer.writerows(batch)
