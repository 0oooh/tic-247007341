"""Check the linear clock, its harmonics and sensitivity to a quadratic term.

The clock fit is TESS-only. The source ZTF and auxiliary archive data are kept
out of the timing model. All eclipse counts refer to sampled windows.
"""

import os
import json
import numpy as np
import pandas as pd
from scipy.stats import t as student
from common import S, D, FIG
from eclipse247 import local, lightcurves

os.environ.setdefault("MPLCONFIGDIR", str(D / "mpl"))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def compare_aliases():
    """Use the same photometric aperture and sidebands at every phase."""
    a = lightcurves()
    model = pd.read_csv(S / "eclipse-model.csv").iloc[0]
    p, e, ph = model.period, model.epoch, model.secondary_phase
    rows = []
    for label, f in [
        ("primary", 0.0),
        ("secondary", ph),
        ("half", 0.5),
        ("half_plus_secondary", 0.5 + ph),
    ]:
        for x in local(a, p, e + p * f):
            mid = x[abs(x.hours) < 0.85]
            k = int(x.cycle.iloc[0])
            rows.append(
                dict(
                    window=label,
                    sector=int(x.sector.iloc[0]),
                    cycle=k,
                    parity=k % 2,
                    phase=f,
                    n=len(mid),
                    depth_pct=-mid.neighbor.mean(),
                )
            )
    tab = pd.DataFrame(rows)
    tab.to_csv(S / "alias-events.csv", index=False)
    byphase = tab.groupby("window").depth_pct.agg(["size", "mean", "median", "std"])
    print(byphase)
    # Within-sector comparisons avoid attributing changes of aperture dilution
    # to alternating minima. Sectors with a single parity give no contrast.
    contrast = []
    for tag in ("primary", "secondary"):
        b = tab[tab.window == tag]
        m = b.groupby(["sector", "parity"]).depth_pct.mean().unstack()
        for sec, r in m.dropna().iterrows():
            contrast.append(
                dict(
                    window=tag,
                    sector=sec,
                    even_pct=r[0],
                    odd_pct=r[1],
                    odd_minus_even_pct=r[1] - r[0],
                )
            )
    pd.DataFrame(contrast).to_csv(S / "parity.csv", index=False)
    return tab


def regress(x, y, d):
    X = np.vander(x, d + 1, increasing=True)
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    resid = y - X @ beta
    sse = resid @ resid
    n = len(x)
    se = np.sqrt(np.diag(np.linalg.inv(X.T @ X)) * sse / (n - X.shape[1]))
    return beta, resid, se, n * np.log(sse / n) + X.shape[1] * np.log(n)


def clock():
    # Use barycentric, uniform dynamical time for the curvature test.
    # Subtract a nominal straight line before fitting to retain precision.
    data = pd.read_csv(S / "period-events.csv")
    x = data.cycle_vsx.to_numpy(float)
    p0 = 7.787710
    t0 = 2459482.7914
    y = data.bjd_tdb_neighbor.to_numpy() - t0 - p0 * x
    lin, res, se, bic = regress(x, y, 1)
    q, err, qe, bic2 = regress(x, y, 2)
    n = len(x)
    pdata = dict(
        n=n,
        span_days=float(np.ptp(data.bjd_tdb_neighbor)),
        epoch_bjd_tdb=t0 + lin[0],
        period_days=p0 + lin[1],
        rms_linear_min=np.sqrt(np.mean(res**2)) * 1440,
        rms_quadratic_min=np.sqrt(np.mean(err**2)) * 1440,
        quadratic_days_per_cycle2=q[2],
        quadratic_se=qe[2],
        quadratic_95pct_interval=(
            q[2] + np.array([-1, 1]) * student.ppf(0.975, n - 3) * qe[2]
        ).tolist(),
        delta_bic_quadratic_minus_linear=bic2 - bic,
    )
    # Delete a whole sector per fit to expose sensitivity to correlated errors.
    trials = []
    for s in sorted(data.sector.unique()):
        keep = data.sector.to_numpy() != s
        q2, *_ = regress(x[keep], y[keep], 2)
        trials.append(dict(omitted_sector=int(s), q=q2[2]))
    pdata["sector_omissions"] = trials
    print(json.dumps(pdata, indent=2))
    (S / "clock.json").write_text(json.dumps(pdata, indent=2, allow_nan=False) + "\n")
    data["oc_bjd_min"] = 1440 * res
    data["quadratic_residual_min"] = 1440 * err
    data[
        [
            "sector",
            "cycle_vsx",
            "bjd_tdb_neighbor",
            "oc_bjd_min",
            "quadratic_residual_min",
        ]
    ].to_csv(S / "oc.csv", index=False)
    return data, q - np.r_[lin, 0.0], pdata


def figure(events, delta, stats, tab):
    colors = ["#007377", "#b6532a", "#465d9f"]
    ink = "#173147"
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.labelcolor": ink,
            "text.color": ink,
            "axes.edgecolor": "#91a3af",
            "xtick.color": ink,
            "ytick.color": ink,
        }
    )
    fig = plt.figure(figsize=(11, 7.35))
    fig.text(
        0.078,
        0.94,
        "TIC 247007341    /    Eclipse timing and period checks",
        fontsize=17,
        weight="bold",
    )
    fig.text(
        0.078,
        0.895,
        f"Min I (BJD TDB) = {stats['epoch_bjd_tdb']:.6f} + {stats['period_days']:.9f} E      ·      13 minima      ·      rms {stats['rms_linear_min']:.2f} min",
        fontsize=11,
    )
    for j, (ss, year) in enumerate([([18], 2019), ([42, 43], 2021), ([70, 71], 2023)]):
        ax = fig.add_axes([0.079 + 0.31 * j, 0.565, 0.273, 0.242])
        a = events[events.sector.isin(ss)]
        xs = a.cycle_vsx
        u = np.linspace(xs.min() - 0.5, xs.max() + 0.5, 50)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#dbe3e8", lw=0.8)
        ax.axhline(0, color=ink, lw=0.85)
        ax.plot(
            u,
            np.polynomial.polynomial.polyval(u, delta) * 1440,
            "--",
            lw=1.6,
            color=colors[j],
        )
        ax.scatter(xs, a.oc_bjd_min, c=colors[j], s=48, zorder=3, edgecolors="white")
        ax.set(xticks=range(xs.min(), xs.max() + 1), ylim=(-3, 3), xlabel="Cycle E")
        ax.set_title(
            f"{year}    /    S" + ", S".join(map(str, ss)),
            loc="left",
            fontsize=11,
            weight="bold",
            pad=9,
        )
        if j == 0:
            ax.set_ylabel("Observed − calculated (min)")
    fig.text(
        0.079,
        0.461,
        "Dashed segments show the quadratic fit relative to the linear clock. The panels omit gaps between seasons.",
        fontsize=9,
    )
    ax = fig.add_axes([0.079, 0.151, 0.894, 0.214])
    ax.set_title(
        "Depth at four orbital phases", fontsize=12, weight="bold", loc="left", pad=9
    )
    ax.axhline(0, color=ink, lw=0.85)
    ax.grid(axis="y", color="#dbe3e8", lw=0.8)
    for i, tag in enumerate(["primary", "secondary", "half", "half_plus_secondary"]):
        b = tab[tab.window == tag]
        for parity, offset, shape, c in [
            (0, -0.09, "o", colors[0]),
            (1, 0.09, "^", colors[1]),
        ]:
            v = b[b.parity == parity].depth_pct
            ax.scatter(
                i + offset + np.linspace(-0.05, 0.05, len(v)),
                v,
                s=31,
                marker=shape,
                color=c,
                edgecolors="white",
                linewidths=0.5,
                label=("Odd" if parity else "Even") + " cycles" if i == 0 else None,
                zorder=3,
            )
    ax.set(
        xlim=(-0.5, 3.5),
        ylim=(-0.8, 8.25),
        xticks=range(4),
        xticklabels=[
            "0.000   Primary",
            "0.382   Secondary",
            "0.500   Control",
            "0.882   Control",
        ],
        ylabel="Flux loss (%)",
    )
    ax.legend(loc="upper right", ncol=2, frameon=False)
    fig.text(
        0.079,
        0.062,
        "Each point is a sampled 102 min window. Aperture dilution varies by sector. Even and odd cycles test the double period.",
        fontsize=9,
    )
    fig.text(
        0.079,
        0.031,
        "A half-period repeat predicts similar dips at 0.500 and 0.882. The period and cycle indices are held fixed for this check.",
        fontsize=9,
    )
    fig.savefig(FIG / "timing.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    data, delta, stats = clock()
    tab = compare_aliases()
    figure(data, delta, stats, tab)
