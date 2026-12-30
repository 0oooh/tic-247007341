"""Build VSX supporting plots from TESS pixels and independently resolved ZTF PSF photometry."""

import os
import json
from common import S, D, FIG

os.environ.setdefault("MPLCONFIGDIR", str(D / "mpl"))
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator, FormatStrFormatter
import numpy as np
import pandas as pd
from ephemeris import OUT, to_hjd
from eclipse247 import lightcurves, local
from common import wrap, sigma
from locate247 import load, gaia_pos

INK = "#182e42"
TEAL = "#006f74"
AMBER = "#ad4718"
GREY = "#54667b"
BG = "#e2e9ee"
mpl.rcParams.update(
    {
        "font.size": 10,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": GREY,
        "axes.titleweight": "bold",
        "axes.titlesize": 11,
        "xtick.color": INK,
        "ytick.color": INK,
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "dejavusans",
        "axes.linewidth": 0.75,
        "axes.formatter.useoffset": False,
        "savefig.facecolor": "white",
    }
)
fit = json.loads((S / "period.json").read_text())["hjd_utc_fit"]
P = round(fit["period_d"], 6)
E = round(fit["epoch"], 4)
SEC = float(pd.read_csv(S / "eclipse-model.csv").iloc[0].secondary_phase)
GID = 555115400002764


def field():
    z = pd.read_csv(D / "z341.csv")
    z = z[
        (z.catflags == 0) & (z.magerr > 0) & np.isfinite(z.mag + z.magerr + z.hjd)
    ].copy()
    z["time"] = wrap(z.hjd, P, E) * 24
    z["phase"] = z.time / (24 * P)
    out = (abs(z.time) > 2) & (abs(wrap(z.hjd, P, E + P * SEC)) * 24 > 2)
    z["dmag"] = z.mag - z.oid.map(z[out].groupby("oid").mag.median())
    g = z[z.oid == GID]
    base = g[out.loc[g.index]].mag
    core = g[abs(g.time) < 0.3]
    mid = z[abs(z.time) < 0.85]
    sampled = mid.assign(
        drop_pct=100 * (1 - 10 ** (-0.4 * mid.dmag)),
        night_mjd=np.floor(mid.mjd).astype(int),
    )
    sampled[["night_mjd", "filtercode", "time", "dmag", "drop_pct"]].sort_values(
        ["night_mjd", "time"]
    ).to_csv(OUT / "ztf-primary.csv", index=False)
    assert len(core) > 0
    info = dict(
        oid=GID,
        clean_g=len(g),
        baseline_n=len(base),
        baseline_med_g=base.median(),
        baseline_mad_scaled=sigma(base),
        min_light_n=len(core),
        min_light_mean_g=core.mag.mean(),
        min_light_g=core.mag.tolist(),
        min_light_err_g=core.magerr.tolist(),
        core_phase_max_hours=0.30,
        depth_g=core.mag.mean() - base.median(),
        ztf_core_n=len(mid),
        ztf_total=len(z),
        ztf_nights=int(sampled.night_mjd.nunique()),
        ztf_median_drop_pct=sampled.drop_pct.median(),
    )
    (OUT / "magnitudes.json").write_text(json.dumps(info, indent=2) + "\n")
    print(info)
    return z, g


def tpf():
    a = lightcurves()
    # Interpolate the slowly varying differential time conversion within each sector.
    for s, x in a.groupby("sector"):
        tt = np.linspace(x.t.min(), x.t.max(), 128)
        a.loc[x.index, "t"] = x.t + np.interp(x.t, tt, to_hjd(tt)[0] - tt)
    a["phase"] = wrap(a.t, P, E - 2457000) / P
    group = (a.t.diff() > 0.1).cumsum()
    base = a.neighbor.groupby(group).transform(
        lambda b: b.rolling(451, center=True, min_periods=120).median()
    )
    a["mag"] = -2.5 * np.log10(a.neighbor / base)
    bins = round(P * 96)
    tab = (
        a.groupby(np.floor(a.phase * bins))
        .agg(phase=("phase", "mean"), mag=("mag", "median"), n=("t", "size"))
        .query("n>=8")
    )
    tab.to_csv(OUT / "phase-bins.csv", index=False)
    return a, tab


def style(ax):
    ax.set_axisbelow(True)
    ax.tick_params(direction="in", which="both", right=True, top=True)
    ax.grid(axis="y", color=BG, lw=0.7)
    ax.grid(axis="x", color=BG, lw=0.4)


def title(fig, subtitle):
    fig.text(0.084, 0.948, "TIC 247007341", fontsize=18, weight="bold")
    fig.text(0.97, 0.95, subtitle, ha="right", fontsize=11, color=GREY)


def plot_phase(a, tab, g):
    fig = plt.figure(figsize=(10.8, 8.65))
    title(fig, "Eclipsing binary candidate   /   2MASS J02274447+2114537")
    fig.text(
        0.084,
        0.907,
        r"$\mathrm{Min\ I\ (HJD_{UTC})} = 2459482.7906 + 7.787710\,E$"
        + "      |      13 primary minima     ·     Timing rms 1.17 min",
        fontsize=11,
    )
    paths = [(0.092, 0.675, 0.874, 0.185), (0.092, 0.429, 0.874, 0.185)]
    for j, ((x, y, w, h), table, col, clr, lab, lims, ticks) in enumerate(
        zip(
            paths,
            [g, tab],
            ["mag", "mag"],
            [AMBER, TEAL],
            ["ZTF  $g$  (mag)", "TESS  Δmag"],
            [(15.212, 15.009), (0.092, -0.014)],
            [0.05, 0.02],
        )
    ):
        ax = fig.add_axes([x, y, w, h])
        style(ax)
        for shift in [0, 1]:
            ax.scatter(
                table.phase + shift,
                table[col],
                s=8 if j == 0 else 6,
                c=clr,
                lw=0,
                alpha=0.76,
            )
        ax.set(xlim=(-0.25, 1.25), ylim=lims, ylabel=lab)
        ax.xaxis.set_major_locator(MultipleLocator(0.125))
        ax.xaxis.set_minor_locator(MultipleLocator(0.025))
        ax.yaxis.set_major_locator(MultipleLocator(ticks))
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
        if j == 0:
            ax.set_title("A    Resolved ZTF photometry", loc="left", pad=7)
            ax.set_title(
                "475 points  ·  $g$ band  ·  field 555",
                loc="right",
                color=GREY,
                weight="regular",
                fontsize=9,
            )
            ax.tick_params(labelbottom=False)
        else:
            ax.set_title("B    TESS aperture on TIC 247007341", loc="left", pad=7)
            ax.set_title(
                "15 min medians  ·  sectors 18, 42, 43, 70, 71",
                loc="right",
                color=GREY,
                weight="regular",
                fontsize=9,
            )
            ax.set_xlabel("Orbital phase")
            ax.annotate(
                "Secondary",
                xy=(SEC, 0.009),
                xytext=(SEC + 0.067, 0.047),
                arrowprops=dict(arrowstyle="->", color=GREY),
                fontsize=9,
            )
    for j, (phase, low, high, step) in enumerate(
        [(0, 0.098, -0.012, 0.02), (SEC, 0.013, -0.006, 0.005)]
    ):
        ax = fig.add_axes([0.092 + j * 0.478, 0.122, 0.396, 0.187])
        style(ax)
        xs = pd.concat(local(a, P, E - 2457000 + phase * P))
        u = (
            xs.groupby(["cycle", np.floor(xs.hours * 4).rename("bin")])
            .neighbor.mean()
            .unstack(0)
        )
        m = -2.5 * np.log10(1 + u / 100)
        assert m.shape[1] == [13, 14][j]
        err = m.sem(axis=1)
        x = (m.index + 0.5) / 4
        ax.errorbar(
            x,
            m.mean(axis=1),
            yerr=err,
            fmt="o",
            color=TEAL,
            ms=3.3,
            elinewidth=0.9,
            capsize=1.6,
        )
        ax.axvline(0, color=GREY, ls=":", lw=0.8)
        ax.set(
            xlim=(-4, 4),
            ylim=(low, high),
            xlabel="Hours from eclipse centre",
            ylabel="TESS  Δmag",
        )
        ax.yaxis.set_major_locator(MultipleLocator(step))
        ax.set_title(
            ["C    Primary    ·    phase 0", "D    Secondary    ·    phase 0.382"][j],
            loc="left",
            pad=8,
        )
    fig.text(
        0.092,
        0.043,
        "TESS magnitudes are relative and diluted. B uses a 15 h running median. C and D use local linear baselines.",
        fontsize=9,
        color=GREY,
    )
    fig.text(
        0.092,
        0.022,
        "Bars show the standard error across eclipses in 15 min bins. ZTF field 555 uses catflags = 0. Fainter is down.",
        fontsize=9,
        color=GREY,
    )
    fig.savefig(FIG / "TIC247007341-phase.png", dpi=156)
    plt.close(fig)


def plot_source(z):
    fig = plt.figure(figsize=(10.8, 8.3))
    title(fig, "Source identification   /   Gaia DR3 87721378421788288")
    fig.text(
        0.084,
        0.905,
        "TIC 247007341 is in the pixel stamp of TIC 247007337. The flux loss follows the former in all five sectors.",
        fontsize=10,
    )
    t, f, _, sap, w = load(42)
    b = np.nanmedian(f, axis=0)
    avg = (
        pd.read_csv(S / "pixel-images.csv")
        .query("sector==42")
        .mean_drop_eps.values.reshape(11, 11)
    )
    coords = w.all_world2pix(gaia_pos(np.median(t)), 0)
    for j, (arr, caption) in enumerate(
        [(b, "A    Median TESS image"), (avg, "B    Flux lost during primary eclipse")]
    ):
        ax = fig.add_axes([0.08 + j * 0.455, 0.473, 0.395, 0.38])
        ax.imshow(
            arr,
            origin="lower",
            cmap="magma",
            interpolation="nearest",
            norm=mpl.colors.PowerNorm(0.42, vmin=0, vmax=arr.max()),
        )
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title(caption, loc="left", pad=9, fontsize=10)
        for row, col in zip(*np.where(sap)):
            for dy, dx in [(1, 0), (-1, 0), (0, 1), (0, -1)]:
                if not sap[row + dy, col + dx]:
                    ax.plot(
                        [col + 0.5 * (dx - dy), col + 0.5 * (dx + dy)],
                        [row + 0.5 * (dy + dx), row + 0.5 * (dy - dx)],
                        "w-",
                        lw=0.85,
                    )
        for k, ((x, y), clr, num) in enumerate(
            zip(coords, ["#67eff6", "#c2ff65"], ["337", "341"])
        ):
            ax.scatter([x], [y], s=108, fc="none", ec=clr, lw=1.35)
            ax.text(
                x + (1.1 if k else -1.05),
                y - 0.97,
                num,
                ha="center",
                color=clr,
                weight="bold",
                fontsize=10,
                bbox=dict(facecolor="#152030", edgecolor="none", alpha=0.88, pad=2),
            )
        w0 = gaia_pos(np.median(t))[1]
        for d, label in [
            ([0, 24 / 3600], "N"),
            ([24 / 3600 / np.cos(np.deg2rad(w0[1])), 0], "E"),
        ]:
            dp = w.all_world2pix([w0 + np.array(d)], 0)[0] - coords[1]
            start = np.array([1.43, 8.52])
            ax.annotate(
                "",
                xy=start + dp,
                xytext=start,
                arrowprops=dict(arrowstyle="->", color="white", lw=1.3),
            )
            ax.text(
                *(start + dp * 1.3),
                label,
                ha="center",
                va="center",
                color="white",
                fontsize=9,
            )
        scale = np.linalg.norm(
            w.all_world2pix([w0 + np.array([0, 30 / 3600])], 0)[0] - coords[1]
        )
        ax.plot([8.25, 8.25 + scale], [0.3, 0.3], "w-", lw=2)
        ax.text(8.25 + scale / 2, 0.57, "30″", ha="center", color="white", fontsize=9)
    fig.text(
        0.084,
        0.432,
        "Sector 42. Circles mark Gaia positions at the observing epoch. White outline shows the SPOC aperture for TIC 247007337.",
        fontsize=9,
        color=GREY,
    )
    fig.text(
        0.084,
        0.41,
        "Each panel has its own intensity scale. In B, the brightest pixel marks the largest flux deficit, averaged over two events.",
        fontsize=9,
        color=GREY,
    )
    ax = fig.add_axes([0.084, 0.119, 0.438, 0.216])
    style(ax)
    for filt, c, symbol in [
        ("zg", AMBER, "o"),
        ("zr", "#445caa", "^"),
        ("zi", TEAL, "s"),
    ]:
        sel = z[(z.filtercode == filt) & (abs(z.time) < 3.5)]
        ax.errorbar(
            sel.time,
            sel.dmag,
            yerr=sel.magerr,
            fmt=symbol,
            color=c,
            ms=4,
            capsize=1.5,
            elinewidth=0.8,
            label="ZTF " + filt[-1],
        )
    ax.set(
        xlim=(-3.5, 3.5),
        xlabel="Hours from primary minimum",
        ylabel="ZTF  Δmag",
        ylim=(0.19, -0.065),
    )
    ax.legend(
        frameon=False,
        ncol=3,
        fontsize=8,
        loc="lower center",
        columnspacing=0.9,
        handletextpad=0.25,
    )
    ax.set_title("C    Resolved primary eclipse", loc="left", pad=10)
    ax2 = fig.add_axes([0.595, 0.119, 0.375, 0.216])
    k = pd.read_csv(S / "pixel-localization.csv")
    ax2.set_title("D    Difference centroid offsets", loc="left", pad=10)
    ax2.scatter(
        k.centroid_to_target_arcsec,
        k.sector.astype(str),
        c=GREY,
        marker="x",
        s=50,
        label="to 337",
    )
    ax2.scatter(
        k.centroid_to_neighbor_arcsec,
        k.sector.astype(str),
        c=TEAL,
        s=36,
        label="to 341",
    )
    ax2.set(xlim=(-2, 52), xlabel="Angular offset (arcsec)", ylabel="Sector")
    ax2.invert_yaxis()
    ax2.legend(loc="center", framealpha=0.95, fontsize=9)
    style(ax2)
    fig.text(
        0.084,
        0.027,
        "C uses per-object out-of-eclipse medians and catalog errors. D uses signed image moments near the peak, without a PRF fit.",
        color=GREY,
        fontsize=9,
    )
    fig.savefig(FIG / "TIC247007341-source.png", dpi=156)
    plt.close(fig)


if __name__ == "__main__":
    z, g = field()
    a, tab = tpf()
    plot_phase(a, tab, g)
    plot_source(z)
