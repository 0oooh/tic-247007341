"""Local products and conventions shared by the follow-up analysis."""

from pathlib import Path
import os
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
S = ROOT / "results"
FIG = ROOT / "figures"
D = Path(os.getenv("TIC247_CACHE", ROOT / ".cache"))
for directory in [S, FIG, D]:
    directory.mkdir(exist_ok=True, parents=True)


def sigma(x):
    return 1.4826 * np.nanmedian(np.abs(x - np.nanmedian(x)))


def wrap(t, p, t0):
    return (t - t0 + p / 2) % p - p / 2
