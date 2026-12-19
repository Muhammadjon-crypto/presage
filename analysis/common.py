"""Shared helpers for driving the PRESAGE model from Python.

The model is a C++ binary. Everything here shells out to it rather than
reimplementing the dynamics, so the analysis and the paper cannot drift apart.
Build it first with `make`.
"""
import csv, os, subprocess
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / "afp"

# Danish national surveillance 2018-2023 (Risum 2022; Astvad 2026).
DK_TARGETS = dict(clinical=0.055, tr34_share=0.59, noncyp_share=0.197)

# Free parameters, in the order used throughout. Rates and shares are fitted in
# log10 because they range over orders of magnitude.
PARAM_NAMES = ["w_tr34", "mu_tr34", "mu_tr46", "mu_g54", "phi", "mig", "mu_m172", "hill", "mu_noncyp"]
LOG_MASK    = [False,     True,      True,      True,     True,  True,  True,      False,  True]
BOUNDS      = [(0.90, 1.10), (-4, 2), (-5, 2), (-5, 3), (-3.3, -0.5), (-2.6, -0.1), (-5, 3), (0.5, 3.8), (-4, 3)]


def unpack(z):
    """Transform a vector from search space to model units."""
    return [10 ** v if lg else v for v, lg in zip(z, LOG_MASK)]


def _env(hill):
    return {**os.environ, "AFP_HILL": f"{hill:.6g}"}


def score_nl(z, workdir=None):
    """Objective against the Dutch trajectory and allele composition."""
    w, mu34, mu46, mu54, phi, mig, m172, hill, ncy = unpack(z)
    wd = Path(workdir or ROOT)
    args = [f"{x:.10g}" for x in (w, mu34, mu46, mu54, phi, mig, m172, ncy)]
    r = subprocess.run([str(wd / "afp"), "score", *args], cwd=wd,
                       capture_output=True, text=True, env=_env(hill))
    try:
        return float(r.stdout.strip().split()[-1])
    except (IndexError, ValueError):
        return 1e6


def run_scenario(z, which="none", workdir=None, out="run.csv"):
    """Run one scenario and return {year: row}. `which` is none|slow|azole-like."""
    w, mu34, mu46, mu54, phi, mig, m172, hill, ncy = unpack(z)
    wd = Path(workdir or ROOT)
    args = [f"{w:.10g}", f"{mu34:.10g}", f"{phi:.10g}", f"{mig:.10g}", "4.6",
            f"{mu46:.10g}", f"{mu54:.10g}", f"{m172:.10g}", f"{ncy:.10g}"]
    subprocess.run([str(wd / "afp"), "scenario", which, out, *args], cwd=wd,
                   capture_output=True, text=True, env=_env(hill))
    with open(wd / out) as f:
        return {int(float(x["year"])): x for x in csv.DictReader(f)}


def window_mean(series, key, y0, y1):
    return sum(float(series[y][key]) for y in range(y0, y1 + 1)) / (y1 - y0 + 1)


def score_dk(z, workdir_dk, weights=(3.0, 1.5, 1.5)):
    """Objective against Danish surveillance. Log-space squared error, as for NL."""
    s = run_scenario(z, "none", workdir=workdir_dk, out="dk.csv")
    sq = lambda pred, obs: (np.log10(max(pred, 1e-9)) - np.log10(obs)) ** 2
    return (weights[0] * sq(window_mean(s, "mixed_resistant", 2018, 2023), DK_TARGETS["clinical"])
            + weights[1] * sq(window_mean(s, "tr34_share", 2018, 2023), DK_TARGETS["tr34_share"])
            + weights[2] * sq(window_mean(s, "noncyp_share", 2018, 2023), DK_TARGETS["noncyp_share"]))


def score_joint(z, workdir_dk):
    """Two-country objective. Denmark is skipped when the Dutch fit is hopeless,
    purely to save time during optimisation."""
    s = score_nl(z)
    if s > 25:
        return s
    return s + score_dk(z, workdir_dk)


def crossing_year(z, which, threshold=0.05, workdir=None):
    """First year the DHODH-resistant share reaches `threshold`, or None."""
    s = run_scenario(z, which, workdir=workdir, out=f"cross_{which}.csv")
    for y in range(2026, 2101):
        if float(s[y]["dhodh_mut"]) >= threshold:
            return y
    return None


def danish_workdir(root=None):
    """A sibling run directory whose config/deployment.csv is the Danish schedule.

    The binary reads config/deployment.csv relative to its working directory, so
    running a second country means a second directory, not a second flag.
    """
    import shutil
    root = Path(root or ROOT)
    d = root / "run_dk"
    (d / "config").mkdir(parents=True, exist_ok=True)
    for f in (root / "config").glob("*.csv"):
        shutil.copy(f, d / "config" / f.name)
    shutil.copy(root / "config" / "deployment_dk.csv", d / "config" / "deployment.csv")
    shutil.copy(root / "afp", d / "afp")
    os.chmod(d / "afp", 0o755)
    return d
