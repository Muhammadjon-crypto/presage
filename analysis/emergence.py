"""
Stochastic emergence layer.

The deterministic chain in src/ handles the spread of a resistance allele once
it exists. It cannot handle the appearance of one, because a replicator keeps an
infinitesimal amount of every genotype alive at all times and so has no waiting
phase. That matters here: the whole hypermutator argument is about how long you
wait for the first successful mutant, and running it through the deterministic
model alone makes the effect look negligible (about five months), which is wrong.

So: first establishment is treated as a rare event. Successful mutants appear at
rate N * mu_eff * 2s, where 2s is Haldane's establishment probability for a
beneficial mutant, and the waiting time is the point where cumulative hazard
reaches one.

The effective reservoir size N is not measurable, so it is calibrated on the one
emergence we actually watched happen: TR34/L98H, first detected in the
Netherlands in 1998.

Usage:  python3 emergence.py ../scen_azole-like.csv
"""
import sys
import numpy as np
import pandas as pd

MU0 = 2.78e-10      # Bottery 2024, per spore per generation
K_MUT = 4.6         # msh6-G233A multiplier, median of the 1.3-5.1 range
GENS_PER_YEAR = 12
HILL = 2.0
TR34_MULT = 15.85   # calibrated: tandem repeat formation against base substitution
OBSERVED_TR34_YEAR = 1998


def azole_level(t):
    yr = np.array([1970, 1980, 1990, 2000, 2010, 2024, 2100])
    lv = np.array([0.0, 0.05, 0.35, 0.80, 1.00, 1.00, 1.00])
    return np.interp(t, yr, lv)


def dhodh_level(t, scenario):
    if scenario == "none":
        yr, lv = np.array([2020, 2100]), np.array([0.0, 0.0])
    elif scenario == "slow":
        yr = np.array([2020, 2026, 2035, 2050, 2100])
        lv = np.array([0.0, 0.0, 0.25, 0.35, 0.35])
    else:
        yr = np.array([2020, 2026, 2035, 2045, 2100])
        lv = np.array([0.0, 0.05, 0.55, 1.00, 1.00])
    return np.interp(t, yr, lv)


def survival(exposure, mic):
    exposure = np.asarray(exposure, dtype=float)
    return np.where(exposure <= 0, 1.0, 1.0 / (1.0 + (exposure / mic) ** HILL))


def hazard(exposure, mic_wt, mic_mut, mu_mult, n_eff, msh6_frac):
    """Rate of producing mutants that go on to establish, per generation."""
    s = survival(exposure, mic_mut) / np.maximum(survival(exposure, mic_wt), 1e-300) - 1.0
    s = np.clip(s, 0.0, None)
    mu_eff = MU0 * mu_mult * (msh6_frac * K_MUT + (1.0 - msh6_frac))
    return n_eff * mu_eff * 2.0 * s


def first_establishment(years, haz):
    """Year at which one establishment is expected. None if it never gets there."""
    cumulative = np.cumsum(haz) / GENS_PER_YEAR
    if cumulative[-1] < 1.0:
        return None
    k = int(np.argmax(cumulative >= 1.0))
    if k == 0:
        return years[0]
    f = (1.0 - cumulative[k - 1]) / (cumulative[k] - cumulative[k - 1])
    return years[k - 1] + f * (years[k] - years[k - 1])


def calibrate_reservoir(years, msh6_frac):
    """Pin N on the TR34 emergence we observed, then reuse it for the forecast."""
    exposure = azole_level(years)
    best = None
    for log_n in np.arange(4.0, 20.0, 0.02):
        t = first_establishment(years, hazard(exposure, 1.0, 16.0, TR34_MULT, 10 ** log_n, msh6_frac))
        if t is None:
            continue
        if best is None or abs(t - OBSERVED_TR34_YEAR) < abs(best[1] - OBSERVED_TR34_YEAR):
            best = (10 ** log_n, t, log_n)
    return best


def main(path):
    d = pd.read_csv(path)
    years = d.year.values
    msh6_frac = d[[c for c in d.columns if c.startswith("g") and "+msh6" in c]].sum(axis=1).values

    n_eff, t_fit, log_n = calibrate_reservoir(years, msh6_frac)
    print(f"reservoir calibrated: N = 1e{log_n:.2f}")
    print(f"  predicts first TR34/L98H establishment {t_fit:.1f}, observed {OBSERVED_TR34_YEAR}\n")

    print("first establishment of DHODH resistance (olorofim):")
    for scenario in ("none", "slow", "azole-like"):
        exposure = dhodh_level(years, scenario)
        t_on = first_establishment(years, hazard(exposure, 1.0, 32.0, 1.0, n_eff, msh6_frac))
        t_off = first_establishment(years, hazard(exposure, 1.0, 32.0, 1.0, n_eff, np.zeros_like(msh6_frac)))
        fmt = lambda t: "after 2100" if t is None else f"{t:.1f}"
        print(f"  {scenario:11s} as the reservoir stands: {fmt(t_on):>11s}"
              f"   without the hypermutator background: {fmt(t_off):>11s}")

    print("\nsensitivity, azole-like deployment:")
    exposure = dhodh_level(years, "azole-like")
    for d_log in (-1.0, -0.5, 0.0, 0.5, 1.0):
        t = first_establishment(years, hazard(exposure, 1.0, 32.0, 1.0, 10 ** (log_n + d_log), msh6_frac))
        print(f"  N = 1e{log_n + d_log:.2f}  ->  {'after 2100' if t is None else f'{t:.1f}'}")
    for mm in (0.3, 1.0, 3.0, TR34_MULT):
        t = first_establishment(years, hazard(exposure, 1.0, 32.0, mm, n_eff, msh6_frac))
        tag = "  (as accessible as a tandem repeat)" if mm == TR34_MULT else ""
        print(f"  mutation accessibility x{mm:<5.2f} ->  {'after 2100' if t is None else f'{t:.1f}'}{tag}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "../scen_azole-like.csv")
