"""Forecast under parameter uncertainty.

Sampling note. An earlier version drew each parameter independently from its
marginal interval. That is invalid when parameters trade off, and here they do:
a Sobol sample of 14,000 points across the (already narrowed) box found not one
point within dScore<=2 of the optimum. The acceptable region is a thin
correlated ridge. This samples along it with Metropolis MCMC instead.

    python analysis/ensemble.py   -> results/ensemble.npy, results/forecast.csv
"""
import csv
import numpy as np
from common import ROOT, crossing_year, danish_workdir, score_joint

STEP = np.array([0.004, 0.12, 0.12, 0.15, 0.035, 0.045, 0.15, 0.040, 0.12])
HARD = {0: (0.85, 1.15), 7: (0.3, 4.2)}      # keep the walk physically sensible


def chain(z0, dk, n=5200, seed=21):
    rng = np.random.default_rng(seed)
    z = np.array(z0, dtype=float)
    s = score_joint(z, dk)
    step = STEP.copy()
    out, accepted = [], 0
    for i in range(n):
        zp = z + rng.normal(0, 1, len(z)) * step
        if any(not (lo <= zp[k] <= hi) for k, (lo, hi) in HARD.items()):
            sp = 1e6
        else:
            sp = score_joint(zp, dk)
        if sp < s or rng.random() < np.exp(-(sp - s)):
            z, s, accepted = zp, sp, accepted + 1
        out.append((s, *z))
        if (i + 1) % 1300 == 0:                      # light adaptation, burn-in only
            rate = accepted / (i + 1)
            step *= 1.15 if rate > 0.35 else (0.87 if rate < 0.18 else 1.0)
    return np.array(out), accepted / n


def main(n_sets=60, burn=1500, seed=21):
    z0 = np.load(ROOT / "results" / "fit_joint.npy")
    dk = danish_workdir()
    c, rate = chain(z0, dk, seed=seed)
    best = c[:, 0].min()
    keep = c[burn:][c[burn:, 0] <= best + 2]
    print(f"acceptance {rate:.2f}; best {best:.3f}; {len(keep)} sets within dScore<=2")

    rng = np.random.default_rng(seed)
    E = keep[rng.choice(len(keep), size=min(n_sets, len(keep)), replace=False), 1:]
    np.save(ROOT / "results" / "ensemble.npy", E)

    rows = []
    for which in ("none", "slow", "azole-like"):
        yrs = [crossing_year(z, which) for z in E]
        hit = [y for y in yrs if y]
        rows.append((which, len(hit), len(E),
                     min(hit) if hit else "", max(hit) if hit else "",
                     int(np.median(hit)) if hit else ""))
        print(f"  {which:<12} {len(hit)}/{len(E)}" +
              (f"  {min(hit)}-{max(hit)}, median {int(np.median(hit))}" if hit else "  never"))

    with open(ROOT / "results" / "forecast.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["scenario", "sets_crossing", "sets_total", "earliest", "latest", "median"])
        w.writerows(rows)


if __name__ == "__main__":
    main()
