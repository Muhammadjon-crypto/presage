"""Calibrate the model: Netherlands alone, then both countries jointly.

    python analysis/fit.py nl      -> results/fit_nlonly.npy
    python analysis/fit.py joint   -> results/fit_joint.npy

Differential evolution, not a grid. Grid search produced artifacts here: a
narrowed grid that no longer contained the previous optimum returned a worse
score at a different best point. Nelder-Mead failed at profile edges.
"""
import sys
import numpy as np
from scipy.optimize import differential_evolution
from common import BOUNDS, PARAM_NAMES, ROOT, danish_workdir, score_joint, score_nl, unpack


def main(mode="joint", seed=13):
    if mode == "joint":
        dk = danish_workdir()
        obj = lambda z: score_joint(z, dk)
        out = "fit_joint.npy"
    else:
        obj = score_nl
        out = "fit_nlonly.npy"

    r = differential_evolution(obj, BOUNDS, seed=seed, maxiter=80, popsize=18,
                               tol=1e-8, polish=True, init="sobol")
    (ROOT / "results").mkdir(exist_ok=True)
    np.save(ROOT / "results" / out, r.x)
    print(f"{mode} fit: score {r.fun:.4f}")
    for n, v in zip(PARAM_NAMES, unpack(r.x)):
        print(f"  {n:<10} {v:.5g}")
    return r


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "joint")
