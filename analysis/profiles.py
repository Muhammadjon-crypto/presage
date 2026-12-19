"""Profile likelihood, and the test of whether the intervals mean anything.

A profile fixes one parameter and re-optimises the rest. It does NOT normally
re-optimise the quantities set by hand, of which the Hill coefficient is one.
This script runs the migration profile both ways to show that the omission is
not harmless.

    python analysis/profiles.py   -> results/migration_profile.csv
"""
import numpy as np
from scipy.optimize import differential_evolution
from common import ROOT, score_nl

# every parameter except migration (index 5), which the profile fixes
FREE = [0, 1, 2, 3, 4, 6, 8]
SUB_BOUNDS = [(0.90, 1.10), (-4, 2), (-5, 2), (-5, 3), (-3.3, -0.5), (-5, 3), (-4, 3)]


def profile_point(log_mig, free_hill, seed=3):
    bounds = SUB_BOUNDS + ([(0.5, 3.8)] if free_hill else [])

    def obj(v):
        z = np.empty(9)
        for slot, val in zip(FREE, v[:7]):
            z[slot] = val
        z[5] = log_mig
        z[7] = v[7] if free_hill else 2.0
        return score_nl(z)

    return differential_evolution(obj, bounds, seed=seed, maxiter=26, popsize=12,
                                  tol=1e-7, polish=True, init="sobol").fun


def main():
    grid = np.round(np.arange(-1.9, -0.25, 0.235), 3)
    fixed = np.array([profile_point(g, False) for g in grid])
    free = np.array([profile_point(g, True) for g in grid])
    fixed -= fixed.min()
    free -= free.min()

    np.savetxt(ROOT / "results" / "migration_profile.csv",
               np.column_stack([10 ** grid, fixed, free]), delimiter=",",
               header="migration,delta_score_hill_fixed_at_2,delta_score_hill_free", comments="")

    inside = lambda s: (10 ** grid[s <= 2].min(), 10 ** grid[s <= 2].max())
    lo_f, hi_f = inside(fixed)
    lo_r, hi_r = inside(free)
    print(f"Hill fixed at 2 : migration within dScore<=2 spans {lo_f:.4f} to {hi_f:.4f}")
    print(f"Hill free       : migration within dScore<=2 spans {lo_r:.4f} to {hi_r:.4f}")
    if lo_r <= 10 ** grid.min() + 1e-12 or hi_r >= 10 ** grid.max() - 1e-12:
        print("  -> the free-Hill profile runs to the edge of the scanned range.")
        print("     By our own criterion that is an absence of information, not an interval.")


if __name__ == "__main__":
    main()
