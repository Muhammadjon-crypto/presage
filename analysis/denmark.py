"""The cross-country test.

Transfers the Dutch-fitted parameters to Denmark unchanged, then locates the
failure by scaling the Dutch spray schedule uniformly.

    python analysis/denmark.py   -> results/intensity_scan.csv
"""
import shutil
import numpy as np
from common import ROOT, danish_workdir, run_scenario, window_mean


def intensity_scan(z, scales):
    """Predicted Danish-window resistance under the Dutch schedule scaled by each factor."""
    scan_dir = ROOT / "run_scan"
    (scan_dir / "config").mkdir(parents=True, exist_ok=True)
    for f in (ROOT / "config").glob("*.csv"):
        shutil.copy(f, scan_dir / "config" / f.name)
    shutil.copy(ROOT / "afp", scan_dir / "afp")
    (scan_dir / "afp").chmod(0o755)

    lines = [l for l in open(ROOT / "config" / "deployment.csv")
             if l.strip() and not l.startswith("#")]
    header, rows = lines[0], [[float(x) for x in l.split(",")] for l in lines[1:]]

    out = []
    for s in scales:
        with open(scan_dir / "config" / "deployment.csv", "w") as f:
            f.write(header)
            for r in rows:
                f.write(f"{r[0]:.0f}," + ",".join(f"{v * s:.5f}" for v in r[1:]) + "\n")
        ser = run_scenario(z, "none", workdir=scan_dir, out="scan.csv")
        out.append(window_mean(ser, "mixed_resistant", 2018, 2023))
    return np.array(out)


def main():
    z = np.load(ROOT / "results" / "fit_nlonly.npy")
    dk = danish_workdir()
    s = run_scenario(z, "none", workdir=dk, out="frozen.csv")
    print("Frozen transfer, Dutch parameters unchanged:")
    print(f"  clinical   {window_mean(s,'mixed_resistant',2018,2023):.3%}  observed 5.4-6.1%")
    print(f"  TR34 share {window_mean(s,'tr34_share',2018,2023):.3f}      observed 0.59")

    scales = np.round(np.arange(0.28, 1.03, 0.03), 3)
    scan = intensity_scan(z, scales)
    np.savetxt(ROOT / "results" / "intensity_scan.csv",
               np.column_stack([scales, scan]), delimiter=",",
               header="scale_of_dutch,predicted_resistance", comments="")
    print("\nIntensity scan (Denmark's measured intensity is 0.435 x Dutch):")
    for a, b in zip(scales, scan):
        if a in (0.40, 0.43, 0.46, 0.52, 0.70, 1.0):
            print(f"  {a:.2f}x -> {b:7.4%}")


if __name__ == "__main__":
    main()
