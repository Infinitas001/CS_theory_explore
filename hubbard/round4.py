"""Rebuild round 04 in a new directory. Run from the repository root."""

import argparse
import csv
import os
import subprocess
import sys
import tempfile
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from .ed import Hubbard
from .moment import bond, measure

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT / "rounds" / "04"


def tables(folder, nodes=96):
    static, dynamic = [], []

    def calculate(model, fill, t, sources):
        ensemble = model.ensemble(fill, t)
        grid = model.green_grid(*ensemble[1:], t, nodes)
        for source, form in sources.items():
            ids = {"lattice": model.name, "source": source, "U": model.u, "T": t, "fill": fill}
            data, nu, chi, gg = measure(model, form, t, ensemble, grid)
            static.append({**ids, **data})
            for index, (freq, exact, bare) in enumerate(zip(nu, chi, gg, strict=True)):
                dynamic.append(
                    dict(
                        **ids,
                        l=index,
                        nu=freq,
                        chi_even=exact,
                        bubble_even=bare,
                        delta_even=exact - bare,
                    )
                )

    # Same square grid as R3, augmented by U=0 and two different pair sources.
    for u in (0.0, 0.05, 0.1, 0.5, 1.0, 2.0, 4.0, 5.0, 6.0, 8.0, 12.0):
        h = Hubbard("square", u)
        for t in (0.125, 0.25, 0.5):
            for n in (0.65, 0.75, 0.85, 0.95, 1.0):
                calculate(h, n, t, {"d": h.source(), "s_ext": abs(h.source()), "bond": bond(h)})
        print(f"square U={u} ready", flush=True)
    for u in (0.0, 2.0, 4.0, 6.0, 8.0, 12.0):
        h = Hubbard("ring", u)
        for n in (0.75, 0.85, 1.0):
            calculate(h, n, 0.125, {"cos": h.source(), "bond": bond(h)})
        print(f"ring U={u} ready", flush=True)
    for u in (4.0, 12.0):
        h = Hubbard("prism", u)
        for n in (0.85, 1.0):
            calculate(h, n, 0.125, {"triangle": bond(h), "rung": bond(h, 0, 3)})
        print(f"prism U={u} ready", flush=True)

    write_table(folder / "moments.csv", static)
    write_table(folder / "frequencies.csv", dynamic)
    for label, value in (("matrix vs normal", "m1_matrix"), ("direct vs normal", "m1_direct")):
        print(label, max(abs(r[value] - r["m1_normal"]) for r in static))
    print("Eq.22", max(abs(r["eq22"]) for r in static))
    print(len(static), "source rows,", len(dynamic), "frequency rows")


def write_table(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        out.writeheader()
        for row in rows:
            out.writerow(
                {k: f"{v:.13g}" if isinstance(v, (float, np.floating)) else v for k, v in row.items()}
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nodes", type=int, choices=(96, 128), default=96)
    parser.add_argument("--plot", action="store_true", help="draw a new copy in the output directory")
    args = parser.parse_args()
    (ROOT / "runs").mkdir(exist_ok=True)
    dest = Path(tempfile.mkdtemp(prefix="round04-", dir=ROOT / "runs"))
    print("Output:", dest, flush=True)
    tables(dest, args.nodes)
    for module, filename, flags in (
        ("checks.spectral", "tail.csv", ["--csv"]),
        ("hubbard.experiment", "bond_bounds.csv", []),
    ):
        with (dest / filename).open("xb") as stream:
            subprocess.run([sys.executable, "-m", module, *flags], cwd=ROOT, stdout=stream, check=True)
    from checks.reproduce import compare_csv

    for table in sorted(dest.glob("*.csv")):
        print(table.name, compare_csv(REFERENCE / table.name, table))
    if args.plot:
        from .figure import plot

        plot(dest, dest / "round4_results.png")


if __name__ == "__main__":
    main()
