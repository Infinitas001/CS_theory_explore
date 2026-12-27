"""Run the original scripts off-tree, and compare with the published tables."""

import argparse
import csv
import math
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

from .archive import ROOT, ROUNDS, SCRIPTS, verify


def compare_csv(reference, result, exact=False):
    if reference.read_bytes() == result.read_bytes():
        return "byte-identical"
    if exact:
        raise ValueError(f"{result}: not byte-identical")
    with (
        reference.open(encoding="utf-8", newline="") as a,
        result.open(encoding="utf-8", newline="") as b,
    ):
        left, right = csv.reader(a), csv.reader(b)
        header = next(left)
        if header != next(right):
            raise ValueError(f"{result}: different columns")
        for i, (x, y) in enumerate(zip(left, right, strict=True), 2):
            for name, stored, new in zip(header, x, y, strict=True):
                if stored == new:
                    continue
                if name not in {"grid", "source", "lattice", "l", "nx", "ny"} and not name.startswith(
                    ("change", "sym_change")
                ):
                    a0, a1 = float(stored), float(new)
                    if math.isnan(a0) and math.isnan(a1):
                        continue
                    if math.isclose(a0, a1, rel_tol=1e-7, abs_tol=1e-8):
                        continue
                raise ValueError(f"{result}:{i} {name}: expected {stored}, got {new}")
    return "matches within tolerance"


def check_log(number, log):
    """Cover key results outside the five CSVs as well as the scripts' asserts."""
    lines = log.splitlines()

    def row(prefix):
        (match,) = (s for s in lines if s.startswith(prefix))
        return match.replace("[", " ").replace("]", " ").split()

    if number == "01":
        bare = row("96 0.04 1.7 ")
        dressed = row("96 32 0.04 1.7 ")
        results = [float(bare[4]), float(dressed[4]), float(dressed[7])]
        targets = [1.2670178, 0.6097757, 0.2861431]
        row("accepted, max errors 3168 ")
    elif number == "02":
        results = []
        targets = [12.631966, 69.896730, 55.194316, 21.111089]
        for layout, channel in zip(
            ("shared", "slow_b", "slow_ap", "slow_a"), ("s+-", "s+-", "d1", "d2")
        ):
            fields = row(f"256 {layout} ")
            if fields[-1] != channel:
                raise ValueError(f"{layout}: unexpected symmetry {fields[-1]}")
            results.append(float(fields[-2]))
        row("exact Schur intervals 190 ")
        certs = [line.split() for line in lines if line.startswith("tail certificate ")]
        if len(certs) != 12 or any(min(map(float, r[-2:])) <= 0 for r in certs):
            raise ValueError("Missing or invalid rational certificates")
    else:
        results = [float(row("pair identity max residual ")[-1])]
        targets = [0]
        for mode in (2, 1):
            row(f"four 512 {mode} ")
    if not all(
        math.isclose(x, y, abs_tol=1e-7, rel_tol=1e-6) for x, y in zip(results, targets, strict=True)
    ):
        raise ValueError(f"Round {number}: {results} vs {targets}")


def run(number, output, plots, exact):
    folder = ROUNDS / number
    dest = output / number
    dest.mkdir()
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MPLCONFIGDIR=str(dest / ".mpl"),
        XDG_CACHE_HOME=str(dest / ".cache"),
        PYTHONIOENCODING="utf-8",
    )
    env.pop("PYTHONOPTIMIZE", None)

    def launch(log, *args):
        command = [sys.executable, "-u", str(folder / SCRIPTS[number]), *args]
        print(f"{number} {log} …", flush=True)
        start = time.monotonic()
        with (dest / log).open("wb") as file:
            result = subprocess.run(
                command, cwd=dest, env=env, stdout=file, check=False, stderr=subprocess.STDOUT
            )
        report = (dest / log).read_text(encoding="utf-8")
        if result.returncode:
            print(report[-1600:], file=sys.stderr)
            result.check_returncode()
        print(f"{number} {log} finished in {time.monotonic() - start:.1f} s", flush=True)
        return report

    def tables():
        for ref in sorted(folder.glob("*.csv")):
            print(ref.name, compare_csv(ref, dest / ref.name, exact), flush=True)

    report = launch("run.log", *([] if number == "01" else ["--full"]))
    check_log(number, report)
    tables()
    if plots:
        report = launch("plot.log", "--plot")
        if "Glyph " in report and "missing from font" in report:
            raise RuntimeError("Install a CJK font first. See verification/README.md")
        (ref,) = folder.glob("*.png")
        png = (dest / ref.name).read_bytes()
        if not png.startswith(b"\x89PNG\r\n\x1a\n") or len(png) < 10000:
            raise ValueError(f"{ref.name}: invalid PNG")
        print(ref.name, "byte-identical" if png == ref.read_bytes() else "rendered, check fonts")
        if number == "02":  # R2 redraw also recomputes the transfer table.
            tables()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--round", choices=SCRIPTS, help="default: all three")
    parser.add_argument("--plots", action="store_true", help="also rebuild figures")
    parser.add_argument("--exact", action="store_true", help="require CSV byte identity")
    args = parser.parse_args()
    verify()
    parent = ROOT / "runs"
    parent.mkdir(exist_ok=True)
    output = Path(tempfile.mkdtemp(prefix="replay-", dir=parent))
    print("Output:", output, flush=True)
    for number in [args.round] if args.round else SCRIPTS:
        run(number, output, args.plots, args.exact)
    verify()
    print("Completed. Imported files unchanged.")


if __name__ == "__main__":
    main()
