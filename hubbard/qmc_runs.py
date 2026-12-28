"""Generate reproducible per-chain blocks and one-body inputs for the 2D check."""

import argparse
import csv
import os
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from .dqmc import DQMC, OBS, compiled, update_python
from .r5_common import ROOT

BINS = 20
LENGTH = 200
WARM = 1000
FREQ = 2
SEEDS = 8


def cases():
    for size in (2, 4, 6, 8):
        for slices in (40,) if size == 2 else (40, 64, 80):
            yield size, 7.2, 0.25, slices
    for u in (7.0, 7.4):
        for t in (0.23, 0.27):
            yield 6, u, t, 64


def design():
    """Distinct seeds for all chains, including the U,T sensitivity grid."""
    for row, (size, u, t, slices) in enumerate(cases()):
        for chain in range(SEEDS):
            seed = 271228000 + row * 100 + chain
            yield {
                "size": size,
                "U": u,
                "T": t,
                "slices": slices,
                "block": (5 if slices == 40 else 8),
                "seed": seed,
                "warm": WARM,
                "bins": BINS,
                "length": LENGTH,
                "freq": FREQ,
            }


def simulate(job, library, folder):
    update = compiled(library) if library else update_python
    params = [job[k] for k in ("size", "U", "T", "slices", "block", "seed")]
    sim = DQMC(*params, update)
    warm, bins, length, freq = [job[k] for k in ("warm", "bins", "length", "freq")]
    if length % freq:
        raise ValueError("interval must divide bin length")
    # Apply the same kernel during warmup; observables are discarded.
    legs = np.zeros((sim.slices, len(sim.graph.tally)))
    records = []
    max_drift = 0.0
    started = time.monotonic()
    for b in range(-1, bins):
        obs = []
        accept = []
        for i in range(warm if b < 0 else length):
            fraction, drift = sim.sweep(column=True)
            max_drift = max(max_drift, drift)
            accept.append((fraction, sim.changed))
            if (i + 1) % freq == 0:
                if b < 0:
                    sim.signs = np.roll(sim.signs, sim.rng.integers(sim.slices), axis=0)
                else:
                    sample, g = sim.measure()
                    obs.append(sample)
                    legs += g
        if b < 0:
            continue
        flip, col = np.mean(accept, axis=0)
        raw = np.array(obs)
        if not np.isfinite(raw).all() or not np.isfinite(legs).all():
            raise FloatingPointError(params)
        records.append(
            {
                "bin": b,
                "flip": flip,
                "column": col,
                "drift_max": max_drift,
                "largest_chi_d": abs(raw[:, 6]).max(),
                **dict(zip(OBS, raw.mean(axis=0), strict=True)),
            }
        )
    if max_drift > 1e-5:
        raise ArithmeticError((params, max_drift))
    stem = folder / str(sim_seed := job["seed"])
    with stem.with_suffix(".csv").open("x", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=records[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    np.save(stem, legs / (bins * length // freq), allow_pickle=False)
    print(
        f"chain {sim_seed}: {params[:-1]}, {time.monotonic() - started:.1f} s, drift {max_drift:.2g}",
        flush=True,
    )


def collect(jobs, folder):
    """Store bins verbatim except for decimal formatting, and one mean G per chain."""
    with (
        (folder / "bins.csv").open("x", newline="") as out,
        (folder / "legs.csv").open("x", newline="") as gx,
    ):
        writer = None
        g_writer = csv.writer(gx, lineterminator="\n")
        g_writer.writerow(["seed", "slice", "one_body_by_distance"])
        for job in jobs:
            stem = folder / str(job["seed"])
            with stem.with_suffix(".csv").open() as src:
                rows = list(csv.DictReader(src))
            if len(rows) != job["bins"]:
                raise ValueError(f"missing bins {job}")
            for row in rows:
                entry = {**job, **{k: f"{float(v):.12g}" for k, v in row.items()}}
                if writer is None:
                    writer = csv.DictWriter(out, fieldnames=entry.keys(), lineterminator="\n")
                    writer.writeheader()
                writer.writerow(entry)
            for i, dist in enumerate(np.load(stem.with_suffix(".npy"), allow_pickle=False)):
                g_writer.writerow([job["seed"], i, " ".join(f"{v:.12g}" for v in dist)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lib", type=Path, help="locally compiled heat bath shared object")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument(
        "--full", action="store_true", help="all production chains; default: tiny demonstration"
    )
    parser.add_argument("--resume", type=Path, help="existing runs/ directory of this script")
    args = parser.parse_args()
    home = ROOT / "runs"
    home.mkdir(exist_ok=True)
    folder = (
        args.resume.resolve() if args.resume else Path(tempfile.mkdtemp(prefix="r5-qmc-", dir=home))
    )
    if not folder.is_relative_to(home) or not folder.is_dir():
        parser.error("output folder must be a directory inside runs/")
    print(folder, flush=True)
    jobs = list(design())
    if not args.full:
        jobs = [dict(j, warm=40, length=20, bins=3) for j in jobs[:2]]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = []
        for j in jobs:
            stem = folder / str(j["seed"])
            if stem.with_suffix(".npy").exists():
                if not args.resume:
                    raise FileExistsError(stem)
                continue
            futures.append(pool.submit(simulate, j, args.lib, folder))
        for future in futures:
            future.result()
    collect(jobs, folder)


if __name__ == "__main__":
    main()
