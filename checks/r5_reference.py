"""Generate R5 references with the pre-existing pair ED implementation, not eta rotation."""

import argparse
import hashlib
import os
import tempfile
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

from hubbard.ed import Hubbard
from hubbard.moment import measure
from hubbard.r5_common import R5, ROOT, design, sources, write

from .reproduce import compare_csv

PREDICTION_SHA = "70eba4c00282dd5c70dcd1bc04387cff31e9638633cc6b7a470212ed3923be6c"


def references(nodes):
    if hashlib.sha256((R5 / "prediction.csv").read_bytes()).hexdigest() != PREDICTION_SHA:
        raise ValueError("prediction table differs from 1e13adc")
    prev = None
    for case, shape, u, t, n in design():
        if (shape, u) != prev:
            h = Hubbard(shape, u)
            prev = (shape, u)
        state = h.ensemble(n, t)
        grid = h.green_grid(*state[1:], t, nodes)
        for name, f in sources(h).items():
            row = measure(h, f, t, state, grid, last_index=0)[0]
            selected = ("mu", "chi", "bubble", "delta", "m1_C", "m1_B", "m1_direct", "eq22")
            yield {
                "case": case,
                "source": name,
                "lattice": shape,
                "U": u,
                "T": t,
                "fill": n,
                **{k: row[k] for k in selected},
            }
        print(case, shape, "reference ready", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nodes", type=int, choices=(96, 128), default=128)
    args = parser.parse_args()
    (ROOT / "runs").mkdir(exist_ok=True)
    dest = Path(tempfile.mkdtemp(prefix=f"r5-ed{args.nodes}-", dir=ROOT / "runs"))
    print(dest, flush=True)
    write(dest / "reference.csv", list(references(args.nodes)))
    if (R5 / "reference.csv").is_file():
        print(compare_csv(R5 / "reference.csv", dest / "reference.csv"))


if __name__ == "__main__":
    main()
