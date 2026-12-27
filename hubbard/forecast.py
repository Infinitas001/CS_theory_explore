"""Build the frozen normal-only R5 inputs, then score predictions from those inputs.

Nothing in this module reads historical target tables or takes a pair matrix
element. Default output is a fresh directory under runs/. Use --replay to
recompute the predictions using the published finite input tables alone.
"""

import argparse
import os
import tempfile
from collections import defaultdict
from pathlib import Path

if __name__ == "__main__":
    for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[key] = "1"

import numpy as np

from .ed import Hubbard
from .neutral import Neutral, slice_for
from .normal import normal_inputs
from .r5_common import R5, ROOT, design, read, sources, write
from .time_rule import RULES

# IDs are signed node positions in billionths. The times are paired
# by s <-> 1-s when evaluating the current bubble.
IDS = sorted(
    {round(u * 1e9) * sign for rule in RULES.values() for u, _ in rule.samples() for sign in (1, -1)}
)
TIMES = np.array([0.5 * (1 + i / 1e9) for i in IDS])


def sample(case, h, t, n, neutral, forms, gl=96):
    """Canonical J-J traces at the required times, along with their weights."""
    state = h.ensemble(n, t)
    mu = state[0]
    minimum, z, filling = neutral.thermal(t, mu)
    np.testing.assert_allclose(filling, n, atol=1e-10, rtol=0)
    normal = normal_inputs(h, forms, state, t, n, TIMES, gl)
    traces = neutral.trace(t, TIMES)
    cz = neutral.coefficients(t, mu, TIMES, 0)
    cp = neutral.coefficients(t, mu, TIMES, 1)
    info = []
    for name, data in normal.items():
        bj = data.pop("current_bubble")
        info.append(
            dict(
                case=case,
                source=name,
                lattice=h.name,
                U=h.u,
                T=t,
                fill=n,
                mu=mu,
                field=h.u - 2 * mu,
                minimum=minimum,
                Z_shifted=z,
                **data,
                **{f"BJ_{i}": y for i, y in zip(IDS, bj, strict=True) if i >= 0},
            )
        )
    current = []
    for (j, k), arr in traces.items():
        for pos, index in enumerate(IDS):
            row = {
                "case": case,
                "j2": j,
                "k2": k,
                "m2": slice_for(j, k),
                "time_id": index,
                "current_weight": cz[j, k][pos],
                "transfer_weight": cp[j, k][pos],
            }
            row.update({name: arr[pos, i] for i, name in enumerate(forms)})
            current.append(row)
    return info, current


def build(dest):
    """Use three number sectors for current traces. Keep geometries in separate files."""
    information = []
    groups = defaultdict(list)
    previous = None
    for case, shape, u, t, n in design():
        if (shape, u) != previous:
            h = Hubbard(shape, u)
            forms = sources(h)
            neutral = Neutral(h, forms)
            previous = (shape, u)
        info, traces = sample(case, h, t, n, neutral, forms)
        information.extend(info)
        groups[shape].extend(traces)
        print(f"{case} {shape} neutral traces ready", flush=True)
    write(dest / "normal.csv", information)
    for shape, rows in groups.items():
        write(dest / f"currents_{shape}.csv", rows)


def weighted(rows, source):
    values = np.array([float(r[source]) for r in rows])
    jp = np.array([[float(r["current_weight"]), float(r["transfer_weight"])] for r in rows])
    if np.any(values < 0) or np.any(jp < 0) or np.any(jp[:, 0] <= 0):
        raise ValueError("neutral weights must be nonnegative with nonzero q=0 factors")
    current, transferred = values @ jp
    # Max amplification for perturbations to the *physical* current contributions
    # at a fixed time, with an l1 budget over branches.
    return np.array([current, transferred, max(jp[:, 1] / jp[:, 0])])


def predict(info, traces):
    """Read only the requested times for each fixed positive rule."""
    case, src = info["case"], info["source"]
    t = float(info["T"])
    b = float(info["bubble"])
    m1 = float(info["m1_C"])
    out = {"case": case, "source": src, "bubble": b}
    for p, rule in RULES.items():
        ids = [0, *rule.u]
        values = [(weighted(traces[case, i], src) + weighted(traces[case, -i], src)) / 2 for i in ids]
        bj = np.array([float(info[f"BJ_{i}"]) for i in ids])
        estim, radius = rule.estimate(values, t, m1)
        j, chi, amp = estim
        if p == 6:
            jbare = rule.estimate(bj, t, 0.0)[0]
            denom = 1 / b - 1 / jbare + 1 / j
            out.update(
                J=j,
                BJ=jbare,
                ratio=b * (j / jbare - 1),
                vertex=1 / denom - b if denom > 0 else float("nan"),
                bare=chi - float(info["free_bubble"]),
                relative_gain=chi,
                absolute_gain=amp,
            )
        out[f"delta{p}"] = chi - b
        out[f"radius{p}"] = radius
    return out


def replay(folder):
    for rule in RULES.values():
        rule.certify()
    traces = defaultdict(list)
    for name in ("square", "ring"):
        for r in read(folder / f"currents_{name}.csv"):
            traces[r["case"], int(r["time_id"])].append(r)
    return [predict(r, traces) for r in read(folder / "normal.csv")]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--replay", action="store_true", help="use archived finite normal data without ED"
    )
    args = parser.parse_args()
    (ROOT / "runs").mkdir(exist_ok=True)
    dest = Path(tempfile.mkdtemp(prefix="forecast-", dir=ROOT / "runs"))
    print(dest, flush=True)
    if not args.replay:
        build(dest)
    rows = replay(R5 if args.replay else dest)
    write(dest / "prediction.csv", rows)
    print(len(rows), "predictions")
    if (R5 / "prediction.csv").is_file():
        from checks.reproduce import compare_csv

        for out in sorted(dest.glob("*.csv")):
            print(out.name, compare_csv(R5 / out.name, out))


if __name__ == "__main__":
    main()
