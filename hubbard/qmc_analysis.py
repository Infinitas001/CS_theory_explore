"""Analyze the archived half-filled DQMC chains. No new Monte Carlo sweeps.

Compute GG between independent chains, not per HS field or individual chain.
The reported sampling errors are descriptive; see rounds/06/ for tail and
time-discretization checks. Each output directory is new.
"""

import argparse
import csv
import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np

from .dqmc import OBS, Square
from .qmc_runs import cases, design
from .r5_common import ROOT, write

R6 = ROOT / "rounds" / "06"


def read_chains(folder, jobs):
    plan = {str(j["seed"]): j for j in jobs}
    if len(plan) != len(jobs):
        raise ValueError("reused seed")
    raw = defaultdict(list)
    legs = defaultdict(list)
    with (folder / "bins.csv").open(encoding="utf-8") as src:
        for r in csv.DictReader(src):
            k = r["seed"]
            if k not in plan or any(float(r[field]) != x for field, x in plan[k].items()):
                raise ValueError(f"unplanned parameters for {k}")
            if int(r["bin"]) != len(raw[k]):
                raise ValueError(f"missing or reordered bin at {k}")
            raw[k].append([float(r[v]) for v in (*OBS, "flip", "column", "drift_max", "largest_chi_d")])
    with (folder / "legs.csv").open(encoding="utf-8") as src:
        for r in csv.DictReader(src):
            k = r["seed"]
            if k not in plan or int(r["slice"]) != len(legs[k]):
                raise ValueError(f"unknown seed or missing slice at {k}")
            legs[k].append([float(x) for x in r["one_body_by_distance"].split()])
    result = defaultdict(list)
    for seed, j in plan.items():
        a, b = np.array(raw[seed]), np.array(legs[seed])
        n = j["size"] // 2 + 1
        if a.shape != (j["bins"], len(OBS) + 4) or b.shape != (j["slices"], n * (n + 1) // 2):
            raise ValueError(f"incomplete records at {seed}")
        if not np.isfinite(a).all() or not np.isfinite(b).all():
            raise ValueError(f"nonfinite measurements at {seed}")
        result[tuple(j[k] for k in ("size", "U", "T", "slices"))].append((int(seed), a, b))
    return result


def quadratic(graph, dt, g):
    s, d = graph.bubble(g, dt)
    # Parseval for unit on-site source = identity / sqrt(N).
    b0 = dt * np.sum(g**2 * graph.tally) / graph.n
    return np.array([b0, s, d])


def independent_bubbles(graph, dt, legs):
    n = len(legs)
    if n < 2:
        raise ValueError("two independent chains required for GG")
    pooled = quadratic(graph, dt, legs.mean(axis=0))
    self_terms = sum(quadratic(graph, dt, row) for row in legs)
    return (n * n * pooled - self_terms) / (n * (n - 1)), pooled


def finite_ward(graph, dt, leg0):
    """Return g and two finite-mesh predictions for chi_s, plus a one-sided bound.

    The last equality in the discrete Ward calculation uses a stationary
    ensemble, not an arbitrary realization at fixed imaginary-time origin.
    """
    l = graph.size
    e = np.fft.fft2(-graph.adj[0].reshape(l, l)).real
    z = graph.adj[0].sum()
    q = 2 * np.fft.fft2(leg0[graph.first_row]).real - 1

    def moment(f):
        return np.mean(q * f) / (2 * z)

    g = moment(e)
    leading = moment(e + dt**2 * e**3 / 3)
    lower = moment(2 * e * np.cosh(dt * e) - np.sinh(2 * dt * e) / (2 * dt))
    hybrid = moment(e * np.cosh(dt * e))
    hh = moment(np.sinh(2 * dt * e) / (2 * dt))
    return g, leading, lower, hybrid, hh


def statistics(graph, dt, obs, legs):
    out = dict(zip(OBS, obs.mean(axis=0), strict=True))
    b, naive = independent_bubbles(graph, dt, legs)
    b0, bs, bd = b
    c = (out["cz"] + 2 * out["ct"]) / 3
    g = out["kinetic"]
    check, leading, lower, hybrid, hh = finite_ward(graph, dt, legs[:, 0].mean(axis=0))
    if abs(check - g) > 1e-9:
        raise ArithmeticError("equal-time Green and bond kinetic energy disagree")
    cov = out["cov"]
    s, d = out["chi_s"], out["chi_d"]
    z = graph.adj[0].sum()
    if min(b0, bs, bd, s, d) <= 0:
        raise ArithmeticError("nonpositive sampled response")
    out.update(
        c=c,
        spin_residual=out["cz"] - out["ct"],
        M1_U=(3 * c - cov) / 2,
        S2_U2=0.75 * (c - cov),
        gram_plus=c - cov - 4 * g * g,
        gram_minus=c + cov,
        B0=b0,
        B_s=bs,
        B_d=bd,
        bias_B_s=naive[1] - bs,
        bias_B_d=naive[2] - bd,
        delta_s=s - bs,
        delta_d=d - bd,
        ward=s - g,
        delta_s_ward=g - bs,
        ward_leading=s - leading,
        ward_slack=s - lower,
        ward_sinh_s=hybrid,
        ward_sinh_sinh=hh,
        chi_gap=d - s,
        delta_gap=(d - bd) - (s - bs),
        bare_gap=bd - bs,
        mid_gap=out["mid_d"] - out["mid_s"],
        end_gap=out["end_d"] - out["end_s"],
        lambda_s=1 - bs / s,
        lambda_d=1 - bd / d,
        sigma_slope=(g - bs) / bs,
        sigma_floor=np.sqrt(z) * abs(g - bs) / np.sqrt(bs * b0),
    )
    return out


def estimate(key, chains):
    size, u, t, slices = key
    dt = 1 / (t * slices)
    graph = Square(size)
    seed, bins, legs = map(np.array, zip(*chains, strict=True))
    n = len(seed)
    if n < 3:
        raise ValueError("leave-one-out analysis requires at least three chains")
    meta = {"size": size, "U": u, "T": t, "slices": slices, "dt": dt, "chains": n}
    raw = bins[:, :, : len(OBS)]
    obs = raw.mean(axis=1)
    full = statistics(graph, dt, obs, legs)
    leave = []
    for k in seed:
        ok = seed != k
        leave.append(statistics(graph, dt, obs[ok], legs[ok]))
    records = []
    for name, mean in full.items():
        x = np.array([row[name] for row in leave])
        se = np.linalg.norm(x - x.mean()) * np.sqrt((n - 1) / n)
        idx = abs(x - mean).argmax()
        records.append(
            dict(
                **meta,
                metric=name,
                value=mean,
                se=se,
                max_loo_shift=abs(x[idx] - mean),
                loo_seed=seed[idx],
                loo_min=x.min(),
                loo_max=x.max(),
            )
        )
    diag = []
    for i, name in enumerate(OBS):
        x = raw[:, :, i]
        m = x.shape[1] // 2
        diff = x[:, m:].mean(axis=1) - x[:, :m].mean(axis=1)
        diag.append(
            dict(
                **meta,
                metric=name,
                chain_min=x.mean(axis=1).min(),
                chain_max=x.mean(axis=1).max(),
                bin_min=x.min(),
                bin_max=x.max(),
                second_minus_first=diff.mean(),
                difference_se=diff.std(ddof=1) / np.sqrt(n),
                bin_se=x.std(ddof=1) / np.sqrt(x.size),
                flip=bins[:, :, -4].mean(),
                column=bins[:, :, -3].mean(),
                drift_max=bins[:, :, -2].max(),
                largest_abs_chi_d=bins[:, :, -1].max(),
            )
        )
    return records, diag


def intercept(dt, values, errors):
    """Unweighted fit to a+b Δτ². Different resolutions use distinct chains."""
    x = np.asarray(dt) ** 2
    if len(np.unique(x)) < 2:
        raise ValueError("need distinct time steps")
    w = np.linalg.pinv(np.column_stack([np.ones_like(x), x]))[0]
    return w @ values, np.linalg.norm(w * errors)


def extrapolate(records):
    grouped = defaultdict(list)
    for r in records:
        if r["size"] > 2 and r["T"] == 0.25 and r["U"] == 7.2:
            grouped[r["size"], r["metric"]].append(r)
    for (size, metric), rows in grouped.items():
        rows.sort(key=lambda r: r["slices"])
        if [r["slices"] for r in rows] != [40, 64, 80]:
            raise ValueError("incomplete extrapolation series")
        x, y, e = [np.array([r[k] for r in rows]) for k in ("dt", "value", "se")]
        main, err = intercept(x, y, e)
        pair, err2 = intercept(x[1:], y[1:], e[1:])
        yield {
            "size": size,
            "U": 7.2,
            "T": 0.25,
            "metric": metric,
            "value": main,
            "se": err,
            "finest": y[-1],
            "finest_se": e[-1],
            "two_fine": pair,
            "two_fine_se": err2,
            "shift": pair - main,
        }


def analyze(folder, output, jobs=None):
    grouped = read_chains(folder, list(design()) if jobs is None else jobs)
    if jobs is None and set(grouped) != set(cases()):
        raise ValueError("unexpected case list")
    results = []
    diag = []
    for key, chains in grouped.items():
        table, drift = estimate(key, chains)
        results.extend(table)
        diag.extend(drift)
    write(output / "estimates.csv", results)
    write(output / "diagnostics.csv", diag)
    cont = list(extrapolate(results))
    if cont:
        write(output / "continuum.csv", cont)
    for r in cont:
        if r["metric"] in ("single", "c", "chi_d", "delta_d", "delta_s", "ward", "sigma_floor"):
            print(r["size"], r["metric"], *(f"{r[k]:.6g}" for k in ("value", "se", "shift")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", type=Path, default=R6)
    root = ROOT / "runs"
    root.mkdir(exist_ok=True)
    output = Path(tempfile.mkdtemp(prefix="r6-analysis-", dir=root))
    print(output)
    analyze(parser.parse_args().input, output)
