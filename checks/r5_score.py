"""Score the predeclared R5 comparisons, never fit the archived answers."""

import argparse
import hashlib
import math
import tempfile
from pathlib import Path
from statistics import fmean

from hubbard.r5_common import R5, ROOT, read, write
from hubbard.time_rule import RULES

from .r5_reference import PREDICTION_SHA
from .reproduce import compare_csv

GUARD = 1.0e-8
MODELS = ["zero", "ratio", "vertex", "bare", *(f"delta{p}" for p in RULES)]


def direction(x, r=0.0):
    if abs(x) <= r + GUARD or not math.isfinite(x):
        return 0
    return 1 if x > 0 else -1


def keyed(path):
    rows = read(path)
    parsed = {(x["case"], x["source"]): x for x in rows}
    if len(rows) != len(parsed):
        raise ValueError(f"duplicate keys in {path}")
    return parsed


def trial(pred, ref):
    for key in ref:
        p, r = pred[key], ref[key]
        target = float(r["delta"])
        for model in MODELS:
            estimate = float(p[model]) if model != "zero" else 0.0
            radius = float(p[model.replace("delta", "radius")]) if model.startswith("delta") else 0.0
            error = abs(estimate - target)
            decision = direction(estimate, radius)
            truth = direction(target)
            if model.startswith("delta") and (
                error > radius + GUARD or (decision and truth and decision != truth)
            ):
                raise ArithmeticError(f"violated prediction: {model}, {key}")
            yield {
                **{k: r[k] for k in ("case", "source", "lattice", "U", "T", "fill")},
                "method": model,
                "target": target,
                "forecast": estimate,
                "bound": radius if model.startswith("delta") else float("nan"),
                "abs_error": error,
                "true_sign": truth,
                "decided_sign": decision,
            }


def summary(rows):
    for shape in ("square", "ring", "all"):
        for model in MODELS:
            subset = [
                r for r in rows if r["method"] == model and (shape == "all" or r["lattice"] == shape)
            ]
            usable = [r for r in subset if math.isfinite(r["forecast"])]
            err = [r["abs_error"] for r in usable]
            worst = max(usable, key=lambda x: x["abs_error"])
            nonzero = [r for r in subset if r["true_sign"]]
            yes = sum(r["decided_sign"] == r["true_sign"] for r in nonzero)
            no = sum(r["decided_sign"] == -r["true_sign"] for r in nonzero)
            yield {
                "lattice": shape,
                "method": model,
                "rows": len(subset),
                "invalid": len(subset) - len(usable),
                "near_zero": len(subset) - len(nonzero),
                "correct": yes,
                "wrong": no,
                "undecided": len(nonzero) - yes - no,
                "mae": fmean(err),
                "max_error": max(err),
                "worst_case": worst["case"],
                "worst_source": worst["source"],
            }


def ordering(pred, ref):
    for case in sorted({k[0] for k in ref}):
        shape = ref[case, "bond"]["lattice"]
        main = ("d", "s_ext") if shape == "square" else ("cos", "bond")
        for left, right in (main, ("plus", "minus")):
            a, b = pred[case, left], pred[case, right]
            true = float(ref[case, left]["delta"]) - float(ref[case, right]["delta"])
            for model in MODELS:
                diff = float(a[model]) - float(b[model]) if model != "zero" else 0.0
                bound = 0.0
                if model.startswith("delta"):
                    k = model.replace("delta", "radius")
                    bound = float(a[k]) + float(b[k])
                    if abs(diff - true) > bound + 2 * GUARD:
                        raise ArithmeticError("ordering interval failed")
                yield {
                    "case": case,
                    "lattice": shape,
                    "left": left,
                    "right": right,
                    "method": model,
                    "true_difference": true,
                    "pred_difference": diff,
                    "radius_sum": bound if model.startswith("delta") else float("nan"),
                    "true_order": direction(true, GUARD),
                    "pred_order": direction(diff, bound + GUARD),
                    "cross_target": true / 2 if left == "plus" else float("nan"),
                    "cross_forecast": diff / 2 if left == "plus" else float("nan"),
                }


def sensitivity(pred, ref):
    """Perturbations relative to individual nonnegative traces or in physical l1."""
    for key, d in pred.items():
        r = ref[key]
        x = float(d["delta6"])
        gap = max(abs(x) - float(d["radius6"]) - GUARD, 0.0)
        rel = gap / float(d["relative_gain"])
        absolute = gap / float(d["absolute_gain"])
        yield {
            "case": r["case"],
            "source": r["source"],
            "lattice": r["lattice"],
            "rel_budget": rel,
            "abs_budget": absolute,
        }


def score(folder=R5):
    if hashlib.sha256((folder / "prediction.csv").read_bytes()).hexdigest() != PREDICTION_SHA:
        raise ValueError("predictions have changed")
    pred, ref = (keyed(folder / f"{s}.csv") for s in ("prediction", "reference"))
    if set(pred) != set(ref) or len(ref) != 108:
        raise ValueError("incomplete reference table")
    rows = list(trial(pred, ref))
    return {
        "scores": rows,
        "summary": list(summary(rows)),
        "ranking": list(ordering(pred, ref)),
        "noise": list(sensitivity(pred, ref)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=R5)
    args = parser.parse_args()
    output = score(args.folder)
    (ROOT / "runs").mkdir(exist_ok=True)
    dest = Path(tempfile.mkdtemp(prefix="r5-score-", dir=ROOT / "runs"))
    print(dest)
    for k, rows in output.items():
        path = dest / f"{k}.csv"
        write(path, rows)
        if (R5 / path.name).exists():
            print(path.name, compare_csv(R5 / path.name, path))
    print("geometry, method, correct / wrong / undecided, MAE, max abs error")
    for row in output["summary"]:
        if row["lattice"] == "all" or row["method"] == "delta6":
            print(
                row["lattice"],
                row["method"],
                row["correct"],
                row["wrong"],
                row["undecided"],
                f"{row['mae']:.5g}",
                f"{row['max_error']:.5g}",
            )
    for eps in (0.001, 0.01, 0.05):
        print(f"relative tolerance {eps:g}:", sum(r["rel_budget"] > eps for r in output["noise"]))
    for eps in (1.0e-12, 1.0e-8, 1.0e-4):
        print(f"absolute tolerance {eps:g}:", sum(r["abs_budget"] > eps for r in output["noise"]))


if __name__ == "__main__":
    main()
