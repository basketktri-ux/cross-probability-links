"""Fit a common conditional probability to counts from the nine projectors.

Each CSV row contains success0,failure0,success1,failure1, in that order.
The first line is a header. The per-setting trial count is constant.
The input-free demonstration uses exact model proportions as synthetic data.
"""

from fractions import Fraction as Q
from pathlib import Path
from math import log, sqrt
import argparse
import csv
import json

HEADER = ["success0", "failure0", "success1", "failure1"]


def fit(rows):
    """Minimize max |a-c*b| using pairwise intersections, exactly."""
    if len(rows) != 9 or any(len(row) != 4 for row in rows):
        raise ValueError("Expected nine rows and four columns.")
    if any(type(x) is not int or x < 0 for row in rows for x in row):
        raise ValueError("Counts must be nonnegative integers.")
    n = sum(rows[0])
    if n <= 0 or any(sum(row) != n for row in rows):
        raise ValueError("Use the same positive number of trials at every setting.")
    # The fit is in counts, rescaled by n upon return. A missing flag
    # imposes no constraint on c at that setting.
    lines = [(a, a + d) for row in rows for a, d in (row[:2], row[2:]) if a + d]
    e = max(Q(a * y - x * b, b + y) for a, b in lines for x, y in lines)
    lo = max(Q(0), max((a - e) / b for a, b in lines))
    hi = min(Q(1), min((a + e) / b for a, b in lines))
    c = (lo + hi) / 2
    if lo > hi or max(abs(a - c * b) for a, b in lines) != e:
        raise ArithmeticError("inconsistent minimizer")
    return c, e / n, n


def evaluate(rows, alpha, specified_filters):
    if not 0 < alpha < 1:
        raise ValueError("Use 0 < alpha < 1.")
    c, e, n = fit(rows)
    eta = sqrt((log(72) - log(alpha)) / (2 * n))
    result = {
        "trials_per_setting": n,
        "alpha": alpha,
        "fitted_value": str(c),
        "minimum_residual": str(e),
        "eta9": eta,
        "joint_residual_upper": min(1.0, 3 * (float(e) + eta)),
    }
    if specified_filters:
        result.update(
            distance_to_fit_upper=min(1.0, 12 * (float(e) + eta)),
            branch_difference_upper=min(1.0, 16 * (float(e) + eta)),
        )
    return result


def demo():
    # The Hesse projectors have one zero component each. The mean of
    # the other two filter entries determines the flag probability.
    rows = [[3 * k, k, 3 * (8 - k), 8 - k] for k in (3, 5, 4) for _ in range(3)]
    rows = [[31250 * x for x in row] for row in rows]
    if fit(rows) != (Q(3, 4), Q(0), 10**6):
        raise ArithmeticError("exact fit")
    if fit([[3, 1, 1, 3]] * 9) != (Q(1, 2), Q(1, 8), 8):
        raise ArithmeticError("incompatible flags")
    if fit([[1, 3, 0, 0]] * 9) != (Q(1, 4), Q(0), 4):
        raise ArithmeticError("missing flag")
    if fit([[0, 5, 3, 0]] * 9) != (Q(3, 8), Q(15, 64), 8):
        raise ArithmeticError("unequal weights")
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "file", type=Path, nargs="?", help="optional CSV file of trial counts"
    )
    ap.add_argument("--alpha", type=float, default=0.05)
    ap.add_argument(
        "--specified-filters",
        action="store_true",
        help="assume the exhaustive selectors of Section 4.2",
    )
    opt = ap.parse_args()
    if opt.file is None:
        data = demo()
    else:
        with opt.file.open(encoding="utf-8-sig", newline="") as inp:
            table = csv.reader(inp)
            if next(table, None) != HEADER:
                raise ValueError(f"Expected header {HEADER}")
            data = [[int(t) for t in row] for row in table]
    ans = evaluate(data, opt.alpha, opt.file is None or opt.specified_filters)
    ans["synthetic_demo"] = opt.file is None
    print(json.dumps(ans, indent=2, allow_nan=False))
