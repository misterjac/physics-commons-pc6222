"""Evaluate the three-setting NPT test with simultaneous finite-count coverage."""
import argparse
from fractions import Fraction as F
from math import isqrt
import json
from pathlib import Path


def sqrt_upper(x):
    scale = 10**18
    scaled = x * scale**2
    low = F(isqrt(scaled.numerator // scaled.denominator), scale)
    return low if low**2 == x else low + F(1, scale)


def interval(count, n, failure):
    p = F(count, n)
    if failure is None:
        return p, p
    weight = n * failure
    radius = sqrt_upper(1 + 4*weight*p*(1-p))
    center = 1 + 2*weight*p
    denom = 2*(1+weight)
    return max(0, (center-radius)/denom), min(1, (center+radius)/denom)


def evaluate(settings, alpha=None):
    if alpha is not None and not 0 < alpha < 1:
        raise ValueError("alpha must be strictly between zero and one")
    if set(settings) != set("ZXY"):
        raise ValueError("counts required for exactly Z, X and Y")
    failure = None if alpha is None else alpha/8
    probabilities = {}
    for axis, counts in settings.items():
        if len(counts) != 4 or any(type(c) is not int or c < 0 for c in counts) or not sum(counts):
            raise ValueError("expected four nonnegative integer counts and at least one trial")
        probabilities[axis] = [interval(c, sum(counts), failure) for c in counts]
    vacuum = probabilities["Z"][0][1]
    doubles = {a: bins[3][1] for a, bins in probabilities.items()}
    norm_sq = 0
    for axis, other in [("X", "Y"), ("Y", "X")]:
        plus, minus = probabilities[axis][1:3]
        imbalance = max(0, plus[0]-minus[1], minus[0]-plus[1])
        norm_sq += max(0, imbalance-doubles["Z"]-doubles[other])**2
    return norm_sq - 4*vacuum*doubles["Z"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("counts", type=Path, help="JSON with Z, X, Y arrays, each [none, plus only, minus only, both]")
    parser.add_argument("--alpha", default="0.05", help="total allowed failure probability, default 0.05")
    args = parser.parse_args()
    alpha = F(args.alpha)
    value = evaluate(json.loads(args.counts.read_text()), alpha)
    print(json.dumps({"failure_probability": str(alpha), "margin_lower_exact": str(value),
                      "negative_partial_transpose_certified": bool(value > 0)}, indent=2))
