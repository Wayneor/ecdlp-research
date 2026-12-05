"""Audit two published benchmark summaries without running new benchmark trials."""
from decimal import Decimal as D, localcontext
from fractions import Fraction
import json
from math import comb, exp, fsum, log
from pathlib import Path


def compositions(total, cells):
    if cells == 1:
        yield (total,)
    else:
        for count in range(total + 1):
            for tail in compositions(total - count, cells - 1):
                yield (count,) + tail


def mixture_envelope(rows, key):
    logs = sorted(log(row[key]) for row in rows)
    size = len(logs)
    results = {}
    for radius in (0, 1, 2):
        baseline = fsum(logs) / size
        # A linear objective moves mass from the smallest donors into the
        # largest recipient, or vice versa. Each emptied donor weighs 1/size.
        upper = baseline + (radius * logs[-1] - sum(logs[:radius])) / size
        lower = baseline - (sum(logs[size-radius:]) - radius * logs[0]) / size
        # Independent finite verification. At integer radii, the stated
        # extrema have integer multiplicities. Enumerate *all* such mixes.
        eligible = [
            fsum(v * x for v, x in zip(counts, logs)) / size
            for counts in compositions(size, size)
            if sum(abs(v - 1) for v in counts) <= 2 * radius
        ]
        assert abs(min(eligible) - lower) < 1e-14 and abs(max(eligible) - upper) < 1e-14
        results[str(radius) + "/9"] = {
            "lower": round(exp(lower), 6), "upper": round(exp(upper), 6),
            "grid_mixes": len(eligible),
        }
    return results


def maximum_upper(n, threshold):
    # Inclusion/exclusion of Dirichlet exceedances after shifting j coordinates.
    return sum(
        (-1)**(j-1) * comb(n, j) * (1-j*threshold)**(n-1)
        for j in range(1, min(n, int(1/threshold)) + 1)
    )


def tail_probabilities(row, rounding):
    n = row["runs"]
    mean = D(str(row["mean"])) + rounding
    sd = D(str(row["std"])) + rounding
    total_squares = n * mean**2 + (n-1) * sd**2
    small = D(row["min"])**2 / total_squares
    large = D(row["max"])**2 / total_squares
    return max(1-n*small, D(0))**(n-1), maximum_upper(n, large)


def tail_intervals(row):
    limits = list(zip(tail_probabilities(row, -D(".05")), tail_probabilities(row, D(".05"))))
    out = {}
    for label, (a, b) in zip(("minimum", "maximum"), limits):
        assert 0 <= a <= b <= 1
        endpoint_values = [2*min(x, 1-x) for x in (a, b)]
        low = min(endpoint_values)
        high = D(1) if a <= D(".5") <= b else max(endpoint_values)
        out[label] = [float(low), float(high)]
    return out


def audit(fixture):
    rows = fixture["paired"]
    assert [r["bits"] for r in rows] == list(range(20, 38, 2))
    assert all(r["targets"] == 24 for r in rows)
    mix = {unit: mixture_envelope(rows, "geo_speedup_" + unit) for unit in ("ops", "steps")}
    for unit in mix:
        reconstructed = mix[unit]["0/9"]["lower"]
        # Each published input and each published pooled estimate is rounded to four decimals.
        assert abs(reconstructed - fixture["published_" + unit]) < .00011
    with localcontext() as ctx:
        ctx.prec = 100
        # Independent exact controls on uniform spacings: the maximum of
        # (U,1-U) exceeds 3/4 with probability 1/2. For n=3, P(max>1/2)=3/4.
        assert maximum_upper(2, Fraction(3, 4)) == Fraction(1, 2)
        assert maximum_upper(3, Fraction(1, 2)) == Fraction(3, 4)
        tails = {row["instance"]: tail_intervals(row) for row in fixture["baseline"]}
    p_min = min(bounds[0] for tail in tails.values() for bounds in tail.values())
    return {
        "ok": True, "mixtures": mix, "rayleigh_p_intervals": tails,
        "published_strata": len(rows), "observed_targets": sum(r["targets"] for r in rows),
        "tail_cells": len(tails), "baseline_runs": sum(r["runs"] for r in fixture["baseline"]),
        "smallest_p_lower": round(p_min, 8),
        "bonferroni_rejections_at_5pct": sum(
            bounds[1] < .05 / (2*len(tails)) for tail in tails.values() for bounds in tail.values()
        ),
    }


if __name__ == "__main__":
    fixture = json.loads((Path(__file__).parent / "published.json").read_text(encoding="utf-8-sig"))
    print(json.dumps(audit(fixture), sort_keys=True))
