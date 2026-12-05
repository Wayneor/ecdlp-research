"""Verify the rounded tail probabilities against exact rational simplex volumes."""
import json
from fractions import Fraction as F
from math import comb
from pathlib import Path
from run import audit


def exact_intervals(row):
    n = row["runs"]
    probabilities = [[], []]
    for sign in (-1, 1):
        mean = F(str(row["mean"])) + F(sign, 20)
        std = F(str(row["std"])) + F(sign, 20)
        ss = n*mean**2 + (n-1)*std**2
        x = row["max"]**2 / ss
        numer, denom = x.as_integer_ratio()
        max_num = sum(
            (1 if j % 2 else -1)*comb(n, j)*(denom - j*numer)**(n-1)
            for j in range(1, min(n, (denom-1)//numer) + 1)
        )
        probabilities[0].append(max(F(0), 1 - n*row["min"]**2/ss)**(n-1))
        probabilities[1].append(F(max_num, denom**(n-1)))
    output = {}
    for name, (left, right) in zip(("minimum", "maximum"),probabilities):
        endpoints = [2*min(p,1-p) for p in (left,right)]
        upper = F(1) if left <= F(1,2) <= right else max(endpoints)
        output[name] = [float(min(endpoints)),float(upper)]
    return output


if __name__ == "__main__":
    data = json.loads((Path(__file__).parent / "published.json").read_text(encoding="utf-8-sig"))
    result = audit(data)
    for row in data["baseline"]:
        assert exact_intervals(row) == result["rayleigh_p_intervals"][row["instance"]]
    assert result["smallest_p_lower"] > .05
    print(json.dumps({key: result[key] for key in ("ok", "baseline_runs", "tail_cells", "published_strata", "observed_targets", "smallest_p_lower", "bonferroni_rejections_at_5pct")},sort_keys=True))
