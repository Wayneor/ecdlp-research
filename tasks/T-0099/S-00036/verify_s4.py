"""Reproduce the exact S4 conversion, independent field tests, and timing comparison."""

import itertools
import json
import platform
import random
import statistics
import time
from pathlib import Path

from symbolic import build_forms
from upstream_crosscheck import canonical_digest, determinant_expansion


PRIMES = (101, 1009, 10007, 65521)
TEST_SEED = 990004
BENCH_SEED = 990005
N_RANDOM = 1000


def elementary_coordinates(raw, p):
    x, y, z, r, a, b = raw
    xy = x * y % p
    return ((x + y + z) % p, (xy + (x + y) * z) % p, xy * z % p, r, a, b)


def quadratic(u, v, a, b, p):
    """Coefficients of S3(u,v,T) in descending powers of T."""
    uv = u * v
    return (
        (u - v) ** 2 % p,
        -2 * ((u + v) * (uv + a) + 2 * b) % p,
        ((uv - a) ** 2 - 4 * b * (u + v)) % p,
    )


def permutation_sign(perm):
    inversions = sum(perm[i] > perm[j] for i in range(4) for j in range(i + 1, 4))
    return (-1) ** inversions


SIGNED_PERMUTATIONS = [(perm, permutation_sign(perm))
                       for perm in itertools.permutations(range(4))]


def determinant_reference(raw, p):
    x, y, z, r, a, b = raw
    f, g, h = quadratic(x, y, a, b, p)
    i, j, k = quadratic(z, r, a, b, p)
    rows = ((f, g, h, 0), (0, f, g, h), (i, j, k, 0), (0, i, j, k))
    det = 0
    for (c0, c1, c2, c3), sign in SIGNED_PERMUTATIONS:
        det += sign * rows[0][c0] * rows[1][c1] * rows[2][c2] * rows[3][c3]
    return det % p


class SparseEvaluator:
    """Both forms use the same coefficient loop and cached modular powers."""

    def __init__(self, polynomial):
        self.degrees = [max(powers[i] for powers in polynomial) for i in range(6)]
        offsets = []
        width = 0
        for degree in self.degrees:
            offsets.append(width)
            width += degree
        self.terms = []
        for powers, coefficient in sorted(polynomial.items()):
            factors = tuple(offset + exponent - 1
                            for offset, exponent in zip(offsets, powers) if exponent)
            self.terms.append((coefficient, factors))

    def __call__(self, coords, p):
        powers = []
        for value, degree in zip(coords, self.degrees):
            power = value
            for _ in range(degree):
                powers.append(power)
                power = power * value % p
        total = 0
        for coefficient, factors in self.terms:
            term = coefficient
            for index in factors:
                term *= powers[index]
            total += term
        return total % p


def edge_cases(p):
    return {
        "all_zero": (0, 0, 0, 0, 0, 0),
        "all_equal": (7, 7, 7, 7, 6, 9),
        "same_quadratic": (2, 3, 2, 3, 4, 5),
        "same_quadratic_swapped": (2, 3, 3, 2, 4, 5),
        "one_leading_zero": (1, 1, 7, 8, 3, 0),
        "two_leading_zeros": (1, 1, 3, 3, 2, 5),
        "singular_curve": (1, 4, 0, 7, p - 3, 2),
        "zero_curve_parameters": (2, 6, 9, 12, 0, 0),
        "all_minus_one": (p - 1,) * 6,
        "opposites_and_zero": (1, p - 1, 0, 0, 0, 1),
    }


def verify(expanded, symmetric):
    counts = {}
    for p in PRIMES:
        rng = random.Random(TEST_SEED + p)
        edge = edge_cases(p)

        def check(sample, label):
            expected = determinant_reference(sample, p)
            expanded_value = expanded(sample, p)
            symmetric_value = symmetric(elementary_coordinates(sample, p), p)
            if expected != expanded_value or expected != symmetric_value:
                raise ValueError(f"{label}: p={p}, tuple={sample}, determinant={expected}, "
                                 f"expanded={expanded_value}, symmetric={symmetric_value}")
            return expected

        for label, sample in edge.items():
            value = check(sample, label)
            if label in ("same_quadratic", "same_quadratic_swapped") and value != 0:
                raise ValueError(f"Resultant of identical quadratics is {value} modulo {p}")
        for idx in range(N_RANDOM):
            check(tuple(rng.randrange(p) for _ in range(6)), idx)
        counts[str(p)] = {"random": N_RANDOM, "edge": len(edge)}
    return {
        "seed_base_plus_prime": TEST_SEED,
        "per_prime": counts,
        "edge_cases": list(edge_cases(PRIMES[0])),
        "total_tuples": sum(c["random"] + c["edge"] for c in counts.values()),
    }


def form_statistics(polynomial, names):
    degrees = [max(powers[i] for powers in polynomial) for i in range(6)]
    return {
        "terms": len(polynomial),
        "degrees": dict(zip(names.split(), degrees)),
        "total_degree_first_three": max(sum(powers[:3]) for powers in polynomial),
        "total_degree_first_four": max(sum(powers[:4]) for powers in polynomial),
    }


def check_exact_forms(expanded, symmetric):
    table_path = Path(__file__).with_name("s4_coefficients.txt")
    table = {}
    for row_number, line in enumerate(table_path.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        columns = tuple(map(int, line.split()))
        if len(columns) != 7:
            raise ValueError(f"{table_path.name} row {row_number} must have seven integers")
        coefficient, powers = columns[0], columns[1:]
        if coefficient == 0 or min(powers) < 0 or powers in table:
            raise ValueError(f"Invalid coefficient, exponents, or duplicate on row {row_number}")
        table[powers] = coefficient
    if table != symmetric:
        raise ValueError("Coefficient table differs from the computed symmetric form")
    ordered = {(a, b, x, y, z, r): c for (x, y, z, r, a, b), c in expanded.items()}
    if ordered != determinant_expansion():
        raise ValueError("Exact Sylvester expansion differs from the expanded polynomial")
    return {
        "coefficient_table_equal": True,
        "reexpansion_equal": True,
        "symbolic_sylvester_equal": True,
        "expanded_sha256_in_a_b_x1_x2_x3_R_order": canonical_digest(ordered),
    }


def benchmark(expanded, symmetric):
    p = PRIMES[-1]
    size, rounds = 256, 8
    rng = random.Random(BENCH_SEED)
    data = [tuple(rng.randrange(p) for _ in range(6)) for _ in range(size)]

    def eval_expanded(point):
        return expanded(point, p)

    def eval_symmetric(point):
        return symmetric(elementary_coordinates(point, p), p)

    def run(evaluate):
        return sum(evaluate(point) for point in data)

    methods = [("expanded", eval_expanded), ("symmetric", eval_symmetric)]
    checksum = run(eval_expanded)
    if run(eval_symmetric) != checksum:
        raise ValueError("Benchmark warm-up checksums differ")
    timings = {name: [] for name, _ in methods}
    for repeat in range(rounds):
        order = methods if repeat % 2 == 0 else reversed(methods)
        for name, evaluate in order:
            start = time.perf_counter_ns()
            measured = run(evaluate)
            elapsed = time.perf_counter_ns() - start
            if measured != checksum:
                raise ValueError(f"Benchmark checksum changed for {name}")
            timings[name].append(elapsed / size)
    medians = {name: statistics.median(values) for name, values in timings.items()}
    return {
        "prime": p,
        "seed": BENCH_SEED,
        "tuples_per_round": size,
        "rounds": rounds,
        "order": "alternating, one untimed warm-up per form",
        "method": "Both use identical sparse evaluation with cached modular powers; "
                  "symmetric includes coordinate conversion for each tuple.",
        "checksum": checksum,
        "median_ns_per_evaluation": {name: round(x, 1) for name, x in medians.items()},
        "ns_per_evaluation_by_round": {
            name: [round(x, 1) for x in values] for name, values in timings.items()
        },
        "speedup_ratio_of_medians": round(medians["expanded"] / medians["symmetric"], 4),
        "python": platform.python_implementation() + " " + platform.python_version(),
    }


def main():
    expanded_form, symmetric_form = build_forms()
    expanded, symmetric = SparseEvaluator(expanded_form), SparseEvaluator(symmetric_form)
    expanded_stats = form_statistics(expanded_form, "x1 x2 x3 R a b")
    symmetric_stats = form_statistics(symmetric_form, "e1 e2 e3 R a b")
    result = {
        "exact": check_exact_forms(expanded_form, symmetric_form),
        "forms": {"expanded": expanded_stats, "symmetric": symmetric_stats},
        "term_compression_ratio": expanded_stats["terms"] / symmetric_stats["terms"],
        "verification": verify(expanded, symmetric),
        "benchmark": benchmark(expanded, symmetric),
        "ok": True,
    }
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
