"""End-to-end verification and benchmark runner for T-0066 (Semaev S_3/S_4 Cantor-Zassenhaus pipeline).

Runs:
  1. Complete unit test suite (test_semaev_cz.py) across 5 primes (16, 20, 24, 28, 32 bits).
  2. Large-scale deterministic verification of S_3 and S_4 CZ root finding, Sylvester resultant
     agreement, quadratic-formula cross-check, and curve/twist point-sum lifting.
  3. Throughput benchmarks: polynomial specialization (evals/sec), Cantor-Zassenhaus
     root-finding (calls/sec and roots/sec), and complexity scaling with prime bit-length
     (16..32 bits) and polynomial degree (d = 2, 4, 8, 16, 32).

Prints human-readable tables followed by a single valid JSON object on the final stdout line.
"""

from __future__ import annotations

import io
import json
import math
import random
import time
import unittest
from typing import Dict, List, Tuple

import test_semaev_cz
from semaev_cz import (
    cantor_zassenhaus_roots,
    expected_signed_sum_xs,
    lift_and_verify_zero_sum,
    make_random_curve,
    poly_eval,
    poly_from_roots,
    quadratic_roots_mod_p,
    semaev_s3_poly,
    semaev_s4_eval_sylvester,
    semaev_s4_poly,
    solve_s3_roots,
    solve_s4_roots,
)

PRIMES: List[Tuple[int, int]] = [
    (16, 65521),
    (20, 1048573),
    (24, 16777213),
    (28, 268435399),
    (30, 1073741789),
    (32, 4294967291),
]


def fit_power_law(xs: List[float], ys: List[float]) -> Tuple[float, float]:
    """Fit y ~ c * x^alpha in log-log space; return (alpha, r_squared)."""
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    n = len(xs)
    mx = sum(lx) / n
    my = sum(ly) / n
    sxx = sum((x - mx) ** 2 for x in lx)
    sxy = sum((x - mx) * (y - my) for x, y in zip(lx, ly))
    syy = sum((y - my) ** 2 for y in ly)
    alpha = sxy / sxx if sxx > 0 else 0.0
    r2 = (sxy * sxy) / (sxx * syy) if (sxx > 0 and syy > 0) else 1.0
    return alpha, r2


def fit_linear(xs: List[float], ys: List[float]) -> Tuple[float, float, float]:
    """Fit y = slope * x + intercept; return (slope, intercept, r_squared)."""
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    syy = sum((y - my) ** 2 for y in ys)
    slope = sxy / sxx if sxx > 0 else 0.0
    intercept = my - slope * mx
    r2 = (sxy * sxy) / (sxx * syy) if (sxx > 0 and syy > 0) else 1.0
    return slope, intercept, r2


def run_unit_tests() -> Dict[str, object]:
    loader = unittest.TestLoader()
    suite = loader.loadTestsFromModule(test_semaev_cz)
    buf = io.StringIO()
    runner = unittest.TextTestRunner(stream=buf, verbosity=1)
    result = runner.run(suite)
    passed = result.testsRun - len(result.failures) - len(result.errors)
    return {
        "unit_tests_run": result.testsRun,
        "unit_tests_passed": passed,
        "unit_tests_failed": len(result.failures) + len(result.errors),
        "unit_tests_ok": result.wasSuccessful(),
    }


def run_verification() -> Dict[str, object]:
    """Verify S_3 and S_4 CZ root-finding & lifting across 5 primes (3 curves each)."""
    rng = random.Random(20260066)
    s3_trials = 0
    s3_passed = 0
    s3_quad_matches = 0
    s3_roots_total = 0
    s3_lifts_verified = 0

    s4_trials = 0
    s4_passed = 0
    s4_sylvester_matches = 0
    s4_roots_total = 0
    s4_lifts_verified = 0

    arb_s4_checked = 0
    arb_s4_root_hist = {0: 0, 1: 0, 2: 0, 3: 0, 4: 0}
    arb_s4_curve_lifts = 0
    arb_s4_twist_lifts = 0
    all_lifts_valid = True

    per_prime_verif = []

    for bits, p in PRIMES:
        p_s3_roots = 0
        p_s4_roots = 0
        for _ in range(3):
            curve = make_random_curve(p, rng)
            twist, d = curve.quadratic_twist()

            # 100 on-curve S_3 trials per curve -> 300 per prime, 1500 total
            for _ in range(100):
                s3_trials += 1
                P1 = curve.random_point(rng)
                P2 = curve.random_point(rng)
                poly3, roots3 = solve_s3_roots(curve, P1[0], P2[0], rng=rng)
                if roots3 == quadratic_roots_mod_p(poly3, p):
                    s3_quad_matches += 1
                exp_xs = expected_signed_sum_xs(curve, [P1, P2])
                ok_trial = (roots3 == exp_xs)
                for r in roots3:
                    s3_roots_total += 1
                    p_s3_roots += 1
                    if poly_eval(poly3, r, p) != 0:
                        ok_trial = False
                        all_lifts_valid = False
                    w = lift_and_verify_zero_sum(curve, [P1[0], P2[0]], r)
                    if w is not None and curve.sum_points(w) is None:
                        s3_lifts_verified += 1
                    else:
                        ok_trial = False
                        all_lifts_valid = False
                if ok_trial:
                    s3_passed += 1

            # 60 on-curve S_4 trials per curve -> 180 per prime, 900 total
            for _ in range(60):
                s4_trials += 1
                P1 = curve.random_point(rng)
                P2 = curve.random_point(rng)
                P3 = curve.random_point(rng)
                poly4, roots4 = solve_s4_roots(curve, P1[0], P2[0], P3[0], rng=rng)
                # Cross-check against 4x4 Sylvester determinant at a test point
                test_x = roots4[0] if roots4 else rng.randrange(p)
                if poly_eval(poly4, test_x, p) == semaev_s4_eval_sylvester(
                    P1[0], P2[0], P3[0], test_x, curve.a, curve.b, p
                ):
                    s4_sylvester_matches += 1
                exp_xs = expected_signed_sum_xs(curve, [P1, P2, P3])
                ok_trial = (roots4 == exp_xs)
                for r in roots4:
                    s4_roots_total += 1
                    p_s4_roots += 1
                    if poly_eval(poly4, r, p) != 0:
                        ok_trial = False
                        all_lifts_valid = False
                    w = lift_and_verify_zero_sum(curve, [P1[0], P2[0], P3[0]], r)
                    if w is not None and curve.sum_points(w) is None:
                        s4_lifts_verified += 1
                    else:
                        ok_trial = False
                        all_lifts_valid = False
                if ok_trial:
                    s4_passed += 1

            # 40 arbitrary F_p^3 S_4 trials per curve -> 120 per prime, 600 total
            for _ in range(40):
                arb_s4_checked += 1
                x1, x2, x3 = rng.randrange(p), rng.randrange(p), rng.randrange(p)
                poly4, roots4 = solve_s4_roots(curve, x1, x2, x3, rng=rng)
                arb_s4_root_hist[len(roots4)] = arb_s4_root_hist.get(len(roots4), 0) + 1
                on_e = [curve.is_curve_x(x) for x in (x1, x2, x3)]
                for r in roots4:
                    if poly_eval(poly4, r, p) != 0:
                        all_lifts_valid = False
                    if all(on_e) and curve.is_curve_x(r):
                        w = lift_and_verify_zero_sum(curve, [x1, x2, x3], r)
                        if w is not None and curve.sum_points(w) is None:
                            arb_s4_curve_lifts += 1
                        else:
                            all_lifts_valid = False
                    elif not any(on_e) and not curve.is_curve_x(r):
                        wt = lift_and_verify_zero_sum(
                            twist,
                            [(d * x1) % p, (d * x2) % p, (d * x3) % p],
                            (d * r) % p,
                        )
                        if wt is not None and twist.sum_points(wt) is None:
                            arb_s4_twist_lifts += 1
                        else:
                            all_lifts_valid = False

        per_prime_verif.append({
            "bits": bits,
            "p": p,
            "s3_roots": p_s3_roots,
            "s4_roots": p_s4_roots,
        })

    return {
        "primes_tested": len(PRIMES),
        "s3_trials_total": s3_trials,
        "s3_trials_passed": s3_passed,
        "s3_roots_total": s3_roots_total,
        "s3_lifts_verified": s3_lifts_verified,
        "quadratic_crosscheck_matches": s3_quad_matches,
        "s4_trials_total": s4_trials,
        "s4_trials_passed": s4_passed,
        "s4_roots_total": s4_roots_total,
        "s4_lifts_verified": s4_lifts_verified,
        "sylvester_matches": s4_sylvester_matches,
        "arbitrary_s4_checked": arb_s4_checked,
        "arbitrary_s4_root_hist": arb_s4_root_hist,
        "arbitrary_s4_curve_lifts": arb_s4_curve_lifts,
        "arbitrary_s4_twist_lifts": arb_s4_twist_lifts,
        "all_lifts_valid": all_lifts_valid,
        "per_prime_verif": per_prime_verif,
    }


def run_benchmarks() -> Dict[str, object]:
    """Measure evaluation throughput, CZ root-finding throughput, and scaling in log(p) and degree."""
    rng = random.Random(20269999)
    n_eval_s3 = 20000
    n_eval_s4 = 10000
    n_cz_s3 = 800
    n_cz_s4 = 400
    n_cz_s4_arb = 400

    prime_bench = []

    for bits, p in PRIMES:
        curve = make_random_curve(p, rng)
        a, b = curve.a, curve.b

        # Pre-generate random on-curve x-coordinates for reproducible timed loops
        pts = [curve.random_point(rng) for _ in range(1200)]
        xs = [pt[0] for pt in pts]

        # 1. Specialization / evaluation throughput
        t0 = time.perf_counter()
        acc = 0
        for i in range(n_eval_s3):
            poly = semaev_s3_poly(xs[i % 1000], xs[(i + 1) % 1000], a, b, p)
            acc ^= len(poly)
        t_eval_s3 = time.perf_counter() - t0

        t0 = time.perf_counter()
        for i in range(n_eval_s4):
            poly = semaev_s4_poly(xs[i % 1000], xs[(i + 1) % 1000], xs[(i + 2) % 1000], a, b, p)
            acc ^= len(poly)
        t_eval_s4 = time.perf_counter() - t0

        # 2. Pre-build S_3 and S_4 polynomials for root-finding benchmarks
        s3_polys = [
            semaev_s3_poly(xs[i], xs[(i + 7) % 1200], a, b, p)
            for i in range(n_cz_s3)
        ]
        s4_polys = [
            semaev_s4_poly(xs[i], xs[(i + 11) % 1200], xs[(i + 23) % 1200], a, b, p)
            for i in range(n_cz_s4)
        ]
        arb_polys = [
            semaev_s4_poly(rng.randrange(p), rng.randrange(p), rng.randrange(p), a, b, p)
            for _ in range(n_cz_s4_arb)
        ]

        # Time S_3 via Cantor-Zassenhaus
        cz_rng_s3 = random.Random(7000 + bits)
        stats_s3: Dict[str, int] = {}
        s3_roots_found = 0
        t0 = time.perf_counter()
        for poly in s3_polys:
            rs = cantor_zassenhaus_roots(poly, p, rng=cz_rng_s3, stats=stats_s3)
            s3_roots_found += len(rs)
        t_cz_s3 = time.perf_counter() - t0

        # Time S_3 via direct quadratic formula (Tonelli-Shanks baseline)
        t0 = time.perf_counter()
        q_roots_found = 0
        for poly in s3_polys:
            q_roots_found += len(quadratic_roots_mod_p(poly, p))
        t_quad_s3 = time.perf_counter() - t0
        assert q_roots_found == s3_roots_found

        # Time S_4 (on-curve, fully splitting deg-4) via Cantor-Zassenhaus
        cz_rng_s4 = random.Random(8000 + bits)
        stats_s4: Dict[str, int] = {}
        s4_roots_found = 0
        t0 = time.perf_counter()
        for poly in s4_polys:
            rs = cantor_zassenhaus_roots(poly, p, rng=cz_rng_s4, stats=stats_s4)
            s4_roots_found += len(rs)
        t_cz_s4 = time.perf_counter() - t0

        # Time S_4 (arbitrary F_p^3 inputs, mixed splitting) via Cantor-Zassenhaus
        cz_rng_arb = random.Random(9000 + bits)
        stats_arb: Dict[str, int] = {}
        arb_roots_found = 0
        t0 = time.perf_counter()
        for poly in arb_polys:
            rs = cantor_zassenhaus_roots(poly, p, rng=cz_rng_arb, stats=stats_arb)
            arb_roots_found += len(rs)
        t_cz_arb = time.perf_counter() - t0

        prime_bench.append({
            "bits": bits,
            "p": p,
            "s3_evals_per_sec": round(n_eval_s3 / t_eval_s3, 1),
            "s4_evals_per_sec": round(n_eval_s4 / t_eval_s4, 1),
            "s3_cz_calls_per_sec": round(n_cz_s3 / t_cz_s3, 1),
            "s3_cz_roots_per_sec": round(s3_roots_found / t_cz_s3, 1),
            "s3_cz_us_per_call": round((t_cz_s3 / n_cz_s3) * 1e6, 2),
            "s3_quad_calls_per_sec": round(n_cz_s3 / t_quad_s3, 1),
            "s3_sq_ops_per_call": round(stats_s3.get("sq_ops", 0) / n_cz_s3, 2),
            "s3_cz_trials_per_call": round(stats_s3.get("cz_trials", 0) / n_cz_s3, 2),
            "s4_cz_calls_per_sec": round(n_cz_s4 / t_cz_s4, 1),
            "s4_cz_roots_per_sec": round(s4_roots_found / t_cz_s4, 1),
            "s4_cz_us_per_call": round((t_cz_s4 / n_cz_s4) * 1e6, 2),
            "s4_sq_ops_per_call": round(stats_s4.get("sq_ops", 0) / n_cz_s4, 2),
            "s4_cz_trials_per_call": round(stats_s4.get("cz_trials", 0) / n_cz_s4, 2),
            "s4_arb_calls_per_sec": round(n_cz_s4_arb / t_cz_arb, 1),
            "s4_arb_roots_found": arb_roots_found,
            "s4_arb_sq_ops_per_call": round(stats_arb.get("sq_ops", 0) / n_cz_s4_arb, 2),
        })

    # 3. Degree-scaling benchmark at p_24 and p_32 across d in {2, 4, 8, 16, 32, 64}
    degree_bench: Dict[str, List[Dict[str, object]]] = {}
    degree_fits: Dict[str, Dict[str, float]] = {}
    degrees = [2, 4, 8, 16, 32, 64]
    trials_by_deg = {2: 300, 4: 200, 8: 100, 16: 40, 32: 15, 64: 6}

    for bits, p in [(24, 16777213), (32, 4294967291)]:
        rows = []
        for deg in degrees:
            n_tr = trials_by_deg[deg]
            polys = []
            for _ in range(n_tr):
                rset = set()
                while len(rset) < deg:
                    rset.add(rng.randrange(p))
                polys.append(poly_from_roots(sorted(rset), p))
            cz_rng = random.Random(11000 + bits * 100 + deg)
            st: Dict[str, int] = {}
            total_roots = 0
            t0 = time.perf_counter()
            for poly in polys:
                rs = cantor_zassenhaus_roots(poly, p, rng=cz_rng, stats=st)
                total_roots += len(rs)
            dt = time.perf_counter() - t0
            assert total_roots == n_tr * deg
            rows.append({
                "deg": deg,
                "calls": n_tr,
                "us_per_call": round((dt / n_tr) * 1e6, 2),
                "calls_per_sec": round(n_tr / dt, 1),
                "roots_per_sec": round(total_roots / dt, 1),
                "sq_ops_per_call": round(st.get("sq_ops", 0) / n_tr, 2),
                "cz_trials_per_call": round(st.get("cz_trials", 0) / n_tr, 2),
            })
        alpha, r2 = fit_power_law(
            [float(r["deg"]) for r in rows],
            [float(r["us_per_call"]) for r in rows],
        )
        # High-degree regime d in {8, 16, 32, 64} (approaching asymptotic O(d^2))
        alpha_hi, r2_hi = fit_power_law(
            [float(r["deg"]) for r in rows[2:]],
            [float(r["us_per_call"]) for r in rows[2:]],
        )
        # Local doubling exponent from d=32 to d=64
        local_32_64 = math.log(float(rows[-1]["us_per_call"]) / float(rows[-2]["us_per_call"])) / math.log(2.0)
        degree_bench[f"{bits}bit"] = rows
        degree_fits[f"{bits}bit"] = {
            "alpha_all": round(alpha, 3),
            "r2_all": round(r2, 4),
            "alpha_d8_to_64": round(alpha_hi, 3),
            "r2_d8_to_64": round(r2_hi, 4),
            "local_alpha_32_to_64": round(local_32_64, 3),
        }

    # 4. Prime bit-length scaling fits (us/call vs b = log2(p))
    # Separate single-limb CPython regime (16..30 bits, p < 2^30) from full 16..32 bits
    bs_all = [float(r["bits"]) for r in prime_bench]
    bs_1limb = [float(r["bits"]) for r in prime_bench if r["bits"] <= 30]
    s3_us_1limb = [float(r["s3_cz_us_per_call"]) for r in prime_bench if r["bits"] <= 30]
    s4_us_1limb = [float(r["s4_cz_us_per_call"]) for r in prime_bench if r["bits"] <= 30]

    s3_slope_1l, _, s3_r2_1l = fit_linear(bs_1limb, s3_us_1limb)
    s4_slope_1l, _, s4_r2_1l = fit_linear(bs_1limb, s4_us_1limb)
    s3_sq_slope, _, s3_sq_r2 = fit_linear(bs_all, [float(r["s3_sq_ops_per_call"]) for r in prime_bench])
    s4_sq_slope, _, s4_sq_r2 = fit_linear(bs_all, [float(r["s4_sq_ops_per_call"]) for r in prime_bench])

    bit_scaling = {
        "s3_us_per_bit_16_to_30": round(s3_slope_1l, 2),
        "s3_r2_16_to_30": round(s3_r2_1l, 4),
        "s4_us_per_bit_16_to_30": round(s4_slope_1l, 2),
        "s4_r2_16_to_30": round(s4_r2_1l, 4),
        "s3_sq_ops_per_bit_16_to_32": round(s3_sq_slope, 3),
        "s3_sq_ops_r2": round(s3_sq_r2, 4),
        "s4_sq_ops_per_bit_16_to_32": round(s4_sq_slope, 3),
        "s4_sq_ops_r2": round(s4_sq_r2, 4),
    }

    return {
        "prime_bench": prime_bench,
        "degree_bench": degree_bench,
        "degree_fits": degree_fits,
        "bit_scaling": bit_scaling,
    }


def main() -> None:
    t_start = time.perf_counter()

    ut = run_unit_tests()
    verif = run_verification()
    bench = run_benchmarks()

    elapsed_s = round(time.perf_counter() - t_start, 3)

    print("=== T-0066: Semaev S_3 & S_4 Cantor-Zassenhaus Pipeline ===")
    print(
        f"Unit tests: {ut['unit_tests_passed']}/{ut['unit_tests_run']} passed "
        f"(failed={ut['unit_tests_failed']})"
    )
    print(
        f"S_3 verification: {verif['s3_trials_passed']}/{verif['s3_trials_total']} trials passed, "
        f"{verif['s3_lifts_verified']}/{verif['s3_roots_total']} curve lifts verified, "
        f"quad cross-check {verif['quadratic_crosscheck_matches']}/{verif['s3_trials_total']}"
    )
    print(
        f"S_4 verification: {verif['s4_trials_passed']}/{verif['s4_trials_total']} trials passed, "
        f"{verif['s4_lifts_verified']}/{verif['s4_roots_total']} curve lifts verified, "
        f"Sylvester cross-check {verif['sylvester_matches']}/{verif['s4_trials_total']}"
    )
    print(
        f"Arbitrary S_4 (F_p^3): {verif['arbitrary_s4_checked']} checked, "
        f"root-count hist={verif['arbitrary_s4_root_hist']}, "
        f"E lifts={verif['arbitrary_s4_curve_lifts']}, twist lifts={verif['arbitrary_s4_twist_lifts']}"
    )

    print("\n--- Prime Bit-Length Throughput Benchmark (16..32 bits) ---")
    print(
        f"{'bits':>4} {'prime':>11} | {'S3 eval/s':>10} {'S4 eval/s':>10} | "
        f"{'S3 call/s':>9} {'S3 root/s':>9} {'S3 us':>7} {'S3 qd/s':>9} | "
        f"{'S4 call/s':>9} {'S4 root/s':>9} {'S4 us':>7} {'S4 arb/s':>9} | {'S4 sq/c':>7}"
    )
    for r in bench["prime_bench"]:
        print(
            f"{r['bits']:>4} {r['p']:>11} | {r['s3_evals_per_sec']:>10.1f} {r['s4_evals_per_sec']:>10.1f} | "
            f"{r['s3_cz_calls_per_sec']:>9.1f} {r['s3_cz_roots_per_sec']:>9.1f} {r['s3_cz_us_per_call']:>7.1f} {r['s3_quad_calls_per_sec']:>9.1f} | "
            f"{r['s4_cz_calls_per_sec']:>9.1f} {r['s4_cz_roots_per_sec']:>9.1f} {r['s4_cz_us_per_call']:>7.1f} {r['s4_arb_calls_per_sec']:>9.1f} | "
            f"{r['s4_sq_ops_per_call']:>7.1f}"
        )

    print("\n--- Degree Scaling Benchmark (Completely Split Polynomials) ---")
    for label, rows in bench["degree_bench"].items():
        fit = bench["degree_fits"][label]
        print(
            f"[{label}] power-law fit T(d) ~ d^{fit['alpha_all']} (R^2={fit['r2_all']}); "
            f"d=8..64: d^{fit['alpha_d8_to_64']} (R^2={fit['r2_d8_to_64']}); "
            f"local 32->64: d^{fit['local_alpha_32_to_64']}"
        )
        for r in rows:
            print(
                f"  deg={r['deg']:>2}: {r['us_per_call']:>8.1f} us/call | "
                f"{r['calls_per_sec']:>7.1f} calls/s | {r['roots_per_sec']:>8.1f} roots/s | "
                f"sq_ops={r['sq_ops_per_call']:>6.1f} | cz_trials={r['cz_trials_per_call']:>5.2f}"
            )

    print(f"\nBit-length scaling: {bench['bit_scaling']}")
    print(f"Total elapsed: {elapsed_s}s\n")

    b32 = bench["prime_bench"][-1]
    b16 = bench["prime_bench"][0]
    ok = (
        bool(ut["unit_tests_ok"])
        and verif["s3_trials_passed"] == verif["s3_trials_total"]
        and verif["s4_trials_passed"] == verif["s4_trials_total"]
        and verif["s3_lifts_verified"] == verif["s3_roots_total"]
        and verif["s4_lifts_verified"] == verif["s4_roots_total"]
        and verif["sylvester_matches"] == verif["s4_trials_total"]
        and verif["quadratic_crosscheck_matches"] == verif["s3_trials_total"]
        and bool(verif["all_lifts_valid"])
    )

    final_summary = {
        "ok": ok,
        "primes_tested": verif["primes_tested"],
        "unit_tests_passed": ut["unit_tests_passed"],
        "unit_tests_failed": ut["unit_tests_failed"],
        "s3_trials_passed": verif["s3_trials_passed"],
        "s4_trials_passed": verif["s4_trials_passed"],
        "s3_lifts_verified": verif["s3_lifts_verified"],
        "s4_lifts_verified": verif["s4_lifts_verified"],
        "sylvester_matches": verif["sylvester_matches"],
        "quadratic_crosscheck_matches": verif["quadratic_crosscheck_matches"],
        "arbitrary_s4_checked": verif["arbitrary_s4_checked"],
        "all_lifts_valid": verif["all_lifts_valid"],
        "s3_roots_per_sec_16bit": b16["s3_cz_roots_per_sec"],
        "s4_roots_per_sec_16bit": b16["s4_cz_roots_per_sec"],
        "s3_roots_per_sec_32bit": b32["s3_cz_roots_per_sec"],
        "s4_roots_per_sec_32bit": b32["s4_cz_roots_per_sec"],
        "s3_calls_per_sec_32bit": b32["s3_cz_calls_per_sec"],
        "s4_calls_per_sec_32bit": b32["s4_cz_calls_per_sec"],
        "s3_evals_per_sec_32bit": b32["s3_evals_per_sec"],
        "s4_evals_per_sec_32bit": b32["s4_evals_per_sec"],
        "degree_scaling_alpha_32bit": bench["degree_fits"]["32bit"]["alpha_d8_to_64"],
        "elapsed_s": elapsed_s,
    }
    print(json.dumps(final_summary, sort_keys=True))


if __name__ == "__main__":
    main()
