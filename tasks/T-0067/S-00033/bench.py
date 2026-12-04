#!/usr/bin/env python3
"""T-0067: Negation-map DP Pollard rho vs plain DP Pollard rho on cofactor-5 curves (20-36 bits).

Combines the verified negation-map fruitless-cycle handling from T-0003 (S-00012)
with distinguished-point collision storage, benchmarked against plain r-adding DP
Pollard rho following the T-0056 methodology:
  - Identical planted cofactor-5 targets across b = 20..36 bits
  - Separate setup vs main group-op counters (verification k*P = Q uncounted)
  - OLS + cluster-bootstrap fit of log2(ops) = log2(c) + alpha * b
  - Paired geometric-mean speedup ratios and fruitless-cycle escape accounting

Last stdout line is always a deterministic JSON summary object.
"""

import argparse
import json
import math
import random
import statistics
import time

from curvegen import plant, planted_curve, validate_structure
from ec import Curve, is_prime
from solvers import negmap_dp_rho, plain_dp_rho


def seeded(*parts) -> random.Random:
    return random.Random("|".join(str(x) for x in parts))


def build_targets(bits_list, curves_per_bit: int, targets_per_curve: int, seed: str):
    targets = []
    for b in bits_list:
        for c in range(curves_per_bit):
            rng = seeded(seed, "curve", b, c)
            E, P, n = planted_curve(b, rng, cofactor=5)
            for t in range(targets_per_curve):
                tg = plant(E, P, n, seeded(seed, "k", b, c, t), label=f"b{b}-c{c}-t{t}")
                tg.meta.update(bits=b, curve=f"b{b}-c{c}")
                targets.append(tg)
    return targets


def run_selftests() -> dict:
    """Unit tests verifying EC arithmetic, cofactor-5 curvegen, and solver invariants."""
    rng = seeded("T-0067-selftest")

    # 1. Naive Legendre order matches BSGS group_order on 10 small cofactor-5 curves (12-16 bits)
    naive_checked = 0
    for bits in (12, 13, 14, 15, 16):
        for _ in range(2):
            E, P, n = planted_curve(bits, rng, cofactor=5)
            naive_n = E.naive_order()
            assert naive_n == 5 * n, f"naive order {naive_n} != 5*{n}"
            assert E.on_curve(P) and P is not None
            with E.uncounted():
                assert E.mul(n, P) is None
                assert E.mul(n - 1, P) == E.neg(P)
                # Associativity & Shamir mul2 cross-check
                R1 = E.random_point(rng)
                R2 = E.random_point(rng)
                assert E.add(E.add(P, R1), R2) == E.add(P, E.add(R1, R2))
                a1, a2 = rng.randrange(1, n), rng.randrange(1, n)
                assert E.mul2(a1, P, a2, R1) == E.add(E.mul(a1, P), E.mul(a2, R1))
            naive_checked += 1

    # 2. Structural validation across 20, 24, 28, 32, 36 bits
    struct_checked = 0
    for bits in (20, 24, 28, 32, 36):
        E, P, n = planted_curve(bits, rng, cofactor=5)
        assert E.p.bit_length() == bits
        checks = validate_structure(E, P, n, 5, rng, full_order=True)
        assert all(checks.values()), f"structural check failed at {bits} bits: {checks}"
        struct_checked += 1

    # 3. Exact op-accounting identity and k*P = Q verification on small cofactor-5 targets
    accounting_checked = 0
    for bits in (16, 18, 20):
        E, P, n = planted_curve(bits, rng, cofactor=5)
        for t in range(4):
            tg = plant(E, P, n, rng, label=f"test-{bits}-{t}")
            for name, fn in (("plain", plain_dp_rho), ("negmap", negmap_dp_rho)):
                E.reset_counts()
                k, st = fn(E, tg.P, tg.Q, tg.n, seeded("test", name, bits, t))
                with E.uncounted():
                    assert E.mul(k % tg.n, tg.P) == tg.Q
                    assert k % tg.n == tg.k
                if st["restarts"] == 0:
                    if name == "plain":
                        assert E.ops["main"] == st["walk_steps"], (
                            f"plain op mismatch: {E.ops['main']} vs {st['walk_steps']}"
                        )
                    else:
                        expected_main = (
                            st["base_steps"]
                            + st["lookahead_retries"]
                            + st["rewalk_ops"]
                            + st["escape_doublings"]
                        )
                        assert E.ops["main"] == expected_main, (
                            f"negmap op mismatch: {E.ops['main']} vs {expected_main}"
                        )
                accounting_checked += 1

    return {
        "passed": True,
        "naive_order_curves_checked": naive_checked,
        "structural_curves_checked": struct_checked,
        "op_accounting_solves_checked": accounting_checked,
    }


def _ols(xs, ys):
    nobs = len(xs)
    mx = statistics.fmean(xs)
    my = statistics.fmean(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    alpha = sxy / sxx
    beta0 = my - alpha * mx
    resid = [y - beta0 - alpha * x for x, y in zip(xs, ys)]
    s2 = sum(e * e for e in resid) / (nobs - 2)
    se_alpha = math.sqrt(s2 / sxx)
    se_beta0 = math.sqrt(s2 * (1.0 / nobs + mx * mx / sxx))
    return beta0, alpha, se_beta0, se_alpha, s2, resid


def _cluster_indices(rows, xkey="bits"):
    """Group row indices by (xkey -> curve -> [row_idx, ...]) for cluster bootstrap."""
    clusters = {}
    for idx, r in enumerate(rows):
        clusters.setdefault(r[xkey], {}).setdefault(r["curve"], []).append(idx)
    return clusters


def fit_power_law(rows, metric: str = "ops_main", xkey: str = "bits", n_boot: int = 1000, seed: int = 0):
    xs = [float(r[xkey]) for r in rows]
    ys = [math.log2(max(float(r[metric]), 1e-12)) for r in rows]
    beta0, alpha, se_beta0, se_alpha, s2, resid = _ols(xs, ys)

    clusters = _cluster_indices(rows, xkey="bits")
    rng = random.Random(seed)
    boot_a = []
    boot_b0 = []
    for _ in range(n_boot):
        bx, by = [], []
        for groups in clusters.values():
            keys = list(groups)
            for _ in keys:
                for idx in groups[rng.choice(keys)]:
                    bx.append(xs[idx])
                    by.append(ys[idx])
        b0, a1, _, _, _, _ = _ols(bx, by)
        boot_b0.append(b0)
        boot_a.append(a1)

    boot_a_s = sorted(boot_a)
    boot_b0_s = sorted(boot_b0)
    lo = int(0.025 * n_boot)
    hi = min(n_boot - 1, int(0.975 * n_boot))
    return {
        "metric": metric,
        "xkey": xkey,
        "alpha": round(alpha, 5),
        "alpha_ols_se": round(se_alpha, 5),
        "alpha_boot_se": round(statistics.stdev(boot_a), 5),
        "alpha_ci95_boot": [round(boot_a_s[lo], 5), round(boot_a_s[hi], 5)],
        "log2_c": round(beta0, 5),
        "log2_c_ols_se": round(se_beta0, 5),
        "log2_c_ci95_boot": [round(boot_b0_s[lo], 5), round(boot_b0_s[hi], 5)],
        "c": round(2.0 ** beta0, 5),
        "resid_sd_log2": round(math.sqrt(s2), 5),
    }


def paired_comparison(plain_rows, neg_rows, metric: str = "ops_main", n_boot: int = 1000, seed: int = 1):
    """Paired plain/negmap geometric-mean speedup and delta_alpha with cluster bootstrap 95% CIs."""
    assert len(plain_rows) == len(neg_rows)
    xs = [float(r["bits"]) for r in plain_rows]
    yp = [math.log2(max(float(r[metric]), 1e-12)) for r in plain_rows]
    yn = [math.log2(max(float(r[metric]), 1e-12)) for r in neg_rows]
    log2_ratios = [a - b for a, b in zip(yp, yn)]

    mean_lr = statistics.fmean(log2_ratios)
    geo_speedup = 2.0 ** mean_lr
    _, ap, _, _, _, _ = _ols(xs, yp)
    _, an, _, _, _, _ = _ols(xs, yn)
    delta_alpha = an - ap

    clusters = _cluster_indices(plain_rows, xkey="bits")
    rng = random.Random(seed)
    boot_speedups = []
    boot_da = []
    for _ in range(n_boot):
        bx, byp, byn, blr = [], [], [], []
        for groups in clusters.values():
            keys = list(groups)
            for _ in keys:
                for idx in groups[rng.choice(keys)]:
                    bx.append(xs[idx])
                    byp.append(yp[idx])
                    byn.append(yn[idx])
                    blr.append(log2_ratios[idx])
        boot_speedups.append(2.0 ** statistics.fmean(blr))
        _, bap, _, _, _, _ = _ols(bx, byp)
        _, ban, _, _, _, _ = _ols(bx, byn)
        boot_da.append(ban - bap)

    bs = sorted(boot_speedups)
    bda = sorted(boot_da)
    lo = int(0.025 * n_boot)
    hi = min(n_boot - 1, int(0.975 * n_boot))
    return {
        "metric": metric,
        "geo_mean_speedup": round(geo_speedup, 4),
        "speedup_ci95_boot": [round(bs[lo], 4), round(bs[hi], 4)],
        "log2_ratio_sd": round(statistics.stdev(log2_ratios), 4),
        "delta_alpha_neg_minus_plain": round(delta_alpha, 5),
        "delta_alpha_ci95_boot": [round(bda[lo], 5), round(bda[hi], 5)],
    }


def run_one(name: str, fn, tg, rng) -> dict:
    E = tg.curve
    E.reset_counts()
    t0 = time.perf_counter()
    k, st = fn(E, tg.P, tg.Q, tg.n, rng)
    wall_s = time.perf_counter() - t0
    ops_main = E.ops["main"]
    ops_setup = E.ops["setup"]
    with E.uncounted():
        kp_eq_q = E.mul(k % tg.n, tg.P) == tg.Q
    correct = kp_eq_q and (k % tg.n == tg.k)
    return {
        "solver": name,
        "label": tg.label,
        "bits": tg.meta["bits"],
        "curve": tg.meta["curve"],
        "p": tg.p,
        "n": tg.n,
        "log2n": math.log2(tg.n),
        "k": k % tg.n,
        "correct": correct,
        "ops_main": ops_main,
        "ops_setup": ops_setup,
        "ops_total": ops_main + ops_setup,
        "walk_steps": st["walk_steps"],
        "wall_s": wall_s,
        "dp_stored": st["dp_stored"],
        "restarts": st["restarts"],
        "solve_via": st["solve_via"],
        "theta": st["theta"],
        "fruitless_escapes": st["fruitless_escapes"],
        "dp_fruitless_escapes": st.get("dp_fruitless_escapes", 0),
        "lookahead_retries": st["lookahead_retries"],
        "rewalk_ops": st["rewalk_ops"],
        "escape_doublings": st["escape_doublings"],
        "escaped_cycle_lengths": st.get("escaped_cycle_lengths", {}),
    }


def per_bit_summary(plain_rows, neg_rows, bits_list):
    table = []
    for b in bits_list:
        pr = [r for r in plain_rows if r["bits"] == b]
        nr = [r for r in neg_rows if r["bits"] == b]
        p_ops = [r["ops_main"] for r in pr]
        n_ops = [r["ops_main"] for r in nr]
        n_steps = [r["walk_steps"] for r in nr]
        p_norm = [r["ops_main"] / math.sqrt(math.pi * r["n"] / 2.0) for r in pr]
        n_ops_norm = [r["ops_main"] / math.sqrt(math.pi * r["n"] / 4.0) for r in nr]
        n_steps_norm = [r["walk_steps"] / math.sqrt(math.pi * r["n"] / 4.0) for r in nr]
        geo_ops_speedup = 2.0 ** statistics.fmean(
            math.log2(p["ops_main"]) - math.log2(q["ops_main"]) for p, q in zip(pr, nr)
        )
        geo_steps_speedup = 2.0 ** statistics.fmean(
            math.log2(p["walk_steps"]) - math.log2(q["walk_steps"]) for p, q in zip(pr, nr)
        )
        escapes = sum(r["fruitless_escapes"] for r in nr)
        retries = sum(r["lookahead_retries"] for r in nr)
        tot_steps = sum(n_steps)
        tot_ops = sum(n_ops)
        table.append({
            "bits": b,
            "targets": len(pr),
            "theta": pr[0]["theta"],
            "plain_mean_ops": round(statistics.fmean(p_ops), 1),
            "plain_geo_ops": round(2.0 ** statistics.fmean(math.log2(x) for x in p_ops), 1),
            "plain_ops_over_sqrt_pi_n_2": round(statistics.fmean(p_norm), 4),
            "neg_mean_ops": round(statistics.fmean(n_ops), 1),
            "neg_geo_ops": round(2.0 ** statistics.fmean(math.log2(x) for x in n_ops), 1),
            "neg_mean_steps": round(statistics.fmean(n_steps), 1),
            "neg_ops_over_sqrt_pi_n_4": round(statistics.fmean(n_ops_norm), 4),
            "neg_steps_over_sqrt_pi_n_4": round(statistics.fmean(n_steps_norm), 4),
            "neg_ops_per_step": round(tot_ops / max(tot_steps, 1), 4),
            "geo_speedup_ops": round(geo_ops_speedup, 4),
            "geo_speedup_steps": round(geo_steps_speedup, 4),
            "fruitless_escapes": escapes,
            "steps_per_escape": round(tot_steps / escapes, 1) if escapes else None,
            "lookahead_retries": retries,
            "plain_mean_dp": round(statistics.fmean(r["dp_stored"] for r in pr), 1),
            "neg_mean_dp": round(statistics.fmean(r["dp_stored"] for r in nr), 1),
        })
    return table


def main():
    ap = argparse.ArgumentParser(description="T-0067: Negation-map DP Pollard rho benchmark on cofactor-5 curves")
    ap.add_argument("--bits", default="20:36:2", help="lo:hi:step bit lengths (default 20:36:2)")
    ap.add_argument("--curves-per-bit", type=int, default=6)
    ap.add_argument("--targets-per-curve", type=int, default=4)
    ap.add_argument("--seed", default="T-0067")
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--full-json", default="", help="optional path to write full detailed JSON")
    args = ap.parse_args()

    lo, hi, step = (int(x) for x in args.bits.split(":"))
    bits_list = list(range(lo, hi + 1, step))

    t_start = time.perf_counter()
    selftest = run_selftests()

    t_gen0 = time.perf_counter()
    targets = build_targets(bits_list, args.curves_per_bit, args.targets_per_curve, args.seed)
    gen_s = time.perf_counter() - t_gen0

    plain_rows = []
    neg_rows = []
    for tg in targets:
        rp = run_one("plain_dp_rho", plain_dp_rho, tg, seeded(args.seed, "plain", tg.label))
        if not rp["correct"]:
            raise AssertionError(f"plain_dp_rho failed k*P=Q on {tg.label}")
        plain_rows.append(rp)

        rn = run_one("negmap_dp_rho", negmap_dp_rho, tg, seeded(args.seed, "negmap", tg.label))
        if not rn["correct"]:
            raise AssertionError(f"negmap_dp_rho failed k*P=Q on {tg.label}")
        neg_rows.append(rn)

    total_s = time.perf_counter() - t_start

    # Power-law fits (bits and log2n)
    fits = {
        "plain_ops_main": fit_power_law(plain_rows, "ops_main", "bits", args.boot, seed=101),
        "negmap_ops_main": fit_power_law(neg_rows, "ops_main", "bits", args.boot, seed=102),
        "negmap_walk_steps": fit_power_law(neg_rows, "walk_steps", "bits", args.boot, seed=103),
        "plain_ops_total": fit_power_law(plain_rows, "ops_total", "bits", args.boot, seed=104),
        "negmap_ops_total": fit_power_law(neg_rows, "ops_total", "bits", args.boot, seed=105),
        "plain_wall_s": fit_power_law(plain_rows, "wall_s", "bits", args.boot, seed=106),
        "negmap_wall_s": fit_power_law(neg_rows, "wall_s", "bits", args.boot, seed=107),
        "plain_ops_main_log2n": fit_power_law(plain_rows, "ops_main", "log2n", args.boot, seed=108),
        "negmap_ops_main_log2n": fit_power_law(neg_rows, "ops_main", "log2n", args.boot, seed=109),
    }

    paired = {
        "ops_main": paired_comparison(plain_rows, neg_rows, "ops_main", args.boot, seed=201),
        "walk_steps": paired_comparison(plain_rows, neg_rows, "walk_steps", args.boot, seed=202),
        "ops_total": paired_comparison(plain_rows, neg_rows, "ops_total", args.boot, seed=203),
        "wall_s": paired_comparison(plain_rows, neg_rows, "wall_s", args.boot, seed=204),
    }

    # Aggregate cycle-escape & overhead stats
    total_neg_steps = sum(r["walk_steps"] for r in neg_rows)
    total_neg_ops = sum(r["ops_main"] for r in neg_rows)
    total_escapes = sum(r["fruitless_escapes"] for r in neg_rows)
    total_dp_escapes = sum(r["dp_fruitless_escapes"] for r in neg_rows)
    total_retries = sum(r["lookahead_retries"] for r in neg_rows)
    total_rewalk_ops = sum(r["rewalk_ops"] for r in neg_rows)
    total_escape_doublings = sum(r["escape_doublings"] for r in neg_rows)
    cycle_hist = {}
    for r in neg_rows:
        for dlen, cnt in r["escaped_cycle_lengths"].items():
            cycle_hist[dlen] = cycle_hist.get(dlen, 0) + cnt
    cycle_hist_sorted = {str(k): cycle_hist[k] for k in sorted(cycle_hist)}

    plain_solve_modes = {}
    neg_solve_modes = {}
    for r in plain_rows:
        plain_solve_modes[r["solve_via"]] = plain_solve_modes.get(r["solve_via"], 0) + 1
    for r in neg_rows:
        neg_solve_modes[r["solve_via"]] = neg_solve_modes.get(r["solve_via"], 0) + 1

    per_bit = per_bit_summary(plain_rows, neg_rows, bits_list)

    # Pooled normalized constants (equal weight per bit size)
    pooled_plain_norm = statistics.fmean(row["plain_ops_over_sqrt_pi_n_2"] for row in per_bit)
    pooled_neg_ops_norm = statistics.fmean(row["neg_ops_over_sqrt_pi_n_4"] for row in per_bit)
    pooled_neg_steps_norm = statistics.fmean(row["neg_steps_over_sqrt_pi_n_4"] for row in per_bit)

    full_results = {
        "seed": args.seed,
        "bits": bits_list,
        "curves_per_bit": args.curves_per_bit,
        "targets_per_curve": args.targets_per_curve,
        "total_targets": len(targets),
        "all_verified": all(r["correct"] for r in plain_rows) and all(r["correct"] for r in neg_rows),
        "selftest": selftest,
        "timing_s": {"curvegen": round(gen_s, 3), "total": round(total_s, 3)},
        "fits": fits,
        "paired": paired,
        "pooled_constants": {
            "plain_ops_over_sqrt_pi_n_2": round(pooled_plain_norm, 4),
            "neg_ops_over_sqrt_pi_n_4": round(pooled_neg_ops_norm, 4),
            "neg_steps_over_sqrt_pi_n_4": round(pooled_neg_steps_norm, 4),
            "neg_ops_per_step": round(total_neg_ops / total_neg_steps, 4),
        },
        "fruitless_cycle_stats": {
            "total_fruitless_escapes": total_escapes,
            "dp_fruitless_escapes": total_dp_escapes,
            "total_lookahead_retries": total_retries,
            "total_rewalk_ops": total_rewalk_ops,
            "total_escape_doublings": total_escape_doublings,
            "total_neg_walk_steps": total_neg_steps,
            "total_neg_ops_main": total_neg_ops,
            "steps_per_escape": round(total_neg_steps / total_escapes, 2) if total_escapes else None,
            "retries_per_step": round(total_retries / total_neg_steps, 5),
            "escaped_cycle_length_histogram": cycle_hist_sorted,
            "plain_restarts": sum(r["restarts"] for r in plain_rows),
            "neg_restarts": sum(r["restarts"] for r in neg_rows),
            "plain_solve_modes": plain_solve_modes,
            "neg_solve_modes": neg_solve_modes,
        },
        "per_bit": per_bit,
    }

    if args.full_json:
        with open(args.full_json, "w") as f:
            json.dump(full_results, f, indent=2)

    if not args.quiet:
        print(f"T-0067 benchmark complete in {total_s:.2f}s (curvegen {gen_s:.2f}s), {len(targets)} identical targets")
        print(f"Plain DP rho : alpha={fits['plain_ops_main']['alpha']:.5f} (95% boot CI {fits['plain_ops_main']['alpha_ci95_boot']})")
        print(f"Negmap DP rho: alpha={fits['negmap_ops_main']['alpha']:.5f} (95% boot CI {fits['negmap_ops_main']['alpha_ci95_boot']})")
        print(f"Geo speedup (ops_main)  : {paired['ops_main']['geo_mean_speedup']:.4f}x (95% CI {paired['ops_main']['speedup_ci95_boot']})")
        print(f"Geo speedup (walk_steps): {paired['walk_steps']['geo_mean_speedup']:.4f}x (95% CI {paired['walk_steps']['speedup_ci95_boot']})")
        print(f"Delta alpha (neg-plain) : {paired['ops_main']['delta_alpha_neg_minus_plain']:+.5f} (95% CI {paired['ops_main']['delta_alpha_ci95_boot']})")
        print(f"Fruitless escapes: {total_escapes} (1 per {total_neg_steps / max(total_escapes, 1):.1f} steps), lookahead retries: {total_retries}")

    # Deterministic final JSON line (no wall-clock fields so sandbox reproduction matches exactly)
    repro_line = {
        "all_verified": full_results["all_verified"],
        "selftest_passed": selftest["passed"],
        "total_targets": len(targets),
        "alpha_plain": fits["plain_ops_main"]["alpha"],
        "alpha_plain_ci95": fits["plain_ops_main"]["alpha_ci95_boot"],
        "alpha_negmap": fits["negmap_ops_main"]["alpha"],
        "alpha_negmap_ci95": fits["negmap_ops_main"]["alpha_ci95_boot"],
        "alpha_negmap_steps": fits["negmap_walk_steps"]["alpha"],
        "delta_alpha": paired["ops_main"]["delta_alpha_neg_minus_plain"],
        "geo_speedup_ops": paired["ops_main"]["geo_mean_speedup"],
        "geo_speedup_ops_ci95": paired["ops_main"]["speedup_ci95_boot"],
        "geo_speedup_steps": paired["walk_steps"]["geo_mean_speedup"],
        "geo_speedup_steps_ci95": paired["walk_steps"]["speedup_ci95_boot"],
        "fruitless_escapes": total_escapes,
        "lookahead_retries": total_retries,
        "neg_ops_per_step": full_results["pooled_constants"]["neg_ops_per_step"],
    }
    print(json.dumps(repro_line, sort_keys=True))


if __name__ == "__main__":
    main()
