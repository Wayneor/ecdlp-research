"""
main.py -- T-0009 experiment driver.

Measures Semaev point-decomposition success probability and cost on
cofactor-5 prime-field curves for m = 2 and m = 3, builds a total-work
cost model (relation collection + sparse linear algebra), validates the
full index-calculus pipeline end-to-end on a small curve, benchmarks
Pollard rho on the SAME curves, and fits the growth exponent alpha in
cost ~ c * 2^(alpha * b).

Deterministic: all randomness is seeded from --seed.

Usage:
    python3 main.py                 # full experiment, prints table + JSON
    python3 main.py --quick         # fast subset
    python3 main.py --reproduce     # stable booleans for automated checking
"""
import argparse, json, math, time, random
from eccore import Curve, gen_cofactor5_curve, is_prime
from semaev import (property_test, build_factor_base, decompose_m2,
                    decompose_m3, s3_third_roots)
from dlp import pollard_rho_dlp, solve_mod_r

CURVE_SEED = 1   # curves are generated deterministically, independent of run seed


# --------------------------------------------------------------------------
def get_curve(bits):
    cur = gen_cofactor5_curve(bits, seed=CURVE_SEED)
    C = Curve(cur["p"], cur["a"], cur["b"])
    return cur, C

def fb_of_target_size(C, target):
    """Factor base of exactly `target` x-coords (smallest x), growing B as needed."""
    B = max(4, 2 * target + 8)
    while True:
        fb_list, fb_set, rep = build_factor_base(C, B)
        if len(fb_list) >= target:
            break
        B *= 2
    fb_list = fb_list[:target]
    fb_set = set(fb_list)
    rep = {x: rep[x] for x in fb_list}
    return fb_list, fb_set, rep, B


# --------------------------------------------------------------------------
def run_property_test(bits_list, seed):
    rng = random.Random(seed ^ 0xA5)
    allpass = True
    detail = {}
    for bits in bits_list:
        cur, C = get_curve(bits)
        res = property_test(C, rng, trials=200)
        ok = all(o == t and t > 0 for o, t in res.values())
        allpass &= ok
        detail[bits] = {k: list(v) for k, v in res.items()}
    return allpass, detail


# --------------------------------------------------------------------------
def run_e2e_dlp(bits, m, seed):
    """Full Semaev index calculus solving one real ECDLP; validate vs planted k."""
    rng = random.Random(seed ^ 0x5E2)
    cur, C = get_curve(bits)
    r, G, k_true, P_target = cur["r"], cur["G"], cur["k_planted"], cur["P_target"]
    target = max(12, round(r ** (1.0 / m)) * 2)      # generous base for full rank
    fb_list, fb_set, rep, B = fb_of_target_size(C, target)
    idx = {x: i for i, x in enumerate(fb_list)}
    nfb = len(fb_list)

    decompose = decompose_m2 if m == 2 else decompose_m3
    rows, rhs = [], []
    tries = 0
    target_rel = 4 * nfb + 20          # oversample for full column rank
    while len(rows) < target_rel and tries < 400 * nfb + 2000:
        tries += 1
        c = rng.randrange(2, r)
        R = C.mul(c, G)
        rels = decompose(C, R, fb_list, fb_set, rep)
        if not rels:
            continue
        for rel in rels:               # use every relation found
            vec = [0] * nfb
            for x, s in rel:
                vec[idx[x]] = (vec[idx[x]] + s) % r
            rows.append(vec)
            rhs.append(c % r)
    logs, rank = solve_mod_r(rows, rhs, r, want_rank=True)
    if logs is None:
        return {"m": m, "bits": bits, "relations": len(rows),
                "fb": nfb, "solved": False, "recovered": False}
    # Validate recovered logs.  E ~ Z/r x Z/5 (cofactor 5), so a factor-base
    # point need not lie in <G>; logs[i] is its Z/r-component.  Project each
    # point onto the r-part with the scalar t0 (t0 = 1 mod r, 0 mod 5) and
    # check [t0]P_i == [logs[i]]G.
    t0 = 5 * pow(5, r - 2, r)
    nchk = min(nfb, 40)
    logs_ok = all(C.mul(t0, rep[fb_list[i]]) == C.mul(logs[i], G)
                  for i in range(nchk))
    # also check the solution satisfies the collected relations
    rel_consistent = all(
        sum(vec[j] * logs[j] for j in range(nfb)) % r == rhs[t] % r
        for t, vec in enumerate(rows[:50]))
    logs_ok = logs_ok and rel_consistent
    # solve the actual target DLP: decompose P_target over base
    recovered = None
    for _ in range(200):
        # P_target + c*G decomposed, then k = (sum s*ell) - c
        c = rng.randrange(0, r)
        Rt = C.add(P_target, C.mul(c, G))
        rels = decompose(C, Rt, fb_list, fb_set, rep)
        if rels:
            s_log = sum(s * logs[idx[x]] for x, s in rels[0]) % r
            cand = (s_log - c) % r
            if C.mul(cand, G) == P_target:
                recovered = cand
                break
    return {"m": m, "bits": bits, "p": cur["p"], "r": r, "fb": nfb,
            "relations": len(rows), "rank": rank, "solved": True,
            "logs_checked_ok": logs_ok,
            "k_planted": k_true, "k_recovered": recovered,
            "recovered": recovered == k_true}


# --------------------------------------------------------------------------
def measure_decomp(bits, m, n_trials, seed):
    """Balanced-base success rate, avg relations/trial, per-trial op-count & time."""
    rng = random.Random((seed ^ 0xD3C) + bits * 131 + m)
    cur, C = get_curve(bits)
    r, G = cur["r"], cur["G"]
    target = max(6, round(r ** (1.0 / m)))
    fb_list, fb_set, rep, B = fb_of_target_size(C, target)
    nfb = len(fb_list)
    decompose = decompose_m2 if m == 2 else decompose_m3
    succ = 0
    total_rel = 0
    t0 = time.time()
    for _ in range(n_trials):
        R = C.mul(rng.randrange(2, r), G)
        rels = decompose(C, R, fb_list, fb_set, rep)
        if rels:
            succ += 1
        total_rel += len(rels)
    dt = time.time() - t0
    R_avg = total_rel / n_trials
    succ_rate = succ / n_trials
    ops_per_trial = nfb if m == 2 else nfb * (nfb + 1) // 2
    return {
        "bits": bits, "m": m, "p": cur["p"], "r": r,
        "fb_bound_B": B, "fb_size": nfb, "n_trials": n_trials,
        "success_rate": succ_rate, "R_avg": R_avg,
        "ops_per_trial": ops_per_trial,
        "time_per_trial_s": dt / n_trials,
    }


def cost_model_row(meas):
    """Total work per instance in elementary-op units + wall-time projection."""
    nfb = meas["fb_size"]
    R_avg = meas["R_avg"]
    relations_needed = nfb
    if R_avg > 0:
        trials_needed = relations_needed / R_avg
    else:
        trials_needed = float("inf")
    rel_ops = trials_needed * meas["ops_per_trial"]
    la_ops = nfb * nfb                      # sparse linear algebra ~ |F|^2
    total_ops = rel_ops + la_ops
    rel_time = trials_needed * meas["time_per_trial_s"]
    return {
        **meas,
        "relations_needed": relations_needed,
        "trials_needed": trials_needed,
        "rel_ops": rel_ops, "la_ops": la_ops, "total_ops": total_ops,
        "rel_time_s_est": rel_time,
    }


# --------------------------------------------------------------------------
def run_rho_bench(bits_list, samples, seed):
    rng = random.Random(seed ^ 0x120)
    rows = []
    for bits in bits_list:
        cur, C = get_curve(bits)
        r, G = cur["r"], cur["G"]
        iters_list = []
        ok = 0
        t0 = time.time()
        for _ in range(samples):
            k = rng.randrange(2, r)
            P = C.mul(k, G)
            krec, iters = pollard_rho_dlp(C, G, P, r, rng)
            iters_list.append(iters)
            if krec == k:
                ok += 1
        dt = time.time() - t0
        avg = sum(iters_list) / len(iters_list)
        rows.append({
            "bits": bits, "r": r, "samples": samples, "solved": ok,
            "avg_iters": avg, "sqrt_r": math.sqrt(r),
            "iters_over_sqrt_r": avg / math.sqrt(r),
            "time_per_solve_s": dt / samples,
        })
    return rows


# --------------------------------------------------------------------------
def poisson_sweep(bits, m, sizes, n_trials, seed):
    """Observed success rate vs the Poisson model 1 - exp(-lambda)."""
    rng = random.Random(seed ^ 0x9015 + m)
    cur, C = get_curve(bits)
    r, G, n = cur["r"], cur["G"], cur["n"]
    rows = []
    for target in sizes:
        fb_list, fb_set, rep, B = fb_of_target_size(C, target)
        nfb = len(fb_list)
        decompose = decompose_m2 if m == 2 else decompose_m3
        succ = tot = 0
        for _ in range(n_trials):
            R = C.mul(rng.randrange(2, r), G)
            rels = decompose(C, R, fb_list, fb_set, rep)
            if rels:
                succ += 1
            tot += len(rels)
        # lambda = expected number of decompositions (measured mean)
        lam_meas = tot / n_trials
        # heuristic lambda: (#signed m-subsets of base) / n
        if m == 2:
            lam_heur = (2 ** m) * math.comb(nfb, 2) / n
        else:
            lam_heur = (2 ** m) * math.comb(nfb, 3) / n
        rows.append({
            "bits": bits, "m": m, "fb_size": nfb,
            "success_rate": succ / n_trials,
            "R_avg": lam_meas,
            "poisson_pred_from_Ravg": 1 - math.exp(-lam_meas),
            "lambda_heuristic": lam_heur,
            "poisson_pred_heuristic": 1 - math.exp(-lam_heur),
        })
    return rows


# --------------------------------------------------------------------------
def fit_alpha(bs, costs):
    """Least-squares fit log2(cost) = log2(c) + alpha*b.  Returns (alpha, log2c, R2).
    Non-finite / non-positive cost points are skipped."""
    pts = [(float(b), c) for b, c in zip(bs, costs)
           if c is not None and math.isfinite(c) and c > 0]
    xs = [b for b, _ in pts]
    ys = [math.log2(c) for _, c in pts]
    n = len(xs)
    if n < 2:
        return float("nan"), float("nan"), float("nan")
    mx = sum(xs) / n; my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    alpha = sxy / sxx
    log2c = my - alpha * mx
    ss_res = sum((y - (log2c + alpha * x)) ** 2 for x, y in zip(xs, ys))
    ss_tot = sum((y - my) ** 2 for y in ys)
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else 1.0
    return alpha, log2c, r2


# --------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=20240609)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--reproduce", action="store_true")
    ap.add_argument("--out", type=str, default=None)
    args = ap.parse_args()
    seed = args.seed

    if args.reproduce:
        # stable, fast, deterministic checks
        pt_ok, _ = run_property_test([18, 22], seed)
        e2e = run_e2e_dlp(18, 3, seed)
        m2 = measure_decomp(24, 2, 40, seed)
        m3 = measure_decomp(21, 3, 40, seed)
        out = {
            "property_test_pass": bool(pt_ok),
            "e2e_dlp_recovered": bool(e2e["recovered"]),
            "m2_b24_success_pos": m2["success_rate"] > 0.0,
            "m3_b21_success_pos": m3["success_rate"] > 0.0,
        }
        print(json.dumps(out, sort_keys=True))
        return

    results = {"seed": seed, "curve_seed": CURVE_SEED}

    # 1) summation-polynomial property tests
    pt_bits = [18, 22] if args.quick else [18, 20, 24, 28]
    pt_ok, pt_detail = run_property_test(pt_bits, seed)
    results["property_test"] = {"pass": pt_ok, "detail": pt_detail}

    # 2) end-to-end index-calculus DLP validation
    results["e2e_dlp"] = [run_e2e_dlp(18, 3, seed),
                          run_e2e_dlp(20, 2, seed)]

    # 3) balanced-base measurement + cost model
    if args.quick:
        m2_bits = [20, 24, 28]
        m3_bits = [18, 21, 24]
    else:
        m2_bits = [20, 22, 24, 26, 28, 30, 32]
        m3_bits = [18, 21, 24, 27, 30]
    m2_rows, m3_rows = [], []
    for b in m2_bits:
        N = 40 if b <= 30 else 25
        m2_rows.append(cost_model_row(measure_decomp(b, 2, N, seed)))
    for b in m3_bits:
        N = 30 if b <= 24 else (24 if b == 27 else 48)
        m3_rows.append(cost_model_row(measure_decomp(b, 3, N, seed)))
    results["measure_m2"] = m2_rows
    results["measure_m3"] = m3_rows

    # 4) Pollard rho on the SAME curves
    rho_bits = [20, 24, 28] if args.quick else [20, 24, 28, 32, 36]
    rho_samples = 20 if args.quick else 40
    results["rho"] = run_rho_bench(rho_bits, rho_samples, seed)

    # 5) Poisson cross-check at fixed b
    results["poisson_m2"] = poisson_sweep(22, 2, [8, 16, 32, 64, 128, 256],
                                          30, seed)
    results["poisson_m3"] = poisson_sweep(22, 3, [8, 16, 24, 32, 48], 30, seed)

    # 6) fit alphas
    def fit(rows, key):
        bs = [r["bits"] for r in rows]
        cs = [r[key] for r in rows]
        return fit_alpha(bs, cs)
    a2, c2, r2 = fit(m2_rows, "total_ops")
    a3, c3, r3 = fit(m3_rows, "total_ops")
    a2r, _, _ = fit(m2_rows, "rel_ops")
    a3r, _, _ = fit(m3_rows, "rel_ops")
    rho_a, rho_c, rho_r2 = fit_alpha([r["bits"] for r in results["rho"]],
                                     [r["avg_iters"] for r in results["rho"]])
    results["fits"] = {
        "m2_total": {"alpha": a2, "log2c": c2, "R2": r2},
        "m3_total": {"alpha": a3, "log2c": c3, "R2": r3},
        "m2_relation_only": {"alpha": a2r},
        "m3_relation_only": {"alpha": a3r},
        "rho": {"alpha": rho_a, "log2c": rho_c, "R2": rho_r2},
    }

    print_report(results)
    if args.out:
        with open(args.out, "w") as f:
            json.dump(results, f, indent=2, default=float)
    print("\n===JSON_SUMMARY===")
    print(json.dumps({
        "property_test_pass": pt_ok,
        "e2e_dlp_recovered": [e["recovered"] for e in results["e2e_dlp"]],
        "alpha_semaev_m2": round(a2, 3),
        "alpha_semaev_m3": round(a3, 3),
        "alpha_rho": round(rho_a, 3),
    }, sort_keys=True))


def print_report(R):
    def line(c="-"): print(c * 78)
    print("\n" + "=" * 78)
    print("T-0009  Semaev point decomposition vs Pollard rho on cofactor-5 F_p curves")
    print("=" * 78)
    print(f"property-test (S3/S4 vs EC arithmetic): "
          f"{'PASS' if R['property_test']['pass'] else 'FAIL'}")
    print("\nEnd-to-end index-calculus DLP (recovers planted scalar):")
    for e in R["e2e_dlp"]:
        if e.get("solved"):
            print(f"  b={e['bits']:>2} m={e['m']} |F|={e['fb']:>4} "
                  f"relations={e['relations']:>4} rank={e.get('rank'):>4} "
                  f"logs_ok={e['logs_checked_ok']} "
                  f"k_recovered={e['recovered']} "
                  f"(planted={e['k_planted']}, got={e['k_recovered']})")
        else:
            print(f"  b={e['bits']} m={e['m']}: solve failed")

    for m, rows in (("m=2", R["measure_m2"]), ("m=3", R["measure_m3"])):
        print(f"\nBalanced-base decomposition & cost model ({m}):")
        line()
        print(f"{'b':>3} {'|F|':>7} {'succ':>6} {'R_avg':>7} "
              f"{'trials':>10} {'rel_ops':>12} {'la_ops':>12} "
              f"{'total_ops':>12} {'log2':>6}")
        line()
        for r in rows:
            print(f"{r['bits']:>3} {r['fb_size']:>7} {r['success_rate']:>6.2f} "
                  f"{r['R_avg']:>7.2f} {r['trials_needed']:>10.1f} "
                  f"{r['rel_ops']:>12.3e} {r['la_ops']:>12.3e} "
                  f"{r['total_ops']:>12.3e} {math.log2(r['total_ops']):>6.2f}")
    print("\nPollard rho on the same curves:")
    line()
    print(f"{'b':>3} {'avg_iters':>12} {'sqrt(r)':>12} {'ratio':>7} "
          f"{'solved':>8} {'log2':>6}")
    line()
    for r in R["rho"]:
        print(f"{r['bits']:>3} {r['avg_iters']:>12.1f} {r['sqrt_r']:>12.1f} "
              f"{r['iters_over_sqrt_r']:>7.3f} {r['solved']:>4}/{r['samples']:<3} "
              f"{math.log2(r['avg_iters']):>6.2f}")
    print("\nFitted growth exponents  (cost ~ c * 2^(alpha*b)):")
    f = R["fits"]
    print(f"  Semaev m=2 total : alpha = {f['m2_total']['alpha']:.3f}  "
          f"(R^2={f['m2_total']['R2']:.3f}); relation-only alpha="
          f"{f['m2_relation_only']['alpha']:.3f}")
    print(f"  Semaev m=3 total : alpha = {f['m3_total']['alpha']:.3f}  "
          f"(R^2={f['m3_total']['R2']:.3f}); relation-only alpha="
          f"{f['m3_relation_only']['alpha']:.3f}")
    print(f"  Pollard rho      : alpha = {f['rho']['alpha']:.3f}  "
          f"(R^2={f['rho']['R2']:.3f})   [theory 0.5]")


if __name__ == "__main__":
    main()
