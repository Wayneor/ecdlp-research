import argparse
import json
import math
import os
import random
import statistics
import subprocess
import sys
import time

from curvegen import load_instance, plant, planted_curve, validate_structure
from solvers import SOLVERS

HERE = os.path.dirname(os.path.abspath(__file__))


def seeded(*parts):
    return random.Random("|".join(str(x) for x in parts))


def command_solver(cmd, timeout=600):
    def run(E, P, Q, n, rng):
        payload = {"p": E.p, "a": E.a, "b": E.b, "Px": P[0], "Py": P[1],
                   "Qx": Q[0], "Qy": Q[1], "n": n, "seed": rng.getrandbits(63)}
        out = subprocess.run(cmd, shell=True, input=json.dumps(payload), text=True,
                             capture_output=True, timeout=timeout, check=True).stdout
        res = json.loads(out.strip().splitlines()[-1])
        E.ops["main"] += int(res.get("ops", 0))
        E.ops["setup"] += int(res.get("setup_ops", 0))
        return int(res["k"])
    return run


def resolve_solver(spec):
    if spec in SOLVERS:
        return spec, SOLVERS[spec]
    if spec.startswith("cmd:"):
        return spec, command_solver(spec[4:])
    if ":" in spec:
        mod, fn = spec.split(":", 1)
        import importlib
        return spec, getattr(importlib.import_module(mod), fn)
    raise ValueError(f"unknown solver {spec}")


def run_one(name, fn, target, rng):
    E = target.curve
    E.reset_counts()
    t0 = time.perf_counter()
    k = fn(E, target.P, target.Q, target.n, rng)
    wall = time.perf_counter() - t0
    ops = dict(E.ops)
    with E.uncounted():
        ok = E.mul(k % target.n, target.P) == target.Q
    if target.k is not None:
        ok = ok and (k - target.k) % target.n == 0
    return {
        "solver": name, "label": target.label, "bits": target.meta.get("bits"),
        "curve": target.meta.get("curve"), "p": target.p, "n": target.n,
        "log2n": math.log2(target.n), "k": k % target.n, "correct": ok,
        "ops_main": ops["main"], "ops_setup": ops["setup"],
        "ops_total": ops["main"] + ops["setup"], "wall_s": wall,
    }


def build_targets(bits_list, curves_per_bit, targets_per_curve, seed):
    targets = []
    for b in bits_list:
        for c in range(curves_per_bit):
            rng = seeded(seed, "curve", b, c)
            E, P, n = planted_curve(b, rng)
            for t in range(targets_per_curve):
                tg = plant(E, P, n, seeded(seed, "k", b, c, t), label=f"b{b}-c{c}-t{t}")
                tg.meta.update(bits=b, curve=f"b{b}-c{c}")
                targets.append(tg)
    return targets


def run_benchmark(solver_specs, targets, seed, log=None):
    rows = []
    for spec in solver_specs:
        name, fn = resolve_solver(spec)
        for tg in targets:
            row = run_one(name, fn, tg, seeded(seed, "solver", name, tg.label))
            if not row["correct"]:
                raise AssertionError(f"{name} wrong on {tg.label}")
            rows.append(row)
            if log:
                log(row)
    return rows


def _ols(xs, ys):
    nobs = len(xs)
    mx, my = statistics.fmean(xs), statistics.fmean(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    alpha = sxy / sxx
    beta0 = my - alpha * mx
    resid = [y - beta0 - alpha * x for x, y in zip(xs, ys)]
    s2 = sum(e * e for e in resid) / (nobs - 2)
    cov = [[s2 * (1 / nobs + mx * mx / sxx), -s2 * mx / sxx],
           [-s2 * mx / sxx, s2 / sxx]]
    return beta0, alpha, cov, s2, resid


def fit_power_law(rows, metric="ops_main", xkey="bits", n_boot=1000, seed=0, level=0.95):
    xs = [float(r[xkey]) for r in rows]
    ys = [math.log2(max(r[metric], 1e-12)) for r in rows]
    beta0, alpha, cov, s2, resid = _ols(xs, ys)
    z = statistics.NormalDist().inv_cdf(0.5 + level / 2)
    clusters = {}
    for x, y, r in zip(xs, ys, rows):
        clusters.setdefault(r[xkey], {}).setdefault(r.get("curve") or r["label"], []).append((x, y))
    rng = random.Random(seed)
    boot = []
    for _ in range(n_boot):
        bx, by = [], []
        for groups in clusters.values():
            keys = list(groups)
            for _ in keys:
                for x, y in groups[rng.choice(keys)]:
                    bx.append(x)
                    by.append(y)
        b0, a1, _, _, _ = _ols(bx, by)
        boot.append((b0, a1))
    alphas = sorted(a for _, a in boot)
    lo_i = int((1 - level) / 2 * n_boot)
    hi_i = min(n_boot - 1, int((1 + level) / 2 * n_boot))
    return {
        "metric": metric, "x": xkey, "n_obs": len(xs), "level": level,
        "alpha": alpha, "alpha_se": math.sqrt(cov[1][1]),
        "alpha_ci_ols": [alpha - z * math.sqrt(cov[1][1]), alpha + z * math.sqrt(cov[1][1])],
        "alpha_se_boot": statistics.stdev(alphas),
        "alpha_ci_boot": [alphas[lo_i], alphas[hi_i]],
        "log2_c": beta0, "c": 2 ** beta0, "cov": cov, "resid_var": s2,
        "smearing": statistics.fmean(2 ** e for e in resid),
        "x_range": [min(xs), max(xs)],
        "boot": boot,
    }


def extrapolate(fit, b, level=None):
    level = level or fit["level"]
    z = statistics.NormalDist().inv_cdf(0.5 + level / 2)
    cov = fit["cov"]
    y = fit["log2_c"] + fit["alpha"] * b
    se_mean = math.sqrt(cov[0][0] + 2 * b * cov[0][1] + b * b * cov[1][1])
    se_pred = math.sqrt(se_mean ** 2 + fit["resid_var"])
    boot_y = sorted(b0 + a1 * b for b0, a1 in fit["boot"])
    nb = len(boot_y)
    lo_i, hi_i = int((1 - level) / 2 * nb), min(nb - 1, int((1 + level) / 2 * nb))
    return {
        "b": b, "level": level,
        "log2_cost": y,
        "log2_cost_ci": [y - z * se_mean, y + z * se_mean],
        "log2_cost_ci_boot": [boot_y[lo_i], boot_y[hi_i]],
        "log2_single_run_pi": [y - z * se_pred, y + z * se_pred],
        "geo_mean_cost": 2 ** y,
        "mean_cost": 2 ** y * fit["smearing"],
        "extrapolation_distance_bits": max(0.0, b - fit["x_range"][1]),
    }


def per_bit_table(rows, metric="ops_main"):
    out = {}
    for r in rows:
        out.setdefault((r["solver"], r["bits"]), []).append(r)
    table = []
    for (s, b), rs in sorted(out.items()):
        vals = [r[metric] for r in rs]
        norm = [r[metric] / math.sqrt(r["n"]) for r in rs]
        table.append({"solver": s, "bits": b, "runs": len(rs),
                      "mean_ops": statistics.fmean(vals),
                      "mean_ops_over_sqrt_n": statistics.fmean(norm),
                      "mean_wall_s": statistics.fmean(r["wall_s"] for r in rs)})
    return table


def compare_to_reference(rows, ref="rho", metric="ops_main"):
    ref_cost = {r["label"]: r[metric] for r in rows if r["solver"] == ref}
    out = {}
    for r in rows:
        if r["solver"] == ref or r["label"] not in ref_cost:
            continue
        out.setdefault(r["solver"], []).append(math.log2(r[metric] / ref_cost[r["label"]]))
    return {s: {"targets": len(v), "geo_mean_ratio_vs_ref": 2 ** statistics.fmean(v),
                "log2_ratio_sd": statistics.stdev(v) if len(v) > 1 else 0.0}
            for s, v in out.items()}


def run_instances(path, solver_specs, max_bits, seed, log=None):
    with open(path) as f:
        data = json.load(f)
    report = []
    for d in data:
        tg = load_instance(d)
        bits = d["bits"]
        checks = validate_structure(tg.curve, tg.P, tg.n, tg.h, seeded(seed, "inst", d["id"]),
                                    full_order=bits <= 48)
        with tg.curve.uncounted():
            checks["Q_on_curve"] = tg.curve.on_curve(tg.Q)
            checks["nQ_is_O"] = tg.curve.mul(tg.n, tg.Q) is None
        entry = {"id": d["id"], "bits": bits, "checks": checks, "runs": []}
        if bits <= max_bits:
            for spec in solver_specs:
                name, fn = resolve_solver(spec)
                row = run_one(name, fn, tg, seeded(seed, "inst-solve", name, d["id"]))
                entry["runs"].append({k: row[k] for k in ("solver", "k", "correct", "ops_main",
                                                          "ops_setup", "wall_s")})
        report.append(entry)
        if log:
            log(entry)
    return report


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--solvers", default="rho,bsgs")
    ap.add_argument("--reference", default="rho")
    ap.add_argument("--bits", default="20:36:2")
    ap.add_argument("--curves-per-bit", type=int, default=6)
    ap.add_argument("--targets-per-curve", type=int, default=4)
    ap.add_argument("--seed", default="T-0056")
    ap.add_argument("--metric", default="ops_main",
                    choices=["ops_main", "ops_total", "wall_s"])
    ap.add_argument("--extrapolate", default="64,128,256")
    ap.add_argument("--instances", default=os.path.join(HERE, "instances.json"))
    ap.add_argument("--instance-max-bits", type=int, default=32)
    ap.add_argument("--rows-out", default=None)
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args(argv)

    lo, hi, st = (int(x) for x in args.bits.split(":"))
    bits_list = list(range(lo, hi + 1, st))
    specs = [s for s in args.solvers.split(",") if s]
    if args.reference not in specs:
        specs.insert(0, args.reference)
    log = None if args.quiet else (lambda r: print(json.dumps(r, default=str), file=sys.stderr))

    tests_ok = None
    if args.selftest:
        import io
        import unittest
        suite = unittest.defaultTestLoader.loadTestsFromName("test_harness")
        res = unittest.TextTestRunner(stream=io.StringIO() if args.quiet else sys.stderr).run(suite)
        tests_ok = res.wasSuccessful() and res.testsRun > 0

    t0 = time.perf_counter()
    targets = build_targets(bits_list, args.curves_per_bit, args.targets_per_curve, args.seed)
    gen_s = time.perf_counter() - t0
    rows = run_benchmark(specs, targets, args.seed, log=None)
    if args.rows_out:
        with open(args.rows_out, "w") as f:
            json.dump(rows, f)

    summary = {"bits": bits_list, "targets": len(targets), "curve_gen_s": round(gen_s, 2),
               "all_correct": all(r["correct"] for r in rows), "solvers": {}}
    for s in dict.fromkeys(r["solver"] for r in rows):
        rs = [r for r in rows if r["solver"] == s]
        fits = {m: fit_power_law(rs, metric=m) for m in ("ops_main", "ops_total", "wall_s")}
        fit_n = fit_power_law(rs, metric=args.metric, xkey="log2n")
        main_fit = fits[args.metric]
        summary["solvers"][s] = {
            "alpha": main_fit["alpha"],
            "alpha_se": main_fit["alpha_se"],
            "alpha_ci_ols": main_fit["alpha_ci_ols"],
            "alpha_ci_boot": main_fit["alpha_ci_boot"],
            "log2_c": main_fit["log2_c"],
            "alpha_by_metric": {m: f["alpha"] for m, f in fits.items()},
            "alpha_vs_log2n": fit_n["alpha"],
            "extrapolation": [extrapolate(main_fit, int(b)) for b in args.extrapolate.split(",")],
        }
    summary["per_bits"] = per_bit_table(rows, args.metric)
    summary["vs_reference"] = compare_to_reference(rows, args.reference, args.metric)
    if args.instances and os.path.exists(args.instances):
        summary["instances"] = run_instances(args.instances, specs, args.instance_max_bits,
                                             args.seed)
    summary["total_s"] = round(time.perf_counter() - t0, 2)

    if not args.quiet:
        print(json.dumps(summary, indent=1, default=str), file=sys.stderr)
    final = {"alpha_rho": round(summary["solvers"].get("rho", {}).get("alpha", float("nan")), 4),
             "alpha_bsgs": round(summary["solvers"].get("bsgs", {}).get("alpha", float("nan")), 4)}
    final["rho_ok"] = abs(final["alpha_rho"] - 0.5) <= 0.05
    final["bsgs_ok"] = abs(final["alpha_bsgs"] - 0.5) <= 0.05
    final["all_correct"] = summary["all_correct"]
    if tests_ok is not None:
        final["unit_tests_passed"] = tests_ok
    if "instances" in summary:
        final["instances_valid"] = all(all(e["checks"].values()) for e in summary["instances"])
        final["instances_solved"] = sorted(e["id"] for e in summary["instances"]
                                           if e["runs"] and all(r["correct"] for r in e["runs"]))
    print(json.dumps(final))


if __name__ == "__main__":
    main()
