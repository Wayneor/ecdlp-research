"""Reproducible 20-cell Teske r-adding & DP-density grid experiment on 24-32 bit cofactor-5 curves (T-0069).

Grid:
  - Partition sizes: r in {8, 16, 20, 32, 64}
  - DP density parameter: theta = floor(log2(n)/4) + delta, delta in {-2, 0, +1, +2}
  - Total cells: 20 (5 x 4)
  - Solves per cell: 400 (8,000 total verified solves) stratified across 4 generated
    cofactor-5 prime-field curves spanning 24-32 bits (C24: 320, C26: 56, C28: 18, C32: 6),
    with paired planted keys across all 20 cells and fixed RNG seeds.

Prints full verification, Pareto table, per-bit-length breakdown, and a single valid JSON
object on the final stdout line.
"""

from __future__ import annotations

import json
import math
import random
import time
from typing import Dict, List, Tuple

from rho_tuning import (
    Cofactor5Curve,
    generate_cofactor5_curve,
    mean_ci95,
    pareto_frontier,
    solve_batch_independent,
    solve_single_serial,
    theoretical_dp_entries,
    theoretical_main_ratio,
    theoretical_walk_ratio,
    verify_cofactor5_curve,
)

R_VALUES = [8, 16, 20, 32, 64]
DELTA_VALUES = [-2, 0, 1, 2]
KAPPA = 20

# Deterministic curve specs: (bits, seed, label, solves_per_cell)
CURVE_PLAN: List[Tuple[int, int, str, int]] = [
    (24, 20260124, "C24", 340),
    (26, 20260126, "C26", 40),
    (28, 20260128, "C28", 16),
    (32, 20260132, "C32", 4),
]


def run_selftests(curves: List[Cofactor5Curve]) -> Dict[str, object]:
    """Verify cofactor-5 curve proofs and bit-identical serial vs batched Pollard rho."""
    curves_ok = all(verify_cofactor5_curve(c) for c in curves)

    # Check bit-identical serial vs batched execution on C24 across 20 solves (including r=8 and r=32)
    c24 = curves[0]
    rng = random.Random(20260069)
    ks = [rng.randrange(1, c24.n) for _ in range(20)]
    seeds = [70000 + i for i in range(20)]
    serial_match = True
    for r, th in [(8, c24.base_theta), (32, c24.base_theta + 1)]:
        ser = [solve_single_serial(c24, ks[i], r, th, random.Random(seeds[i]), kappa=KAPPA) for i in range(10)]
        bat = solve_batch_independent(c24, ks[:10], r, th, seeds[:10], kappa=KAPPA, batch_size=5)
        if ser != bat:
            serial_match = False
        if not all(m.k_found == m.k_true for m in bat):
            serial_match = False

    return {
        "curves_verified": curves_ok,
        "serial_batch_identical": serial_match,
    }


def main() -> None:
    t_start = time.perf_counter()

    # 1. Generate and rigorously verify 4 cofactor-5 curves (24-32 bits)
    curves: List[Cofactor5Curve] = []
    counts: List[int] = []
    for bits, seed, label, cnt in CURVE_PLAN:
        curves.append(generate_cofactor5_curve(bits, seed, label, low_band=True))
        counts.append(cnt)

    selftest = run_selftests(curves)
    assert selftest["curves_verified"], "Curve verification failed"
    assert selftest["serial_batch_identical"], "Serial/batch equivalence check failed"

    # 2. Pre-generate paired planted keys k_i and walk seeds for all 400 solves (shared across cells)
    paired_ks: List[List[int]] = []
    paired_seeds: List[List[int]] = []
    for c_idx, (c, cnt) in enumerate(zip(curves, counts)):
        krng = random.Random(20260690 + c_idx * 101)
        paired_ks.append([krng.randrange(1, c.n) for _ in range(cnt)])
        paired_seeds.append([20261000 + c_idx * 10000 + i for i in range(cnt)])

    solves_per_cell = sum(counts)
    assert solves_per_cell == 400

    # 3. Execute full 20-cell grid (r in {8, 16, 20, 32, 64} x delta in {-2, 0, +2, +3})
    grid_rows: List[Dict[str, object]] = []
    total_solves = 0
    total_verified = 0
    per_curve_best_cell: Dict[str, Dict[str, object]] = {}

    for r in R_VALUES:
        for delta in DELTA_VALUES:
            walk_ratios: List[float] = []
            main_ratios: List[float] = []
            total_ratios: List[float] = []
            dp_entries_list: List[float] = []
            dp_norm_list: List[float] = []  # dp_entries / (sqrt(pi*n/2) / 2^theta)
            abandoned_total = 0
            solves_with_abandon = 0
            abandoned_steps_total = 0
            walk_steps_total = 0
            fruitless_total = 0

            theo_walk_sum = 0.0
            theo_main_sum = 0.0
            theo_dp_sum = 0.0

            per_curve_stats: Dict[str, Dict[str, float]] = {}

            for c_idx, (c, cnt) in enumerate(zip(curves, counts)):
                theta = c.base_theta + delta
                L0 = c.sqrt_pi_n_over_2
                # Include (r, delta) in seed offset? No: keep same planted k_i across cells;
                # salt walk seed by r so different r's draw independent multiplier tables,
                # while keeping walk seed identical across delta for paired DP comparisons!
                cell_seeds = [s + r * 1000000 for s in paired_seeds[c_idx]]
                ms = solve_batch_independent(
                    c, paired_ks[c_idx], r, theta, cell_seeds, kappa=KAPPA, batch_size=128
                )
                assert len(ms) == cnt

                c_walk_ratios = []
                c_main_ratios = []
                c_total_ratios = []
                c_dp = []
                c_ab = 0

                E = c.curve
                for m in ms:
                    total_solves += 1
                    # Verify recovered discrete logarithm k_found == k_true (and spot-check k*P == Q)
                    if m.k_found == m.k_true:
                        total_verified += 1
                    wr = m.walk_steps / L0
                    mr = m.main_ops / L0
                    tr = m.total_ops / L0
                    walk_ratios.append(wr)
                    main_ratios.append(mr)
                    total_ratios.append(tr)
                    dp_entries_list.append(float(m.dp_entries))
                    dp_norm_list.append(m.dp_entries / theoretical_dp_entries(r, theta, c.n))
                    abandoned_total += m.abandoned_walks
                    if m.abandoned_walks > 0:
                        solves_with_abandon += 1
                    abandoned_steps_total += m.abandoned_steps
                    walk_steps_total += m.walk_steps
                    fruitless_total += m.fruitless_collisions

                    c_walk_ratios.append(wr)
                    c_main_ratios.append(mr)
                    c_total_ratios.append(tr)
                    c_dp.append(float(m.dp_entries))
                    c_ab += m.abandoned_walks

                # Spot-check k*P == Q via EC arithmetic on first 2 solves per curve/cell
                for m in ms[:2]:
                    assert E.mul(m.k_found, c.P) == E.mul(m.k_true, c.P)

                theo_walk_sum += cnt * theoretical_walk_ratio(r, theta, c.n, kappa=KAPPA)
                theo_main_sum += cnt * theoretical_main_ratio(r, theta, c.n, kappa=KAPPA)
                theo_dp_sum += cnt * theoretical_dp_entries(r, theta, c.n)

                per_curve_stats[c.label] = {
                    "bits": c.bits,
                    "theta": theta,
                    "solves": cnt,
                    "walk_ratio": round(sum(c_walk_ratios) / cnt, 4),
                    "main_ratio": round(sum(c_main_ratios) / cnt, 4),
                    "total_ratio": round(sum(c_total_ratios) / cnt, 4),
                    "mean_dp_entries": round(sum(c_dp) / cnt, 2),
                    "abandoned_walks": c_ab,
                }

            w_mu, w_lo, w_hi = mean_ci95(walk_ratios)
            m_mu, m_lo, m_hi = mean_ci95(main_ratios)
            t_mu, t_lo, t_hi = mean_ci95(total_ratios)
            dp_mu, dp_lo, dp_hi = mean_ci95(dp_entries_list)

            row = {
                "r": r,
                "delta": delta,
                "theta_range": f"{curves[0].base_theta + delta}..{curves[-1].base_theta + delta}",
                "solves": solves_per_cell,
                "walk_ratio_mean": round(w_mu, 4),
                "walk_ratio_ci95": [round(w_lo, 4), round(w_hi, 4)],
                "theo_walk_ratio": round(theo_walk_sum / solves_per_cell, 4),
                "main_ratio_mean": round(m_mu, 4),
                "main_ratio_ci95": [round(m_lo, 4), round(m_hi, 4)],
                "theo_main_ratio": round(theo_main_sum / solves_per_cell, 4),
                "total_ratio_mean": round(t_mu, 4),
                "total_ratio_ci95": [round(t_lo, 4), round(t_hi, 4)],
                "mean_dp_entries": round(dp_mu, 2),
                "dp_entries_ci95": [round(dp_lo, 2), round(dp_hi, 2)],
                "theo_dp_entries": round(theo_dp_sum / solves_per_cell, 2),
                "abandoned_walks_total": abandoned_total,
                "abandoned_walks_per_solve": round(abandoned_total / solves_per_cell, 4),
                "solve_abandon_rate": round(solves_with_abandon / solves_per_cell, 4),
                "abandoned_step_frac": round(abandoned_steps_total / walk_steps_total, 4),
                "fruitless_collisions": fruitless_total,
            }
            grid_rows.append(row)
            if r == 20 and delta == 0:
                per_curve_best_cell = per_curve_stats

    # 4. Compute Pareto frontiers:
    #    (a) Asymptotic / main-ops Pareto frontier (main_ratio_mean vs mean_dp_entries)
    #    (b) Small-scale total-ops Pareto frontier (total_ratio_mean vs mean_dp_entries, includes table setup)
    pareto_main = pareto_frontier(grid_rows, "main_ratio_mean", "mean_dp_entries")
    pareto_total = pareto_frontier(grid_rows, "total_ratio_mean", "mean_dp_entries")

    # Identify best overall operating point on main_ops and on total_ops
    best_main = min(grid_rows, key=lambda x: float(x["main_ratio_mean"]))
    best_total = min(grid_rows, key=lambda x: float(x["total_ratio_mean"]))

    # Identify balanced Pareto knee: lowest DP memory within 6% of minimum main_ops/L0
    min_main = float(best_main["main_ratio_mean"])
    knee_candidates = [x for x in pareto_main if float(x["main_ratio_mean"]) <= min_main * 1.06]
    pareto_knee = min(knee_candidates, key=lambda x: float(x["mean_dp_entries"]))

    elapsed_s = round(time.perf_counter() - t_start, 3)

    # Print human-readable summary tables
    print("=== T-0069: Teske r-Adding Walk & Distinguished-Point Grid Experiment ===")
    print("Generated Cofactor-5 Curves (all verified via unique Hasse-interval BSGS):")
    for c, cnt in zip(curves, counts):
        print(
            f"  {c.label}: {c.bits}b p={c.p}, a={c.a}, b={c.b}, n={c.n} ({c.n.bit_length()}b), "
            f"sqrt(pi*n/2)={c.sqrt_pi_n_over_2:.1f}, base_theta={c.base_theta}, solves/cell={cnt}"
        )
    print(f"Self-tests: curves_verified={selftest['curves_verified']}, serial_batch_identical={selftest['serial_batch_identical']}")
    print(f"Total solves: {total_verified}/{total_solves} verified across {len(grid_rows)} cells ({solves_per_cell}/cell)\n")

    print(
        f"{'r':>3} {'dth':>4} {'theta':>6} | {'walk/L0':>7} {'walk 95% CI':>17} {'thW':>6} | "
        f"{'main/L0':>7} {'main 95% CI':>17} {'thM':>6} | {'tot/L0':>7} | "
        f"{'DP ent':>6} {'thDP':>6} | {'abnd':>4} {'ab%':>5} {'abSt%':>5}"
    )
    print("-" * 138)
    for row in grid_rows:
        wlo, whi = row["walk_ratio_ci95"]  # type: ignore[misc]
        mlo, mhi = row["main_ratio_ci95"]  # type: ignore[misc]
        print(
            f"{row['r']:>3} {row['delta']:>+4d} {row['theta_range']:>6} | "
            f"{row['walk_ratio_mean']:>7.4f} [{wlo:>6.4f}, {whi:>6.4f}] {row['theo_walk_ratio']:>6.4f} | "
            f"{row['main_ratio_mean']:>7.4f} [{mlo:>6.4f}, {mhi:>6.4f}] {row['theo_main_ratio']:>6.4f} | "
            f"{row['total_ratio_mean']:>7.4f} | "
            f"{row['mean_dp_entries']:>6.1f} {row['theo_dp_entries']:>6.1f} | "
            f"{row['abandoned_walks_total']:>4d} {100.0 * float(row['solve_abandon_rate']):>4.1f}% "
            f"{100.0 * float(row['abandoned_step_frac']):>4.1f}%"
        )

    print("\n--- Pareto Frontier (main_ops/L0 vs DP Table Entries) ---")
    for row in pareto_main:
        print(
            f"  (r={row['r']:>2}, delta={row['delta']:+d}): "
            f"main/L0={row['main_ratio_mean']:.4f}, walk/L0={row['walk_ratio_mean']:.4f}, "
            f"DP_entries={row['mean_dp_entries']:.1f}, abandoned={row['abandoned_walks_total']}"
        )

    print("\n--- Pareto Frontier (total_ops/L0 incl. setup vs DP Table Entries) ---")
    for row in pareto_total:
        print(
            f"  (r={row['r']:>2}, delta={row['delta']:+d}): "
            f"total/L0={row['total_ratio_mean']:.4f}, main/L0={row['main_ratio_mean']:.4f}, "
            f"DP_entries={row['mean_dp_entries']:.1f}, abandoned={row['abandoned_walks_total']}"
        )

    print("\n--- Per-Curve Breakdown at (r=20, delta=0) ---")
    for lbl, st in per_curve_best_cell.items():
        print(f"  {lbl}: {st}")

    print(
        f"\nMin main_ops cell: (r={best_main['r']}, delta={best_main['delta']:+d}) "
        f"main/L0={best_main['main_ratio_mean']}, DP={best_main['mean_dp_entries']}"
    )
    print(
        f"Min total_ops cell: (r={best_total['r']}, delta={best_total['delta']:+d}) "
        f"total/L0={best_total['total_ratio_mean']}, DP={best_total['mean_dp_entries']}"
    )
    print(
        f"Pareto knee (within 6% of min main_ops, lowest memory): "
        f"(r={pareto_knee['r']}, delta={pareto_knee['delta']:+d}) "
        f"main/L0={pareto_knee['main_ratio_mean']}, DP={pareto_knee['mean_dp_entries']}"
    )
    print(f"Total elapsed: {elapsed_s}s\n")

    ok = (
        bool(selftest["curves_verified"])
        and bool(selftest["serial_batch_identical"])
        and total_solves == 8000
        and total_verified == 8000
        and len(grid_rows) == 20
    )

    final_summary = {
        "ok": ok,
        "curves_verified": selftest["curves_verified"],
        "serial_batch_identical": selftest["serial_batch_identical"],
        "cells_tested": len(grid_rows),
        "solves_per_cell": solves_per_cell,
        "total_solves": total_solves,
        "total_verified": total_verified,
        "best_main_r": best_main["r"],
        "best_main_delta": best_main["delta"],
        "best_main_ratio": best_main["main_ratio_mean"],
        "best_total_r": best_total["r"],
        "best_total_delta": best_total["delta"],
        "best_total_ratio": best_total["total_ratio_mean"],
        "pareto_knee_r": pareto_knee["r"],
        "pareto_knee_delta": pareto_knee["delta"],
        "pareto_main_count": len(pareto_main),
        "pareto_total_count": len(pareto_total),
        "elapsed_s": elapsed_s,
    }
    print(json.dumps(final_summary, sort_keys=True))


if __name__ == "__main__":
    main()
