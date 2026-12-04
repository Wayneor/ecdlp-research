#!/usr/bin/env python3
"""
Reproducible experiment for T-0065:
  Poisson-corrected decomposition rate of Semaev's small-x factor base
  over 16-24 bit prime-field elliptic curves.

Pure Python 3 stdlib only, fixed seeds.
Tests the hypothesis:
  For F = {P in E(F_p) : 0 <= x(P) < B} with B = ceil(p^(1/m)) and m in {2, 3},
  the fraction of random points R in E(F_p) admitting R = P_1 + ... + P_m (P_i in F)
  matches the Poisson prediction 1 - exp(-lambda), where lambda = |F|^m / (m! * #E),
  within 95% binomial confidence intervals.
"""

from __future__ import annotations

import bisect
import json
import math
import random
import time
from collections import defaultdict
from typing import Dict, List, Optional, Tuple

Point = Optional[Tuple[int, int]]


# ---------------------------------------------------------------------------
# Basic arithmetic & elliptic curve primitives
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for sp in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == sp:
            return True
        if n % sp == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17):
        if a >= n:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def next_prime(n: int) -> int:
    if n <= 2:
        return 2
    if n % 2 == 0:
        n += 1
    while not is_prime(n):
        n += 2
    return n


def ceil_nth_root(n: int, m: int) -> int:
    """Exact integer ceiling of n^(1/m) without floating-point rounding error."""
    lo, hi = 1, 1 << ((n.bit_length() + m - 1) // m + 1)
    while lo < hi:
        mid = (lo + hi) // 2
        if mid ** m >= n:
            hi = mid
        else:
            lo = mid + 1
    return lo


def sqrt_mod_p(n: int, p: int) -> Optional[int]:
    """Tonelli-Shanks modular square root; returns root r in [0, p-1] or None."""
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(n, q, p)
    r = pow(n, (q + 1) // 2, p)
    while t != 1:
        i = 1
        t2 = (t * t) % p
        while t2 != 1:
            t2 = (t2 * t2) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r


def ec_add(P: Point, Q: Point, a: int, p: int) -> Point:
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + a) * pow(2 * y1, -1, p)) % p
    else:
        lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_neg(P: Point, p: int) -> Point:
    if P is None:
        return None
    return (P[0], (-P[1]) % p)


def ec_mul(k: int, P: Point, a: int, p: int) -> Point:
    if k == 0 or P is None:
        return None
    if k < 0:
        P = ec_neg(P, p)
        k = -k
    R: Point = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def batch_inv(vals: List[int], p: int) -> List[int]:
    """Montgomery batch modular inversion for nonzero vals mod p."""
    n = len(vals)
    if n == 0:
        return []
    pref = [0] * n
    acc = 1
    for i, v in enumerate(vals):
        acc = (acc * v) % p
        pref[i] = acc
    inv_acc = pow(acc, -1, p)
    out = [0] * n
    for i in range(n - 1, 0, -1):
        out[i] = (inv_acc * pref[i - 1]) % p
        inv_acc = (inv_acc * vals[i]) % p
    out[0] = inv_acc
    return out


# ---------------------------------------------------------------------------
# Exact group order via Mestre BSGS over the Hasse interval
# ---------------------------------------------------------------------------

def random_affine_point(a: int, b: int, p: int, rng: random.Random) -> Tuple[int, int]:
    while True:
        x = rng.randrange(p)
        rhs = (x * x * x + a * x + b) % p
        y = sqrt_mod_p(rhs, p)
        if y is not None:
            if y == 0:
                if rng.getrandbits(1):
                    return (x, 0)
            else:
                return (x, y if rng.getrandbits(1) else p - y)


def bsgs_orders_in_hasse(P: Tuple[int, int], a: int, p: int) -> List[int]:
    """Find all N in [p+1-2*sqrt(p), p+1+2*sqrt(p)] with N*P = O."""
    bound = 2 * math.isqrt(p) + 2
    lo = max(1, p + 1 - bound)
    hi = p + 1 + bound
    width = hi - lo + 1
    step = math.isqrt(width) + 1

    baby: Dict[Point, List[int]] = defaultdict(list)
    cur: Point = None
    for j in range(step):
        # Store -j*P so that (lo + i*step)*P == -j*P  <=>  (lo + i*step + j)*P == O
        baby[ec_neg(cur, p)].append(j)
        cur = ec_add(cur, P, a, p)

    giant_step = ec_mul(step, P, a, p)
    gamma = ec_mul(lo, P, a, p)
    # Also find exact order of P if small, or all matches in [lo, hi]
    matches = []
    max_i = (width + step - 1) // step
    for i in range(max_i + 1):
        if gamma in baby:
            for j in baby[gamma]:
                cand = lo + i * step + j
                if lo <= cand <= hi:
                    matches.append(cand)
        gamma = ec_add(gamma, giant_step, a, p)
    return sorted(set(matches))


def exact_curve_order(a: int, b: int, p: int, rng: random.Random) -> int:
    """Compute exact #E(F_p) via Mestre BSGS on E and its quadratic twist E'."""
    # Find a non-square d for the quadratic twist E': y^2 = x^3 + a*d^2*x + b*d^3
    d = 2
    while pow(d, (p - 1) // 2, p) != p - 1:
        d += 1
    at = (a * d * d) % p
    bt = (b * d * d * d) % p

    cands: Optional[set] = None
    for trial in range(40):
        use_twist = (trial % 2 == 1)
        aa, bb = (at, bt) if use_twist else (a, b)
        P = random_affine_point(aa, bb, p, rng)
        ms = bsgs_orders_in_hasse(P, aa, p)
        if use_twist:
            # #E + #E' = 2(p + 1)
            ms_e = {2 * (p + 1) - m for m in ms}
        else:
            ms_e = set(ms)
        cands = ms_e if cands is None else (cands & ms_e)
        if len(cands) == 1:
            return next(iter(cands))
    raise RuntimeError(f"Could not uniquely determine #E(F_p) for p={p}, remaining={cands}")


def exact_curve_order_bruteforce(a: int, b: int, p: int) -> int:
    """Exact point count by Legendre symbol summation (for small p verification)."""
    total = 1  # O
    exp = (p - 1) // 2
    for x in range(p):
        rhs = (x * x * x + a * x + b) % p
        if rhs == 0:
            total += 1
        elif pow(rhs, exp, p) == 1:
            total += 2
    return total


# ---------------------------------------------------------------------------
# Exact uniform point sampler & factor base construction
# ---------------------------------------------------------------------------

def sample_uniform_points(a: int, b: int, p: int, order: int, count: int, rng: random.Random) -> List[Point]:
    """
    Exact uniform sampling over E(F_p) (including O with prob 1/#E and
    2-torsion points with prob 1/#E).
    """
    pts: List[Point] = []
    for _ in range(count):
        if rng.randrange(order) == 0:
            pts.append(None)
        else:
            pts.append(random_affine_point(a, b, p, rng))
    return pts


def build_factor_base(a: int, b: int, p: int, B: int) -> List[Tuple[int, int]]:
    """F = {P in E(F_p) : 0 <= x(P) < B}, sorted by (x, y), counting +-P pairs consistently."""
    F: List[Tuple[int, int]] = []
    for x in range(min(B, p)):
        rhs = (x * x * x + a * x + b) % p
        y = sqrt_mod_p(rhs, p)
        if y is not None:
            if y == 0:
                F.append((x, 0))
            else:
                y1, y2 = (y, p - y) if y < p - y else (p - y, y)
                F.append((x, y1))
                F.append((x, y2))
    return F


# ---------------------------------------------------------------------------
# Fast exact decomposition counters (batch-inverted)
# ---------------------------------------------------------------------------

def subtract_target_from_F(R: Point, F: List[Tuple[int, int]], a: int, p: int) -> List[Point]:
    """Computes [R - P for P in F] using 1 batch modular inversion."""
    if R is None:
        return [(x, (-y) % p) for (x, y) in F]
    rx, ry = R
    # R - P = R + (-P) where -P = (px, -py)
    diff_indices: List[int] = []
    diff_dx: List[int] = []
    out: List[Point] = [None] * len(F)

    for i, (px, py) in enumerate(F):
        if rx == px:
            # R + (px, -py): if ry == py then R == P so R - P = O; else R == -P so R - P = 2R
            if ry == py:
                out[i] = None
            else:
                out[i] = ec_add(R, (px, (-py) % p), a, p)
        else:
            diff_indices.append(i)
            diff_dx.append((px - rx) % p)

    invs = batch_inv(diff_dx, p)
    for idx, inv_dx in zip(diff_indices, invs):
        px, py = F[idx]
        neg_py = (-py) % p
        lam = ((neg_py - ry) * inv_dx) % p
        x3 = (lam * lam - rx - px) % p
        y3 = (lam * (rx - x3) - ry) % p
        out[idx] = (x3, y3)
    return out


def count_m2_decompositions(targets: List[Point], F: List[Tuple[int, int]], a: int, p: int) -> Tuple[List[int], List[int]]:
    """
    For each target R, returns:
      - multi_counts[t]: exact number of unordered multisets {i <= j} with F[i] + F[j] = R
      - strict_counts[t]: exact number of unordered distinct pairs {i < j} with F[i] + F[j] = R
    """
    f_index: Dict[Point, int] = {pt: i for i, pt in enumerate(F)}
    multi_counts: List[int] = []
    strict_counts: List[int] = []
    for R in targets:
        diffs = subtract_target_from_F(R, F, a, p)
        cm = 0
        cs = 0
        for i, Q in enumerate(diffs):
            j = f_index.get(Q)
            if j is not None:
                if j >= i:
                    cm += 1
                    if j > i:
                        cs += 1
        multi_counts.append(cm)
        strict_counts.append(cs)
    return multi_counts, strict_counts


def count_m3_decompositions(targets: List[Point], F: List[Tuple[int, int]], a: int, p: int) -> Tuple[List[int], List[int]]:
    """
    For each target R, returns:
      - multi_counts[t]: exact number of unordered multisets {i <= j <= k} with F[i] + F[j] + F[k] = R
      - strict_counts[t]: exact number of unordered distinct triples {i < j < k} with F[i] + F[j] + F[k] = R
    """
    nF = len(F)
    # Precompute all pair sums F[i] + F[j] for i <= j using batch inversion per i
    pair_multi: Dict[Point, List[int]] = defaultdict(list)
    pair_strict: Dict[Point, List[int]] = defaultdict(list)

    for i in range(nF):
        Pi = F[i]
        xi, yi = Pi
        # i == j: 2*Pi
        s_dbl = ec_add(Pi, Pi, a, p)
        pair_multi[s_dbl].append(i)

        # j > i
        diff_js: List[int] = []
        diff_dx: List[int] = []
        for j in range(i + 1, nF):
            xj, yj = F[j]
            if xi == xj:
                s_eq = ec_add(Pi, (xj, yj), a, p)
                pair_multi[s_eq].append(j)
                pair_strict[s_eq].append(j)
            else:
                diff_js.append(j)
                diff_dx.append((xj - xi) % p)
        invs = batch_inv(diff_dx, p)
        for j, inv_dx in zip(diff_js, invs):
            xj, yj = F[j]
            lam = ((yj - yi) * inv_dx) % p
            x3 = (lam * lam - xi - xj) % p
            y3 = (lam * (xi - x3) - yi) % p
            s_pt = (x3, y3)
            pair_multi[s_pt].append(j)
            pair_strict[s_pt].append(j)

    for js in pair_multi.values():
        js.sort()
    for js in pair_strict.values():
        js.sort()

    multi_counts: List[int] = []
    strict_counts: List[int] = []
    for R in targets:
        diffs = subtract_target_from_F(R, F, a, p)
        cm = 0
        cs = 0
        for k, S in enumerate(diffs):
            jm = pair_multi.get(S)
            if jm is not None:
                cm += bisect.bisect_right(jm, k)
            js = pair_strict.get(S)
            if js is not None:
                cs += bisect.bisect_left(js, k)
        multi_counts.append(cm)
        strict_counts.append(cs)
    return multi_counts, strict_counts


# ---------------------------------------------------------------------------
# Statistical helpers: Wilson 95% CI, normal 95% CI for mean, z-score
# ---------------------------------------------------------------------------

def wilson_ci_95(k: int, n: int) -> Tuple[float, float]:
    z = 1.959963984540054
    p_hat = k / n
    denom = 1.0 + z * z / n
    center = (p_hat + z * z / (2.0 * n)) / denom
    half = (z / denom) * math.sqrt(p_hat * (1.0 - p_hat) / n + z * z / (4.0 * n * n))
    return (max(0.0, center - half), min(1.0, center + half))


def mean_ci_95(xs: List[int]) -> Tuple[float, float, float]:
    n = len(xs)
    mu = sum(xs) / n
    var = sum((x - mu) ** 2 for x in xs) / (n - 1)
    se = math.sqrt(var / n)
    z = 1.959963984540054
    return (mu, mu - z * se, mu + z * se)


# ---------------------------------------------------------------------------
# Cross-check against brute force at 16 bits
# ---------------------------------------------------------------------------

def verify_against_bruteforce(a: int, b: int, p: int) -> Dict:
    rng = random.Random(20261205)
    order_bsgs = exact_curve_order(a, b, p, rng)
    order_bf = exact_curve_order_bruteforce(a, b, p)
    assert order_bsgs == order_bf, f"Order mismatch: {order_bsgs} vs {order_bf}"

    # Verify m=2 and m=3 counts on 50 random targets against naive nested loops
    B2 = ceil_nth_root(p, 2)
    F2 = build_factor_base(a, b, p, B2)
    B3 = ceil_nth_root(p, 3)
    F3 = build_factor_base(a, b, p, B3)
    targets = sample_uniform_points(a, b, p, order_bf, 50, rng)

    m2_fast, s2_fast = count_m2_decompositions(targets, F2, a, p)
    m3_fast, s3_fast = count_m3_decompositions(targets, F3, a, p)

    # Brute force m=2
    bf_m2 = defaultdict(int)
    bf_s2 = defaultdict(int)
    for i in range(len(F2)):
        for j in range(i, len(F2)):
            s = ec_add(F2[i], F2[j], a, p)
            bf_m2[s] += 1
            if j > i:
                bf_s2[s] += 1
    for t, R in enumerate(targets):
        assert m2_fast[t] == bf_m2.get(R, 0), f"m=2 multi mismatch at {t}"
        assert s2_fast[t] == bf_s2.get(R, 0), f"m=2 strict mismatch at {t}"

    # Brute force m=3
    bf_m3 = defaultdict(int)
    bf_s3 = defaultdict(int)
    for i in range(len(F3)):
        for j in range(i, len(F3)):
            sij = ec_add(F3[i], F3[j], a, p)
            for k in range(j, len(F3)):
                s = ec_add(sij, F3[k], a, p)
                bf_m3[s] += 1
                if i < j < k:
                    bf_s3[s] += 1
    for t, R in enumerate(targets):
        assert m3_fast[t] == bf_m3.get(R, 0), f"m=3 multi mismatch at {t}"
        assert s3_fast[t] == bf_s3.get(R, 0), f"m=3 strict mismatch at {t}"

    # Also compute exact full-group population fractions & means at 16 bits
    exact_16bit = {}
    for m_chk, F_chk, bf_m, bf_s in ((2, F2, bf_m2, bf_s2), (3, F3, bf_m3, bf_s3)):
        nF = len(F_chk)
        lam = (nF ** m_chk) / (math.factorial(m_chk) * order_bf)
        pred = 1.0 - math.exp(-lam)
        fset = set(F_chk)
        triv_pts = {None} if m_chk == 2 else fset
        nontriv_sum = sum(v for k, v in bf_m.items() if k not in triv_pts)
        nz_m = sum(1 for v in bf_m.values() if v > 0)
        nz_s = sum(1 for v in bf_s.values() if v > 0)
        exact_16bit[f"m{m_chk}"] = {
            "F_size": nF,
            "lambda": round(lam, 6),
            "pred_frac": round(pred, 6),
            "exact_pop_frac_multi": round(nz_m / order_bf, 6),
            "exact_pop_mean_multi": round(sum(bf_m.values()) / order_bf, 6),
            "exact_pop_nontriv_mean_multi": round(nontriv_sum / (order_bf - len(triv_pts)), 6),
            "exact_pop_frac_strict": round(nz_s / order_bf, 6),
            "exact_pop_mean_strict": round(sum(bf_s.values()) / order_bf, 6),
        }

    return {
        "order_bsgs_equals_bruteforce": True,
        "order_16bit": order_bf,
        "m2_bruteforce_50_targets_exact": True,
        "m3_bruteforce_50_targets_exact": True,
        "exact_full_group_16bit": exact_16bit,
    }


def main() -> None:
    t0 = time.monotonic()
    rng = random.Random(314159265)

    # 5 prime sizes spanning 16 to 24 bits: 16, 18, 20, 22, 24 bits
    bit_sizes = [16, 18, 20, 22, 24]
    N_SAMPLES = 3000  # >= 2000 random points R per (size, m)

    curves = []
    for bits in bit_sizes:
        # Deterministic prime near 3/4 of the bit range (genuine bits-bit prime)
        base = (1 << (bits - 1)) + (1 << (bits - 2)) + rng.randrange(1 << (bits - 4))
        p = next_prime(base)
        assert p.bit_length() == bits
        # Pick non-singular curve y^2 = x^3 + ax + b (mod p)
        while True:
            a = rng.randrange(1, p)
            b = rng.randrange(1, p)
            if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p != 0:
                break
        order = exact_curve_order(a, b, p, rng)
        curves.append({"bits": bits, "p": p, "a": a, "b": b, "order": order})

    # Self-check at 16 bits against full brute force
    bf_check = verify_against_bruteforce(curves[0]["a"], curves[0]["b"], curves[0]["p"])

    rows = []
    in_ci_multi_count = 0
    in_ci_strict_count = 0

    for c in curves:
        bits, p, a, b, order = c["bits"], c["p"], c["a"], c["b"], c["order"]
        for m in (2, 3):
            B = ceil_nth_root(p, m)
            F = build_factor_base(a, b, p, B)
            f_size = len(F)
            lam = (f_size ** m) / (math.factorial(m) * order)
            pred_frac = 1.0 - math.exp(-lam)

            # Exact combinatorial count of unordered multisets & distinct sets
            comb_multi = math.comb(f_size + m - 1, m)
            comb_strict = math.comb(f_size, m)
            # For m=3, exact count of trivial {P, -P, Q} cancellations (ignoring 2-torsion negligible correction)
            pairs_neg = sum(1 for (x, y) in F if y != 0) // 2
            triv_multi = pairs_neg if m == 2 else pairs_neg * f_size
            triv_strict = pairs_neg if m == 2 else pairs_neg * (f_size - 2)
            lam_nontriv_multi = (comb_multi - triv_multi) / order
            lam_nontriv_strict = (comb_strict - triv_strict) / order

            sample_rng = random.Random(100000 * bits + 100 * m + 7)
            targets = sample_uniform_points(a, b, p, order, N_SAMPLES, sample_rng)

            if m == 2:
                mc, sc = count_m2_decompositions(targets, F, a, p)
                triv_targets = [i for i, R in enumerate(targets) if R is None]
            else:
                mc, sc = count_m3_decompositions(targets, F, a, p)
                fset = set(F)
                triv_targets = [i for i, R in enumerate(targets) if R in fset]
            triv_set = set(triv_targets)
            mc_nontriv = [v for i, v in enumerate(mc) if i not in triv_set]
            mean_nt, mean_nt_lo, mean_nt_hi = mean_ci_95(mc_nontriv)

            # Multiset statistics (matches literal hypothesis R = P1 + ... + Pm, Pi in F)
            k_multi = sum(1 for v in mc if v > 0)
            frac_multi = k_multi / N_SAMPLES
            ci_lo_m, ci_hi_m = wilson_ci_95(k_multi, N_SAMPLES)
            in_ci_m = ci_lo_m <= pred_frac <= ci_hi_m
            if in_ci_m:
                in_ci_multi_count += 1
            mean_m, mean_lo_m, mean_hi_m = mean_ci_95(mc)
            z_multi = (frac_multi - pred_frac) / math.sqrt(pred_frac * (1.0 - pred_frac) / N_SAMPLES)

            # Distinct-element statistics (comparison)
            k_strict = sum(1 for v in sc if v > 0)
            frac_strict = k_strict / N_SAMPLES
            ci_lo_s, ci_hi_s = wilson_ci_95(k_strict, N_SAMPLES)
            in_ci_s = ci_lo_s <= pred_frac <= ci_hi_s
            if in_ci_s:
                in_ci_strict_count += 1
            mean_s, mean_lo_s, mean_hi_s = mean_ci_95(sc)
            z_strict = (frac_strict - pred_frac) / math.sqrt(pred_frac * (1.0 - pred_frac) / N_SAMPLES)

            # Empirical count distribution (0, 1, 2, >=3) vs Poisson(lam)
            hist_obs = [
                sum(1 for v in mc if v == 0),
                sum(1 for v in mc if v == 1),
                sum(1 for v in mc if v == 2),
                sum(1 for v in mc if v >= 3),
            ]
            p0 = math.exp(-lam)
            p1 = lam * p0
            p2 = 0.5 * lam * lam * p0
            p3p = max(1e-12, 1.0 - p0 - p1 - p2)
            hist_exp = [N_SAMPLES * x for x in (p0, p1, p2, p3p)]
            chi2_poisson = sum((o - e) ** 2 / e for o, e in zip(hist_obs, hist_exp))

            rows.append({
                "bits": bits,
                "p": p,
                "a": a,
                "b": b,
                "order": order,
                "m": m,
                "B": B,
                "F_size": f_size,
                "N": N_SAMPLES,
                "lambda": round(lam, 6),
                "lambda_nontriv_multi": round(lam_nontriv_multi, 6),
                "lambda_nontriv_strict": round(lam_nontriv_strict, 6),
                "pred_frac": round(pred_frac, 6),
                "obs_frac_multi": round(frac_multi, 6),
                "ci95_multi": [round(ci_lo_m, 6), round(ci_hi_m, 6)],
                "in_ci95_multi": in_ci_m,
                "z_multi": round(z_multi, 3),
                "mean_reps_multi": round(mean_m, 6),
                "mean_ci95_multi": [round(mean_lo_m, 6), round(mean_hi_m, 6)],
                "trivial_targets_sampled": len(triv_targets),
                "mean_reps_nontriv_multi": round(mean_nt, 6),
                "mean_ci95_nontriv_multi": [round(mean_nt_lo, 6), round(mean_nt_hi, 6)],
                "obs_frac_strict": round(frac_strict, 6),
                "ci95_strict": [round(ci_lo_s, 6), round(ci_hi_s, 6)],
                "in_ci95_strict": in_ci_s,
                "z_strict": round(z_strict, 3),
                "mean_reps_strict": round(mean_s, 6),
                "poisson_hist_obs_0_1_2_3p": hist_obs,
                "poisson_chi2_df3": round(chi2_poisson, 3),
            })

    elapsed = round(time.monotonic() - t0, 3)
    output = {
        "ok": True,
        "n_sizes": len(bit_sizes),
        "n_samples_per_cell": N_SAMPLES,
        "total_cells": len(rows),
        "in_ci95_multi_cells": in_ci_multi_count,
        "in_ci95_strict_cells": in_ci_strict_count,
        "bruteforce_check": bf_check,
        "elapsed_s": elapsed,
        "results": rows,
    }
    print(json.dumps(output))


if __name__ == "__main__":
    main()
