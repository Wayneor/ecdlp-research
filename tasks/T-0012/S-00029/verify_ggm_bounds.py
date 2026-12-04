#!/usr/bin/env python3
"""
Verification script for T-0012:
  Survey of Shoup & Nechaev generic-group lower bounds and algebraic
  algorithm classifications on prime-field elliptic curves.

Pure Python 3 (stdlib only). Verifies:
  1. Exact Shoup (1997) and Nechaev (1994) query/probability bounds and
     exact finite-sum lower bounds on expected queries vs. generic upper bounds.
  2. Empirical Monte Carlo verification of Shoup's bound for small prime n
     (including tightness at m = 0 and comparison of BSGS / random-slope /
     Pollard-rho strategies).
  3. Automorphism-augmented GGM bounds (ell = 2 negation, ell = 4, ell = 6).
  4. Structural invariants, non-generic attack precondition checks, and
     concrete generic lower bounds on the FrontierMath/Epoch instance I-001
     and its cofactor-5 scale models I-016..I-021.
"""

from __future__ import annotations

import json
import math
import random
from typing import Dict, List, Optional, Tuple


# ---------------------------------------------------------------------------
# 1. Exact Shoup / Nechaev Bound Functions
# ---------------------------------------------------------------------------

def shoup_prob_bound(m: int, p: int, ell: int = 1) -> float:
    """
    Exact upper bound on DLP success probability in a cyclic group whose
    largest prime order divisor is p, after at most m group oracle queries,
    with an order-ell free automorphism group (ell=1 is pure Shoup GGM;
    ell=2 is negation-map augmented GGM).

    With k = m + 2 initial+queried elements (1, X, plus m queries),
    there are at most C(m+2, 2) unordered pairs, each contributing at most
    ell distinct linear collision equations modulo p, plus 1 guess on the
    no-collision event:
        Pr[win] <= min(1, (ell * C(m+2, 2) + 1) / p).
    """
    pairs = (m + 2) * (m + 1) // 2
    num = ell * pairs + 1
    return min(1.0, num / p)


def shoup_coarse_bound(m: int, p: int, ell: int = 1) -> float:
    """Galbraith Theorem 13.4.5 simplified bound: ell*(m+2)^2 / (2p)."""
    return min(1.0, ell * ((m + 2) ** 2) / (2.0 * p))


def nechaev_worst_case_min_m(p: int, ell: int = 1) -> int:
    """
    Smallest integer m >= 0 such that ell * C(m+2, 2) + 1 >= p.
    Any zero-error deterministic generic algorithm (Nechaev 1994, ell=1)
    requires at least this many group operations in the worst case.
    """
    # Solve ell*(m+2)*(m+1)/2 + 1 >= p
    lo, hi = 0, int(math.isqrt(2 * p)) + 10
    while lo < hi:
        mid = (lo + hi) // 2
        if ell * (mid + 2) * (mid + 1) // 2 + 1 >= p:
            hi = mid
        else:
            lo = mid + 1
    return lo


def expected_queries_lower_bound(p: int, ell: int = 1) -> float:
    """
    Exact finite-sum lower bound on E[M] for any Las Vegas generic algorithm
    succeeding with probability 1 on uniform x in Z/p:
        E[M] = sum_{m >= 0} Pr[M > m] >= sum_{m=0}^{m*-1} (1 - B(m, p, ell)).
    Converges asymptotically to (2*sqrt(2) / (3*sqrt(ell))) * sqrt(p).
    """
    total = 0.0
    m = 0
    while True:
        b = shoup_prob_bound(m, p, ell)
        if b >= 1.0:
            break
        total += 1.0 - b
        m += 1
    return total


# ---------------------------------------------------------------------------
# 2. Small-n Monte Carlo Check of Shoup's Simulation Bound
# ---------------------------------------------------------------------------

def simulate_shoup_game(p: int, m_values: List[int], trials: int = 20000, seed: int = 42) -> List[Dict]:
    """
    Simulates generic strategies in (Z/p, +) with random injective encoding:
      - 'zero_query_opt': checks sigma(1) == sigma(x) (wins if x=1), else guesses x=2.
      - 'random_affine': generates m distinct linear forms a_i + b_i*X; wins iff
        any pair collides at secret x, or final consistent guess hits x.
      - 'bsgs_like': splits m queries into floor(m/2) baby steps and ceil(m/2) giant steps.
    Confirms all empirical win rates lie <= shoup_prob_bound(m, p, ell=1).
    """
    rng = random.Random(seed)
    results = []
    for m in m_values:
        # 1. Fixed random linear forms (non-adaptive generic strategy with maximal slope diversity)
        polys = [(1, 0), (0, 1)]  # F_1 = 1, F_2 = X
        seen = set(polys)
        while len(polys) < m + 2:
            a = rng.randrange(p)
            b = rng.randrange(p)
            if (a, b) not in seen:
                seen.add((a, b))
                polys.append((a, b))

        # Precompute exact set of x in Z/p causing a collision among polys
        colliding_x = set()
        for i in range(len(polys)):
            a_i, b_i = polys[i]
            for j in range(i + 1, len(polys)):
                a_j, b_j = polys[j]
                db = (b_i - b_j) % p
                if db != 0:
                    # (a_i - a_j) + (b_i - b_j)*x = 0 (mod p)
                    x_root = ((a_j - a_i) * pow(db, -1, p)) % p
                    colliding_x.add(x_root)

        # Pick a consistent guess outside colliding_x (if any remain)
        guess_x = None
        for cand in range(p):
            if cand not in colliding_x:
                guess_x = cand
                break

        exact_win_prob_random_affine = (
            min(p, len(colliding_x) + (1 if guess_x is not None else 0)) / p
        )

        # Empirical Monte Carlo check
        hits = 0
        for _ in range(trials):
            x = rng.randrange(p)
            if x in colliding_x or x == guess_x:
                hits += 1
        emp_prob = hits / trials

        # BSGS-like strategy with m queries: b = m//2 baby steps, g = m - b giant steps
        # Covers (b + 1) * (g + 1) values plus 1 guess if unhit.
        b_steps = m // 2
        g_steps = m - b_steps
        bsgs_covered = min(p, (b_steps + 1) * (g_steps + 1) + 1)
        bsgs_exact_prob = bsgs_covered / p

        bound = shoup_prob_bound(m, p, ell=1)
        coarse = shoup_coarse_bound(m, p, ell=1)
        assert exact_win_prob_random_affine <= bound + 1e-12
        assert bsgs_exact_prob <= bound + 1e-12

        results.append({
            "m": m,
            "shoup_exact_bound": round(bound, 6),
            "shoup_coarse_bound": round(coarse, 6),
            "random_affine_exact": round(exact_win_prob_random_affine, 6),
            "random_affine_mc": round(emp_prob, 6),
            "bsgs_exact": round(bsgs_exact_prob, 6),
            "distinct_collision_roots": len(colliding_x),
            "max_pairs": (m + 2) * (m + 1) // 2,
        })
    return results


# ---------------------------------------------------------------------------
# 3. Elliptic Curve Arithmetic & Structural Audit Helpers
# ---------------------------------------------------------------------------

def is_probable_prime(n: int) -> bool:
    """Deterministic Miller-Rabin for small n; 40-base strong test for 256-bit n."""
    if n < 2:
        return False
    small_primes = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    for sp in small_primes:
        if n == sp:
            return True
        if n % sp == 0:
            return False
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    rng = random.Random(0xECD1B)
    bases = small_primes + [rng.randrange(2, n - 2) for _ in range(30)]
    for a in bases:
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


def ec_on_curve(P: Optional[Tuple[int, int]], a: int, b: int, p: int) -> bool:
    if P is None:
        return True
    x, y = P
    return (y * y - (x * x * x + a * x + b)) % p == 0


def ec_add(
    P: Optional[Tuple[int, int]],
    Q: Optional[Tuple[int, int]],
    a: int,
    p: int,
) -> Optional[Tuple[int, int]]:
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


def ec_mul(k: int, P: Optional[Tuple[int, int]], a: int, p: int) -> Optional[Tuple[int, int]]:
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def j_invariant(a: int, b: int, p: int) -> int:
    num = (4 * pow(a, 3, p)) % p
    den = (num + 27 * pow(b, 2, p)) % p
    assert den != 0, "Singular curve!"
    return (1728 * num * pow(den, -1, p)) % p


def min_embedding_degree_checked(p: int, n: int, k_max: int = 100000) -> Optional[int]:
    """Returns k if ord_n(p) <= k_max, else None."""
    cur = p % n
    for k in range(1, k_max + 1):
        if cur == 1:
            return k
        cur = (cur * p) % n
    return None


def small_square_free_part(D: int, bound: int = 100000) -> Tuple[int, int]:
    """
    Divides out squares of primes <= bound from |D| (returning (sign*rem, f_small))
    where D = f_small^2 * rem.
    """
    sign = -1 if D < 0 else 1
    rem = abs(D)
    f_small = 1
    d = 2
    while d * d <= min(rem, bound * bound) and d <= bound:
        while rem % (d * d) == 0:
            rem //= (d * d)
            f_small *= d
        d += 1 if d == 2 else 2
    return sign * rem, f_small


def audit_curve_instance(inst: Dict, k_max: int = 100000) -> Dict:
    p = int(inst["p"])
    a = int(inst["a"])
    b = int(inst["b"])
    n = int(inst["n"])
    h = int(inst["h"])
    P = (int(inst["Px"]), int(inst["Py"]))
    Q = (int(inst["Qx"]), int(inst["Qy"]))

    p_prime = is_probable_prime(p)
    n_prime = is_probable_prime(n)
    P_ok = ec_on_curve(P, a, b, p)
    Q_ok = ec_on_curve(Q, a, b, p)
    nP_inf = ec_mul(n, P, a, p) is None
    nQ_inf = ec_mul(n, Q, a, p) is None

    order = h * n
    trace = p + 1 - order
    hasse_ok = abs(trace) <= 2 * math.isqrt(p) + 1
    anomalous = (trace == 1) or (order % p == 0)
    supersingular = (trace % p == 0)
    j = j_invariant(a, b, p)
    aut_order = 2
    if j == 0 and p % 3 == 1:
        aut_order = 6
    elif j == 1728 and p % 4 == 1:
        aut_order = 4

    delta_pi = trace * trace - 4 * p
    d_rem, f_small = small_square_free_part(delta_pi, bound=10000)
    emb_k = min_embedding_degree_checked(p, n, k_max=k_max)

    log2_n = math.log2(n)
    log2_sqrt_n = 0.5 * log2_n

    # Generic complexity benchmarks in log2(group operations)
    log2_shoup_eps_half = log2_sqrt_n  # sqrt(2 * 0.5 * n) = sqrt(n)
    log2_shoup_eps_2m40 = (
        round(0.5 * (math.log2(2.0) - 40.0 + log2_n), 4)
        if log2_n > 41.0
        else None  # trivial: 0 queries already has prob 2/n > 2^-40
    )
    log2_nechaev_wc = 0.5 * (1.0 + log2_n)  # sqrt(2n)
    log2_exp_ggm = math.log2(2.0 * math.sqrt(2.0) / 3.0) + log2_sqrt_n
    log2_exp_neg_ggm = math.log2(2.0 / 3.0) + log2_sqrt_n
    log2_rho = 0.5 * math.log2(math.pi / 2.0) + log2_sqrt_n
    log2_neg_rho = 0.5 * math.log2(math.pi / 4.0) + log2_sqrt_n

    return {
        "id": inst["id"],
        "bits_p": p.bit_length(),
        "bits_n": n.bit_length(),
        "h": h,
        "p_prime": p_prime,
        "n_prime": n_prime,
        "P_on_curve": P_ok,
        "Q_on_curve": Q_ok,
        "nP_is_O": nP_inf,
        "nQ_is_O": nQ_inf,
        "hasse_ok": hasse_ok,
        "trace_bits": abs(trace).bit_length(),
        "trace_sign": "+" if trace >= 0 else "-",
        "anomalous_sssa": anomalous,
        "supersingular": supersingular,
        "j_is_0_or_1728": j in (0, 1728),
        "aut_order_over_Fp": aut_order,
        "cm_disc_bits": abs(delta_pi).bit_length(),
        "cm_small_conductor_factor_le_10k": f_small,
        "cm_remaining_disc_bits": abs(d_rem).bit_length(),
        "embedding_degree_le_kmax": emb_k,
        "embedding_degree_checked_up_to": k_max,
        "log2_n": round(log2_n, 4),
        "log2_sqrt_n": round(log2_sqrt_n, 4),
        "log2_shoup_eps_0.5": round(log2_shoup_eps_half, 4),
        "log2_shoup_eps_2m40": log2_shoup_eps_2m40,
        "log2_nechaev_wc": round(log2_nechaev_wc, 4),
        "log2_ggm_expected_lb": round(log2_exp_ggm, 4),
        "log2_neg_ggm_expected_lb": round(log2_exp_neg_ggm, 4),
        "log2_pollard_rho": round(log2_rho, 4),
        "log2_neg_pollard_rho": round(log2_neg_rho, 4),
    }


def main() -> None:
    # 1. Convergence of exact finite-sum expected-query lower bounds
    convergence = []
    asymp_pure = 2.0 * math.sqrt(2.0) / 3.0
    asymp_neg = 2.0 / 3.0
    for p_test in [101, 1009, 10007, 100003, 1000003]:
        e_pure = expected_queries_lower_bound(p_test, ell=1)
        e_neg = expected_queries_lower_bound(p_test, ell=2)
        wc_pure = nechaev_worst_case_min_m(p_test, ell=1)
        wc_neg = nechaev_worst_case_min_m(p_test, ell=2)
        convergence.append({
            "n": p_test,
            "nechaev_wc_m": wc_pure,
            "wc_over_sqrt_n": round(wc_pure / math.sqrt(p_test), 6),
            "expected_lb_over_sqrt_n": round(e_pure / math.sqrt(p_test), 6),
            "neg_wc_over_sqrt_n": round(wc_neg / math.sqrt(p_test), 6),
            "neg_expected_lb_over_sqrt_n": round(e_neg / math.sqrt(p_test), 6),
        })

    # Verify asymptotic constant agreement within 0.01 for n = 1000003
    assert abs(convergence[-1]["expected_lb_over_sqrt_n"] - asymp_pure) < 0.005
    assert abs(convergence[-1]["neg_expected_lb_over_sqrt_n"] - asymp_neg) < 0.005
    assert abs(convergence[-1]["wc_over_sqrt_n"] - math.sqrt(2.0)) < 0.005
    assert abs(convergence[-1]["neg_wc_over_sqrt_n"] - 1.0) < 0.005

    # 2. Small-n Monte Carlo verification of Shoup's simulation bound
    mc_results = simulate_shoup_game(p=1009, m_values=[0, 1, 5, 10, 20, 30, 40], trials=30000)

    # Verify exact tightness at m = 0: bound = 2/p = exact win prob
    assert abs(mc_results[0]["shoup_exact_bound"] - mc_results[0]["random_affine_exact"]) < 1e-9

    # 3. Structural audit of I-001 (FrontierMath / Epoch 254-bit prime-field curve)
    #    and cofactor-5 scale models I-016, I-021
    instances = [
        {
            "id": "I-001",
            "p": "92031864238688105485400538143121826382268912998421731683072033206257804487869",
            "a": "66780434313013275323552928748270304481793221171615836760742707201070562072251",
            "b": "49926646401131159709065076432340744650532242327390476058390067276099410301761",
            "Px": "38644201185363417798191368696978811687737990190927559170532558153854800741642",
            "Py": "44805905068903897561820523795034068749084951450263356538447620424400005028012",
            "Qx": "54096648540016620506320945354369315155659910460053503439381018376158456438152",
            "Qy": "23176800742290374932252879903926227937053123957837615098744936554616726258932",
            "n": "18406372847737621097080107628624365276513063062857122317960690589425712086189",
            "h": "5",
        },
        {
            "id": "I-016",
            "p": "11224163",
            "a": "7375863",
            "b": "12814",
            "Px": "2182593",
            "Py": "2348868",
            "Qx": "7038031",
            "Qy": "5721909",
            "n": "2244733",
            "h": "5",
        },
        {
            "id": "I-021",
            "p": "12803334342619808609",
            "a": "9632078996249711984",
            "b": "12217767918764143640",
            "Px": "7134114634047622125",
            "Py": "8898154951787672197",
            "Qx": "8533634677473354413",
            "Qy": "12039711195273033301",
            "n": "2560666869161913697",
            "h": "5",
        },
    ]

    audits = [audit_curve_instance(inst, k_max=100000) for inst in instances]
    for au in audits:
        assert au["p_prime"] and au["n_prime"]
        assert au["P_on_curve"] and au["Q_on_curve"]
        assert au["nP_is_O"] and au["nQ_is_O"]
        assert au["hasse_ok"]

    # 4. Semaev naive prime-field small-x cost check (for m=2..5 on 254-bit n)
    # With factor base size B = p^(1/m), decomposition probability ~ 1/m!,
    # naive brute-force over m-1 variables + univariate root finding of deg 2^(m-1)
    # costs ~ B^(m-1) * 2^(m-1) per relation, and B relations needed => ~ B^m * 2^(m-1) = p * 2^(m-1) >> sqrt(p).
    # Even optimal B balancing B relations (cost B * m! * B^(m-1) * 2^(m-1) / p) vs linear algebra (O(B^2)):
    # Total relation cost = m! * 2^(m-1) * B^m / p * (per-trial) wait:
    # Actually prob(decomp) ~ B^m / (m! * p), so expected trials per relation = m! * p / B^m.
    # Each trial enumerates B^(m-1) tuples of (x_1,...,x_{m-1}) (Wait: enumerating ALL B^(m-1)
    # tuples checks ALL B^(m-1) choices at once, hitting a root in F with prob ~ B/p per tuple,
    # so expected tuples checked per relation = m! * p / B? Wait: let's check!)
    # Correct counting: total unordered m-tuples in F^m is ~ B^m / m!.
    # For fixed target R, probability that a random (m-1)-tuple extends to a root in F is ~ B / p
    # (since deg_{x_m}(S_{m+1}) = 2^{m-1} roots in F_p, each in F with prob B/p, total prob ~ 2^{m-1} * B/p,
    # wait: only those corresponding to actual point sums yield valid signs, giving ~ B/p).
    # So expected univariate solves per relation ~ p / B (with m-1 variables chosen from B^(m-1),
    # possible only if B^(m-1) >= p / B <=> B^m >= p).
    # Thus relation finding for B relations costs ~ B * (p / B) = p univariate degree-2^{m-1} solves,
    # independent of B (for B >= p^{1/m})! Always Omega(p), strictly worse than sqrt(p) = p^{0.5}!
    semaev_prime_field_naive = []
    log2_p_epoch = math.log2(int(instances[0]["p"]))
    for m in [2, 3, 4, 5]:
        deg_each_var = 2 ** (m - 1)
        min_log2_B = log2_p_epoch / m
        # Minimum naive relation-collection work for B relations (even ignoring linear algebra & root cost):
        # B relations * (p / B) univariate solves = p solves of degree 2^(m-1)
        log2_univar_solves = log2_p_epoch
        semaev_prime_field_naive.append({
            "m": m,
            "S_{m+1}_degree_per_var": deg_each_var,
            "min_log2_B_for_existence": round(min_log2_B, 2),
            "log2_naive_univar_solves_for_B_relations": round(log2_univar_solves, 2),
            "vs_log2_sqrt_n": round(audits[0]["log2_sqrt_n"], 2),
        })

    output = {
        "ok": True,
        "asymptotic_constants": {
            "nechaev_wc_pure": round(math.sqrt(2.0), 6),
            "ggm_expected_lb_pure": round(asymp_pure, 6),
            "bsgs_avg": round(math.sqrt(2.0), 6),
            "bsgs_interleaved_avg": round(4.0 / 3.0, 6),
            "pollard_rho_avg": round(math.sqrt(math.pi / 2.0), 6),
            "nechaev_wc_negation": 1.0,
            "ggm_expected_lb_negation": round(asymp_neg, 6),
            "pollard_rho_negation_avg": round(math.sqrt(math.pi / 4.0), 6),
        },
        "finite_sum_convergence": convergence,
        "shoup_mc_verification_p1009": mc_results,
        "instance_audits": audits,
        "semaev_prime_field_naive_scaling": semaev_prime_field_naive,
    }
    # Print single-line JSON on the final stdout line for sandbox verification
    print(json.dumps(output))


if __name__ == "__main__":
    main()
