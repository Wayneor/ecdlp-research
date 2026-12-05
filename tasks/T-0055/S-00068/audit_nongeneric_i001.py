#!/usr/bin/env python3
"""
Reproducible algebraic precondition audit of FrontierMath ECDLP instance I-001
(and its 24-bit cofactor-5 scale model I-016) against published non-generic
prime-field ECDLP approaches.

Pure Python standard library only. Prints a deterministic JSON report to stdout.
"""

import json
import math

# ---------------------------------------------------------------------------
# Public instance parameters (exact from ECDLP AI / Epoch FrontierMath)
# ---------------------------------------------------------------------------
I001 = {
    "id": "I-001",
    "p": 92031864238688105485400538143121826382268912998421731683072033206257804487869,
    "a": 66780434313013275323552928748270304481793221171615836760742707201070562072251,
    "b": 49926646401131159709065076432340744650532242327390476058390067276099410301761,
    "P": (
        38644201185363417798191368696978811687737990190927559170532558153854800741642,
        44805905068903897561820523795034068749084951450263356538447620424400005028012,
    ),
    "Q": (
        54096648540016620506320945354369315155659910460053503439381018376158456438152,
        23176800742290374932252879903926227937053123957837615098744936554616726258932,
    ),
    "n": 18406372847737621097080107628624365276513063062857122317960690589425712086189,
    "h": 5,
}

I016 = {
    "id": "I-016",
    "p": 11224163,
    "a": 7375863,
    "b": 12814,
    "P": (2182593, 2348868),
    "Q": (7038031, 5721909),
    "n": 2244733,
    "h": 5,
}

# Known factorizations to verify independently by exact product + strong PRP
I001_N_MINUS_1_FACTORS = [
    2,
    2,
    23,
    613,
    1489,
    51107327756035783,
    66527854564877510011,
    64467157784386614394756842980429,
]

I001_N_PLUS_1_SMALL_FACTORS = [
    2,
    3,
    3,
    5,
    727,
    21275057,
]

I001_ABS_D_FACTORS = [
    55457343919,
    310599204902293,
    15447545659708173247,
    1053325411482188634971922306405199,
]

I001_TWIST_SMALL_FACTORS = [
    5,
    11,
    11,
    61,
    1949,
    70261807605347610043609,
]

MR_BASES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37,
    41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
)


def is_strong_prp(m: int) -> bool:
    """25-base Miller-Rabin strong probable prime check (deterministic for m < 2^64)."""
    if m < 2:
        return False
    for sp in MR_BASES:
        if m == sp:
            return True
        if m % sp == 0:
            return False
    d = m - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for base in MR_BASES:
        if base >= m:
            continue
        x = pow(base, d, m)
        if x == 1 or x == m - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % m
            if x == m - 1:
                break
        else:
            return False
    return True


def smooth_part(val: int, bound: int = 1_000_000):
    """Extract all prime factors <= bound by wheel trial division."""
    rem = abs(val)
    factors = {}
    smooth_prod = 1
    for d in (2, 3):
        while rem % d == 0:
            factors[d] = factors.get(d, 0) + 1
            smooth_prod *= d
            rem //= d
    d = 5
    step = 2
    while d <= bound and d * d <= rem:
        if rem % d == 0:
            cnt = 0
            while rem % d == 0:
                cnt += 1
                rem //= d
                smooth_prod *= d
            factors[d] = cnt
        d += step
        step = 6 - step
    if 1 < rem <= bound:
        factors[rem] = factors.get(rem, 0) + 1
        smooth_prod *= rem
        rem = 1
    return factors, smooth_prod, rem


def tonelli_shanks(n_val: int, p: int):
    """Compute a square root of n_val modulo odd prime p, or None if non-residue."""
    n_val %= p
    if n_val == 0:
        return 0
    if pow(n_val, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n_val, (p + 1) // 4, p)
    q = p - 1
    s = 0
    while (q & 1) == 0:
        q >>= 1
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t_v = pow(n_val, q, p)
    r = pow(n_val, (q + 1) // 2, p)
    while t_v != 1:
        i = 1
        tmp = (t_v * t_v) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b_v = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b_v * b_v) % p
        t_v = (t_v * c) % p
        r = (r * b_v) % p
    return r


def on_curve(pt, a: int, b: int, p: int) -> bool:
    if pt is None:
        return True
    x, y = pt
    return (y * y - (x * x * x + a * x + b)) % p == 0


def ec_add(P, Q, a: int, p: int):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def ec_mul(k: int, P, a: int, p: int):
    R = None
    Q = P
    while k > 0:
        if k & 1:
            R = ec_add(R, Q, a, p)
        Q = ec_add(Q, Q, a, p)
        k >>= 1
    return R


def j_invariant(a: int, b: int, p: int) -> int:
    four_a3 = (4 * pow(a, 3, p)) % p
    denom = (four_a3 + 27 * pow(b, 2, p)) % p
    assert denom != 0, "Singular curve!"
    return (1728 * four_a3 * pow(denom, -1, p)) % p


def velu_5_isogeny(a: int, b: int, p: int, n: int, P, Q):
    """Find a rational 5-torsion point T and compute Velu's 5-isogeny E -> E/<T>."""
    T = None
    seed_x = None
    for x in range(1, 500):
        rhs = (x * x * x + a * x + b) % p
        y = tonelli_shanks(rhs, p)
        if y is None:
            continue
        cand = ec_mul(n, (x, y), a, p)
        if cand is not None:
            assert ec_mul(5, cand, a, p) is None
            T = cand
            seed_x = x
            break
    assert T is not None, "Failed to find rational 5-torsion point"
    T2 = ec_add(T, T, a, p)
    half_kernel = [T, T2]

    v = 0
    w_sum = 0
    for xq, yq in half_kernel:
        gx = (3 * xq * xq + a) % p
        gy = (-2 * yq) % p
        vq = (2 * gx) % p
        uq = (gy * gy) % p
        v = (v + vq) % p
        w_sum = (w_sum + uq + xq * vq) % p

    a_prime = (a - 5 * v) % p
    b_prime = (b - 7 * w_sum) % p

    def phi(pt):
        x, y = pt
        dx = 0
        dy = 0
        for xq, yq in half_kernel:
            gx = (3 * xq * xq + a) % p
            gy = (-2 * yq) % p
            vq = (2 * gx) % p
            uq = (gy * gy) % p
            inv1 = pow((x - xq) % p, -1, p)
            inv2 = (inv1 * inv1) % p
            inv3 = (inv2 * inv1) % p
            dx = (dx + vq * inv1 + uq * inv2) % p
            dy = (dy - uq * 2 * y * inv3 - vq * y * inv2) % p
        return ((x + dx) % p, (y + dy) % p)

    P_prime = phi(P)
    Q_prime = phi(Q)
    assert on_curve(P_prime, a_prime, b_prime, p)
    assert on_curve(Q_prime, a_prime, b_prime, p)
    assert ec_mul(n, P_prime, a_prime, p) is None
    assert ec_mul(n, Q_prime, a_prime, p) is None

    j_e = j_invariant(a, b, p)
    j_ep = j_invariant(a_prime, b_prime, p)
    return {
        "seed_x": seed_x,
        "T_order_verified": 5,
        "j_E": str(j_e),
        "j_E_prime": str(j_ep),
        "j_changed": j_e != j_ep,
        "j_E_prime_special": j_ep in (0, 1728),
        "phi_P_on_E_prime": True,
        "phi_Q_on_E_prime": True,
        "phi_preserves_order_n": True,
    }


def audit_i001():
    p, a, b = I001["p"], I001["a"], I001["b"]
    P, Q = I001["P"], I001["Q"]
    n, h = I001["n"], I001["h"]

    assert is_strong_prp(p)
    assert is_strong_prp(n)
    assert on_curve(P, a, b, p)
    assert on_curve(Q, a, b, p)
    assert ec_mul(n, P, a, p) is None
    assert ec_mul(n, Q, a, p) is None

    order_E = h * n
    t = p + 1 - order_E
    D = t * t - 4 * p
    twist_order = p + 1 + t

    assert abs(t) <= 2 * math.isqrt(p)
    assert n > 4 * math.isqrt(p)  # uniquely pins #E = 5n in Hasse interval
    assert t != 1                 # non-anomalous
    assert t % p != 0             # ordinary (non-supersingular)

    j_e = j_invariant(a, b, p)
    assert j_e not in (0, 1728)

    # Verify exact factorization of n - 1 and maximal embedding degree k = n - 1
    prod_nm1 = 1
    for f in I001_N_MINUS_1_FACTORS:
        assert is_strong_prp(f)
        prod_nm1 *= f
    assert prod_nm1 == n - 1

    assert pow(p, n - 1, n) == 1
    for q_fac in set(I001_N_MINUS_1_FACTORS):
        assert pow(p, (n - 1) // q_fac, n) != 1
    embedding_degree_maximal = True

    # Verify exact factorization of n + 1
    rem_np1 = n + 1
    for f in I001_N_PLUS_1_SMALL_FACTORS:
        assert is_strong_prp(f)
        assert rem_np1 % f == 0
        rem_np1 //= f
    assert is_strong_prp(rem_np1)

    # Verify exact factorization of |D| and fundamental discriminant
    prod_D = 1
    for f in I001_ABS_D_FACTORS:
        assert is_strong_prp(f)
        prod_D *= f
    assert prod_D == abs(D)
    assert len(set(I001_ABS_D_FACTORS)) == len(I001_ABS_D_FACTORS)  # squarefree
    assert D % 4 == 1  # fundamental discriminant D_K = D, conductor f = 1

    # Verify twist order factorization
    rem_twist = twist_order
    for f in I001_TWIST_SMALL_FACTORS:
        assert rem_twist % f == 0
        rem_twist //= f
    assert is_strong_prp(rem_twist)

    # Smoothness audit of p - 1 and p + 1 up to B = 1,000,000
    pm1_facs, pm1_smooth, pm1_rem = smooth_part(p - 1, 1_000_000)
    pp1_facs, pp1_smooth, pp1_rem = smooth_part(p + 1, 1_000_000)
    # Also verify known 31-bit prime factor of p + 1
    pp1_mid_prime = 1453817093
    assert is_strong_prp(pp1_mid_prime)
    assert pp1_rem % pp1_mid_prime == 0
    pp1_rem_after_mid = pp1_rem // pp1_mid_prime

    # 5-torsion & Velu 5-isogeny structure
    d_mod_5 = D % 5
    legendre_d_5 = 1 if d_mod_5 in (1, 4) else (-1 if d_mod_5 in (2, 3) else 0)
    assert t % 5 == 0
    assert legendre_d_5 == 1
    iso5 = velu_5_isogeny(a, b, p, n, P, Q)

    return {
        "id": "I-001",
        "p_bits": p.bit_length(),
        "n_bits": n.bit_length(),
        "cofactor": h,
        "p_prp": True,
        "n_prp": True,
        "P_Q_order_n": True,
        "trace_t": str(t),
        "hasse_unique_order_5n": True,
        "anomalous": False,
        "supersingular": False,
        "j_special": False,
        "embedding_degree_equals_n_minus_1": embedding_degree_maximal,
        "D_bits": abs(D).bit_length(),
        "D_log2": round(math.log2(abs(D)), 4),
        "D_mod_4": D % 4,
        "D_squarefree": True,
        "D_fundamental_conductor_1": True,
        "D_prime_factor_count": len(I001_ABS_D_FACTORS),
        "p_minus_1_smooth_B1e6": pm1_smooth,
        "p_minus_1_smooth_B1e6_bits": round(math.log2(pm1_smooth), 3),
        "p_minus_1_cofactor_bits": pm1_rem.bit_length(),
        "p_minus_1_small_factors": {str(k): v for k, v in pm1_facs.items()},
        "p_plus_1_smooth_B1e6": pp1_smooth,
        "p_plus_1_smooth_B1e6_bits": round(math.log2(pp1_smooth), 3),
        "p_plus_1_mid_prime": pp1_mid_prime,
        "p_plus_1_cofactor_bits": pp1_rem_after_mid.bit_length(),
        "n_plus_1_largest_prime_bits": rem_np1.bit_length(),
        "twist_largest_prime_bits": rem_twist.bit_length(),
        "five_splits_in_O_K": legendre_d_5 == 1,
        "t_mod_5": t % 5,
        "velu_5_isogeny": iso5,
    }


def audit_i016():
    p, a, b = I016["p"], I016["a"], I016["b"]
    P, Q = I016["P"], I016["Q"]
    n, h = I016["n"], I016["h"]

    assert is_strong_prp(p)
    assert is_strong_prp(n)
    assert on_curve(P, a, b, p)
    assert on_curve(Q, a, b, p)
    assert ec_mul(n, P, a, p) is None
    assert ec_mul(n, Q, a, p) is None

    t = p + 1 - h * n
    D = t * t - 4 * p
    assert abs(t) <= 2 * math.isqrt(p)
    assert t != 1 and t % p != 0

    nm1_facs, _, nm1_rem = smooth_part(n - 1, 10_000)
    if nm1_rem > 1:
        assert is_strong_prp(nm1_rem)
        nm1_facs[nm1_rem] = 1

    # Exact embedding degree k = ord_n(p)
    k = n - 1
    for q_fac, exp in nm1_facs.items():
        for _ in range(exp):
            if pow(p, k // q_fac, n) == 1:
                k //= q_fac

    pm1_facs, pm1_smooth, pm1_rem = smooth_part(p - 1, 10_000)
    if pm1_rem > 1:
        assert is_strong_prp(pm1_rem)
        pm1_facs[pm1_rem] = 1
    pm1_largest_prime = max(pm1_facs.keys())

    iso5 = velu_5_isogeny(a, b, p, n, P, Q)
    return {
        "id": "I-016",
        "p_bits": p.bit_length(),
        "n_bits": n.bit_length(),
        "cofactor": h,
        "trace_t": t,
        "D": D,
        "D_log2": round(math.log2(abs(D)), 4),
        "embedding_degree": k,
        "embedding_degree_ratio": round(k / (n - 1), 6),
        "p_minus_1_factors": {str(kf): vf for kf, vf in sorted(pm1_facs.items())},
        "p_minus_1_largest_prime_bits": pm1_largest_prime.bit_length(),
        "velu_5_isogeny": iso5,
    }


def main():
    res_i001 = audit_i001()
    res_i016 = audit_i016()
    output = {
        "ok": True,
        "i001": res_i001,
        "i016_scale_model": res_i016,
    }
    print(json.dumps(output, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
