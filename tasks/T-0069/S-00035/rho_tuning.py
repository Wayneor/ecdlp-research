"""Pure-Python stdlib Teske r-adding walk & distinguished-point tuning library (T-0069).

Provides:
- Deterministic Miller-Rabin primality testing and Tonelli-Shanks modular square roots
- Short Weierstrass prime-field elliptic curve arithmetic with Montgomery batch inversion
- Rigorous cofactor-5 curve generator (#E = 5*n, n prime, verified via unique Hasse-interval BSGS)
- Reference Teske r-adding walk (S-00001/S-00020/S-00023 multiplicative-hash partition)
  with van Oorschot-Wiener distinguished points, 1-op trail restarts (start += T),
  abandonment cap L_max = kappa * 2^theta, and exact setup/restart/walk operation accounting
- Bit-identical batched solver using Montgomery batch inversion strictly across independent solves
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import random
from typing import Dict, List, Optional, Sequence, Tuple


# ---------------------------------------------------------------------------
# Number-theoretic & elliptic-curve primitives (pure stdlib)
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    """Deterministic Miller-Rabin primality test for all 64-bit integers."""
    if n < 2:
        return False
    for sp in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == sp:
            return True
        if n % sp == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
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


def tonelli_shanks(n: int, p: int) -> Optional[int]:
    """Return r in [0, p) with r^2 == n (mod p), or None if non-residue."""
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) >> 1, p) != 1:
        return None
    if (p & 3) == 3:
        return pow(n, (p + 1) >> 2, p)
    q = p - 1
    s = 0
    while (q & 1) == 0:
        q >>= 1
        s += 1
    z = 2
    while pow(z, (p - 1) >> 1, p) != p - 1:
        z += 1
    m = s
    c = pow(z, q, p)
    t = pow(n, q, p)
    r = pow(n, (q + 1) >> 1, p)
    while t != 1:
        i = 1
        tt = (t * t) % p
        while tt != 1:
            tt = (tt * tt) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r


Point = Optional[Tuple[int, int]]


class Curve:
    """Short Weierstrass curve y^2 = x^3 + a*x + b over F_p (p > 3)."""

    __slots__ = ("p", "a", "b")

    def __init__(self, p: int, a: int, b: int) -> None:
        self.p = p
        self.a = a % p
        self.b = b % p

    def on_curve(self, P: Point) -> bool:
        if P is None:
            return True
        x, y = P
        p = self.p
        return (y * y - (x * x * x + self.a * x + self.b)) % p == 0

    def neg(self, P: Point) -> Point:
        if P is None:
            return None
        return (P[0], (-P[1]) % self.p)

    def add(self, P: Point, Q: Point) -> Point:
        if P is None:
            return Q
        if Q is None:
            return P
        p = self.p
        x1, y1 = P
        x2, y2 = Q
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            lam = ((3 * x1 * x1 + self.a) * pow((2 * y1) % p, -1, p)) % p
        else:
            lam = ((y2 - y1) * pow((x2 - x1) % p, -1, p)) % p
        x3 = (lam * lam - x1 - x2) % p
        return (x3, (lam * (x1 - x3) - y1) % p)

    def mul(self, k: int, P: Point) -> Point:
        if k == 0 or P is None:
            return None
        if k < 0:
            P = self.neg(P)
            k = -k
        acc: Point = None
        addend: Point = P
        while k:
            if k & 1:
                acc = self.add(acc, addend)
            addend = self.add(addend, addend)
            k >>= 1
        return acc

    def mul2_shamir_counted(self, a: int, P: Point, b: int, Q: Point, PQ: Point) -> Tuple[Point, int]:
        """Shamir simultaneous double-and-add for a*P + b*Q, returning (point, group_ops)."""
        bits = max(a.bit_length(), b.bit_length())
        if bits == 0:
            return None, 0
        acc: Point = None
        ops = 0
        for i in range(bits - 1, -1, -1):
            if acc is not None:
                acc = self.add(acc, acc)
                ops += 1
            ba = (a >> i) & 1
            bb = (b >> i) & 1
            if ba or bb:
                addend = PQ if (ba and bb) else (P if ba else Q)
                if acc is None:
                    acc = addend
                else:
                    acc = self.add(acc, addend)
                    ops += 1
        return acc, ops

    def random_point(self, rng: random.Random) -> Tuple[int, int]:
        p = self.p
        while True:
            x = rng.randrange(p)
            rhs = (x * x * x + self.a * x + self.b) % p
            y = tonelli_shanks(rhs, p)
            if y is not None:
                return (x, y if rng.getrandbits(1) else (p - y) % p)

    def batch_add(self, Ps: List[Point], Qs: List[Point]) -> List[Point]:
        """Montgomery batch-inversion affine addition (exact fallback on edge lanes)."""
        p = self.p
        m = len(Ps)
        out: List[Point] = [None] * m
        idx: List[int] = []
        dens: List[int] = []
        for i in range(m):
            P = Ps[i]
            Q = Qs[i]
            if P is None or Q is None or P[0] == Q[0]:
                out[i] = self.add(P, Q)
            else:
                idx.append(i)
                dens.append(Q[0] - P[0])
        k = len(dens)
        if k == 0:
            return out
        pref = [0] * k
        acc = 1
        for j in range(k):
            acc = (acc * dens[j]) % p
            pref[j] = acc
        inv = pow(acc, -1, p)
        for j in range(k - 1, -1, -1):
            dj = (inv * pref[j - 1]) % p if j > 0 else inv
            inv = (inv * dens[j]) % p
            i = idx[j]
            P = Ps[i]
            Q = Qs[i]
            assert P is not None and Q is not None
            x1, y1 = P
            x2, y2 = Q
            lam = ((y2 - y1) * dj) % p
            x3 = (lam * lam - x1 - x2) % p
            out[i] = (x3, (lam * (x1 - x3) - y1) % p)
        return out

    def batch_mul2_shamir(
        self,
        a_list: List[int],
        b_list: List[int],
        P: Point,
        Q_list: List[Point],
        PQ_list: List[Point],
    ) -> Tuple[List[Point], List[int]]:
        """Batched Shamir double-and-add across independent (a_i*P + b_i*Q_i) evaluations.

        Returns exact same points and op counts as calling mul2_shamir_counted on each item.
        """
        m = len(a_list)
        if m == 0:
            return [], []
        max_bits = 0
        for a, b in zip(a_list, b_list):
            bl = max(a.bit_length(), b.bit_length())
            if bl > max_bits:
                max_bits = bl
        accs: List[Point] = [None] * m
        ops = [0] * m
        p = self.p
        a_coef = self.a

        for bit in range(max_bits - 1, -1, -1):
            # 1. Batch double all non-None accumulators
            dbl_idx: List[int] = []
            dens: List[int] = []
            for i in range(m):
                pt = accs[i]
                if pt is not None:
                    ops[i] += 1
                    if pt[1] == 0:
                        accs[i] = None
                    else:
                        dbl_idx.append(i)
                        dens.append((2 * pt[1]) % p)
            kd = len(dbl_idx)
            if kd:
                pref = [0] * kd
                acc_d = 1
                for j in range(kd):
                    acc_d = (acc_d * dens[j]) % p
                    pref[j] = acc_d
                inv = pow(acc_d, -1, p)
                for j in range(kd - 1, -1, -1):
                    dj = (inv * pref[j - 1]) % p if j > 0 else inv
                    inv = (inv * dens[j]) % p
                    i = dbl_idx[j]
                    x1, y1 = accs[i]  # type: ignore[misc]
                    lam = ((3 * x1 * x1 + a_coef) * dj) % p
                    x3 = (lam * lam - 2 * x1) % p
                    accs[i] = (x3, (lam * (x1 - x3) - y1) % p)

            # 2. Batch add selected addend where (ba | bb) != 0
            add_idx: List[int] = []
            add_Ps: List[Point] = []
            add_Qs: List[Point] = []
            for i in range(m):
                ba = (a_list[i] >> bit) & 1
                bb = (b_list[i] >> bit) & 1
                if ba or bb:
                    addend = PQ_list[i] if (ba and bb) else (P if ba else Q_list[i])
                    if accs[i] is None:
                        accs[i] = addend
                    else:
                        ops[i] += 1
                        add_idx.append(i)
                        add_Ps.append(accs[i])
                        add_Qs.append(addend)
            if add_idx:
                res = self.batch_add(add_Ps, add_Qs)
                for j, i in enumerate(add_idx):
                    accs[i] = res[j]

        return accs, ops


# ---------------------------------------------------------------------------
# Rigorous cofactor-5 curve generation over 24-32 bit primes
# ---------------------------------------------------------------------------

def _bsgs_order_multiple(E: Curve, R: Tuple[int, int]) -> Optional[int]:
    """Find M in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)] with M*R == O."""
    p = E.p
    s = math.isqrt(p)
    lo = p + 1 - 2 * s
    hi = p + 1 + 2 * s
    width = hi - lo + 1
    m = math.isqrt(width) + 1

    baby: Dict[Point, int] = {None: 0}
    cur: Point = R
    for j in range(1, m):
        if cur not in baby:
            baby[cur] = j
        cur = E.add(cur, R)

    step = E.mul(m, R)
    gamma = E.mul(lo, R)
    for i in range(m + 2):
        neg_g = E.neg(gamma)
        if neg_g in baby:
            cand = lo + i * m + baby[neg_g]
            if lo <= cand <= hi:
                return cand
        gamma = E.add(gamma, step)
    return None


@dataclass(frozen=True)
class Cofactor5Curve:
    label: str
    bits: int
    p: int
    a: int
    b: int
    n: int
    P: Tuple[int, int]

    @property
    def curve(self) -> Curve:
        return Curve(self.p, self.a, self.b)

    @property
    def sqrt_pi_n_over_2(self) -> float:
        return math.sqrt(math.pi * self.n / 2.0)

    @property
    def base_theta(self) -> int:
        return self.n.bit_length() // 4


def verify_cofactor5_curve(spec: Cofactor5Curve) -> bool:
    """Independently verify p prime, n prime, nonsingular, #E=5n unique in Hasse interval, ord(P)=n."""
    if spec.p.bit_length() != spec.bits or not is_prime(spec.p):
        return False
    if not is_prime(spec.n):
        return False
    if (4 * pow(spec.a, 3, spec.p) + 27 * pow(spec.b, 2, spec.p)) % spec.p == 0:
        return False
    s = math.isqrt(spec.p)
    lo = spec.p + 1 - 2 * s
    hi = spec.p + 1 + 2 * s
    order = 5 * spec.n
    if not (lo <= order <= hi) or spec.n <= (hi - lo):
        return False
    E = spec.curve
    if not E.on_curve(spec.P) or spec.P is None:
        return False
    if E.mul(spec.n, spec.P) is not None:
        return False
    # Check 3 deterministic points all killed by 5*n
    rng = random.Random(spec.p ^ spec.n)
    for _ in range(3):
        R = E.random_point(rng)
        if E.mul(order, R) is not None:
            return False
    return True


def generate_cofactor5_curve(
    bits: int,
    seed: int,
    label: str,
    low_band: bool = False,
) -> Cofactor5Curve:
    """Deterministically generate and rigorously verify a b-bit cofactor-5 curve (#E = 5*n, n prime)."""
    rng = random.Random(seed)
    lo_p = 1 << (bits - 1)
    hi_p = (lo_p + (lo_p >> 3)) if low_band else ((1 << bits) - 1)

    # Pick a deterministic b-bit prime p
    p = rng.randrange(lo_p | 1, hi_p, 2)
    while not is_prime(p):
        p += 2
        if p >= hi_p:
            p = lo_p | 1

    s = math.isqrt(p)
    hasse_lo = p + 1 - 2 * s
    hasse_hi = p + 1 + 2 * s
    hasse_w = hasse_hi - hasse_lo

    while True:
        a = rng.randrange(1, p)
        b = rng.randrange(1, p)
        if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p == 0:
            continue
        E = Curve(p, a, b)
        R = E.random_point(rng)
        M = _bsgs_order_multiple(E, R)
        if M is None or M % 5 != 0:
            continue
        n = M // 5
        if not is_prime(n) or n <= hasse_w:
            continue
        P = E.mul(5, R)
        if P is None or E.mul(n, P) is not None:
            continue
        spec = Cofactor5Curve(label=label, bits=bits, p=p, a=a, b=b, n=n, P=P)
        if verify_cofactor5_curve(spec):
            return spec


# ---------------------------------------------------------------------------
# Reference Teske r-adding walk + van Oorschot-Wiener DP Pollard rho
# ---------------------------------------------------------------------------

HASH_MULT = 0x9E3779B97F4A7C15
MASK64 = 0xFFFFFFFFFFFFFFFF


def partition_index(x: int, r: int) -> int:
    """Reference multiplicative-hash partition from S-00001 / S-00020 / S-00023."""
    return (((x * HASH_MULT) & MASK64) * r) >> 64


@dataclass
class SolveMetrics:
    k_true: int
    k_found: int
    walk_steps: int
    restart_ops: int
    setup_ops: int
    dp_entries: int
    abandoned_walks: int
    abandoned_steps: int
    fruitless_collisions: int

    @property
    def main_ops(self) -> int:
        return self.walk_steps + self.restart_ops

    @property
    def total_ops(self) -> int:
        return self.setup_ops + self.walk_steps + self.restart_ops


class _SolveState:
    __slots__ = (
        "k_true",
        "Q",
        "M_pts",
        "M_a",
        "M_b",
        "T_pt",
        "T_a",
        "T_b",
        "start_pt",
        "start_a",
        "start_b",
        "R",
        "a",
        "b",
        "trail_len",
        "dp_table",
        "walk_steps",
        "restart_ops",
        "setup_ops",
        "abandoned_walks",
        "abandoned_steps",
        "fruitless_collisions",
        "need_restart",
        "solved",
        "k_found",
    )

    def __init__(
        self,
        k_true: int,
        Q: Tuple[int, int],
        M_pts: List[Point],
        M_a: List[int],
        M_b: List[int],
        T_pt: Tuple[int, int],
        T_a: int,
        T_b: int,
        start_pt: Tuple[int, int],
        start_a: int,
        start_b: int,
        setup_ops: int,
    ) -> None:
        self.k_true = k_true
        self.Q = Q
        self.M_pts = M_pts
        self.M_a = M_a
        self.M_b = M_b
        self.T_pt = T_pt
        self.T_a = T_a
        self.T_b = T_b
        self.start_pt = start_pt
        self.start_a = start_a
        self.start_b = start_b
        self.R: Point = start_pt
        self.a = start_a
        self.b = start_b
        self.trail_len = 0
        self.dp_table: Dict[Tuple[int, int], Tuple[int, int]] = {}
        self.walk_steps = 0
        self.restart_ops = 0
        self.setup_ops = setup_ops
        self.abandoned_walks = 0
        self.abandoned_steps = 0
        self.fruitless_collisions = 0
        self.need_restart = False
        self.solved = False
        self.k_found = -1


def _build_single_state(
    E: Curve,
    P: Tuple[int, int],
    n: int,
    k_true: int,
    r: int,
    rng: random.Random,
) -> _SolveState:
    Q = E.mul(k_true, P)
    assert Q is not None
    PQ = E.add(P, Q)
    setup_ops = 1

    M_pts: List[Point] = []
    M_a: List[int] = []
    M_b: List[int] = []
    for _ in range(r):
        while True:
            aj = rng.randrange(1, n)
            bj = rng.randrange(1, n)
            pt, ops = E.mul2_shamir_counted(aj, P, bj, Q, PQ)
            setup_ops += ops
            if pt is not None:
                M_pts.append(pt)
                M_a.append(aj)
                M_b.append(bj)
                break

    while True:
        ta = rng.randrange(1, n)
        tb = rng.randrange(1, n)
        T_pt, ops = E.mul2_shamir_counted(ta, P, tb, Q, PQ)
        setup_ops += ops
        if T_pt is not None:
            break

    while True:
        sa = rng.randrange(1, n)
        sb = rng.randrange(1, n)
        start_pt, ops = E.mul2_shamir_counted(sa, P, sb, Q, PQ)
        setup_ops += ops
        if start_pt is not None:
            break

    return _SolveState(k_true, Q, M_pts, M_a, M_b, T_pt, ta, tb, start_pt, sa, sb, setup_ops)


def _build_states_batched(
    E: Curve,
    P: Tuple[int, int],
    n: int,
    ks: Sequence[int],
    r: int,
    seeds: Sequence[int],
) -> List[_SolveState]:
    """Build _SolveState objects using batched Shamir multiplication, bit-identical to _build_single_state."""
    m = len(ks)
    rngs = [random.Random(s) for s in seeds]
    Qs: List[Tuple[int, int]] = []
    PQs: List[Point] = []
    # Compute Q_i = k_i * P and PQ_i = P + Q_i
    for k in ks:
        q = E.mul(k, P)
        assert q is not None
        Qs.append(q)
    PQs = E.batch_add([P] * m, list(Qs))

    # Each solve needs (r + 2) random linear combinations: r multipliers, T, start
    # Draw in exact same RNG order as _build_single_state!
    setup_ops = [1] * m
    all_M_pts: List[List[Point]] = [[] for _ in range(m)]
    all_M_a: List[List[int]] = [[] for _ in range(m)]
    all_M_b: List[List[int]] = [[] for _ in range(m)]

    # Draw r multipliers in lockstep (retrying any rare None individually so RNG stays identical)
    for _ in range(r):
        a_batch = [rngs[i].randrange(1, n) for i in range(m)]
        b_batch = [rngs[i].randrange(1, n) for i in range(m)]
        pts, ops = E.batch_mul2_shamir(a_batch, b_batch, P, list(Qs), PQs)
        for i in range(m):
            setup_ops[i] += ops[i]
            pt = pts[i]
            aj, bj = a_batch[i], b_batch[i]
            while pt is None:
                aj = rngs[i].randrange(1, n)
                bj = rngs[i].randrange(1, n)
                pt, extra = E.mul2_shamir_counted(aj, P, bj, Qs[i], PQs[i])
                setup_ops[i] += extra
            all_M_pts[i].append(pt)
            all_M_a[i].append(aj)
            all_M_b[i].append(bj)

    # Draw T and start in lockstep
    ta_batch = [rngs[i].randrange(1, n) for i in range(m)]
    tb_batch = [rngs[i].randrange(1, n) for i in range(m)]
    T_pts, T_ops = E.batch_mul2_shamir(ta_batch, tb_batch, P, list(Qs), PQs)
    T_final: List[Tuple[Tuple[int, int], int, int]] = []
    for i in range(m):
        setup_ops[i] += T_ops[i]
        pt = T_pts[i]
        ta, tb = ta_batch[i], tb_batch[i]
        while pt is None:
            ta = rngs[i].randrange(1, n)
            tb = rngs[i].randrange(1, n)
            pt, extra = E.mul2_shamir_counted(ta, P, tb, Qs[i], PQs[i])
            setup_ops[i] += extra
        T_final.append((pt, ta, tb))

    sa_batch = [rngs[i].randrange(1, n) for i in range(m)]
    sb_batch = [rngs[i].randrange(1, n) for i in range(m)]
    S_pts, S_ops = E.batch_mul2_shamir(sa_batch, sb_batch, P, list(Qs), PQs)
    states: List[_SolveState] = []
    for i in range(m):
        setup_ops[i] += S_ops[i]
        pt = S_pts[i]
        sa, sb = sa_batch[i], sb_batch[i]
        while pt is None:
            sa = rngs[i].randrange(1, n)
            sb = rngs[i].randrange(1, n)
            pt, extra = E.mul2_shamir_counted(sa, P, sb, Qs[i], PQs[i])
            setup_ops[i] += extra
        t_pt, ta, tb = T_final[i]
        states.append(
            _SolveState(
                ks[i], Qs[i], all_M_pts[i], all_M_a[i], all_M_b[i],
                t_pt, ta, tb, pt, sa, sb, setup_ops[i]
            )
        )
    return states


def solve_single_serial(
    spec: Cofactor5Curve,
    k_true: int,
    r: int,
    theta: int,
    rng: random.Random,
    kappa: int = 20,
) -> SolveMetrics:
    """Reference serial single-solve Pollard rho (verifies exact equivalence with batched runner)."""
    E = spec.curve
    n = spec.n
    st = _build_single_state(E, spec.P, n, k_true, r, rng)
    dp_mask = (1 << theta) - 1
    max_trail = kappa * (1 << theta)

    while not st.solved:
        if st.need_restart:
            st.start_pt = E.add(st.start_pt, st.T_pt)
            st.start_a = (st.start_a + st.T_a) % n
            st.start_b = (st.start_b + st.T_b) % n
            st.restart_ops += 1
            st.R = st.start_pt
            st.a = st.start_a
            st.b = st.start_b
            st.trail_len = 0
            st.need_restart = (st.R is None)
            if st.need_restart:
                continue

        assert st.R is not None
        idx = (((st.R[0] * HASH_MULT) & MASK64) * r) >> 64
        st.R = E.add(st.R, st.M_pts[idx])
        st.a = (st.a + st.M_a[idx]) % n
        st.b = (st.b + st.M_b[idx]) % n
        st.walk_steps += 1
        st.trail_len += 1

        if st.R is None:
            if st.b != 0:
                st.k_found = ((-st.a) * pow(st.b, -1, n)) % n
                st.solved = True
            else:
                st.fruitless_collisions += 1
                st.abandoned_walks += 1
                st.abandoned_steps += st.trail_len
                st.need_restart = True
            continue

        if (st.R[0] & dp_mask) == 0:
            prev = st.dp_table.get(st.R)
            if prev is not None:
                a_old, b_old = prev
                db = (st.b - b_old) % n
                if db != 0:
                    st.k_found = ((a_old - st.a) * pow(db, -1, n)) % n
                    st.solved = True
                else:
                    st.fruitless_collisions += 1
                    st.abandoned_walks += 1
                    st.abandoned_steps += st.trail_len
                    st.need_restart = True
            else:
                st.dp_table[st.R] = (st.a, st.b)
                st.need_restart = True
        elif st.trail_len >= max_trail:
            st.abandoned_walks += 1
            st.abandoned_steps += st.trail_len
            st.need_restart = True

    return SolveMetrics(
        k_true=st.k_true,
        k_found=st.k_found,
        walk_steps=st.walk_steps,
        restart_ops=st.restart_ops,
        setup_ops=st.setup_ops,
        dp_entries=len(st.dp_table),
        abandoned_walks=st.abandoned_walks,
        abandoned_steps=st.abandoned_steps,
        fruitless_collisions=st.fruitless_collisions,
    )


def solve_batch_independent(
    spec: Cofactor5Curve,
    ks: Sequence[int],
    r: int,
    theta: int,
    seeds: Sequence[int],
    kappa: int = 20,
    batch_size: int = 128,
) -> List[SolveMetrics]:
    """Run independent Pollard-rho solves using Montgomery batch inversion across active solves.

    Each solve is bit-identical to solve_single_serial(spec, ks[i], r, theta, Random(seeds[i])).
    """
    E = spec.curve
    p = spec.p
    n = spec.n
    e_add = E.add
    dp_mask = (1 << theta) - 1
    max_trail = kappa * (1 << theta)
    total = len(ks)
    results: List[Optional[SolveMetrics]] = [None] * total
    h_mult = HASH_MULT
    m64 = MASK64

    next_idx = 0
    active: List[Tuple[int, _SolveState]] = []

    def refill() -> None:
        nonlocal next_idx
        need = min(batch_size - len(active), total - next_idx)
        if need <= 0:
            return
        sl_ks = ks[next_idx : next_idx + need]
        sl_seeds = seeds[next_idx : next_idx + need]
        states = _build_states_batched(E, spec.P, n, sl_ks, r, sl_seeds)
        for offset, st in enumerate(states):
            active.append((next_idx + offset, st))
        next_idx += need

    refill()

    while active:
        m = len(active)
        sums: List[Point] = [None] * m
        is_restart = [False] * m
        chosen_idx = [0] * m
        inv_pos: List[int] = []
        inv_P: List[Tuple[int, int]] = []
        inv_Q: List[Tuple[int, int]] = []
        dens: List[int] = []
        pref: List[int] = []
        acc_prod = 1

        for pos in range(m):
            _, st = active[pos]
            if st.need_restart:
                is_restart[pos] = True
                P_pt = st.start_pt
                Q_pt = st.T_pt
            else:
                P_pt = st.R
                idx = (((P_pt[0] * h_mult) & m64) * r) >> 64  # type: ignore[index]
                chosen_idx[pos] = idx
                Q_pt = st.M_pts[idx]

            if P_pt is None or Q_pt is None or P_pt[0] == Q_pt[0]:
                sums[pos] = e_add(P_pt, Q_pt)
            else:
                dx = Q_pt[0] - P_pt[0]
                inv_pos.append(pos)
                inv_P.append(P_pt)
                inv_Q.append(Q_pt)
                dens.append(dx)
                acc_prod = (acc_prod * dx) % p
                pref.append(acc_prod)

        k_inv = len(inv_pos)
        if k_inv:
            inv = pow(acc_prod, -1, p)
            for j in range(k_inv - 1, -1, -1):
                dj = (inv * pref[j - 1]) % p if j > 0 else inv
                inv = (inv * dens[j]) % p
                x1, y1 = inv_P[j]
                x2, y2 = inv_Q[j]
                lam = ((y2 - y1) * dj) % p
                x3 = (lam * lam - x1 - x2) % p
                sums[inv_pos[j]] = (x3, (lam * (x1 - x3) - y1) % p)

        still_active: List[Tuple[int, _SolveState]] = []
        for pos in range(m):
            orig_i, st = active[pos]
            res_pt = sums[pos]
            if is_restart[pos]:
                st.start_pt = res_pt
                st.start_a = (st.start_a + st.T_a) % n
                st.start_b = (st.start_b + st.T_b) % n
                st.restart_ops += 1
                st.R = st.start_pt
                st.a = st.start_a
                st.b = st.start_b
                st.trail_len = 0
                st.need_restart = (st.R is None)
                still_active.append((orig_i, st))
                continue

            idx = chosen_idx[pos]
            st.R = res_pt
            st.a = (st.a + st.M_a[idx]) % n
            st.b = (st.b + st.M_b[idx]) % n
            st.walk_steps += 1
            st.trail_len += 1

            if res_pt is None:
                if st.b != 0:
                    st.k_found = ((-st.a) * pow(st.b, -1, n)) % n
                    st.solved = True
                else:
                    st.fruitless_collisions += 1
                    st.abandoned_walks += 1
                    st.abandoned_steps += st.trail_len
                    st.need_restart = True
            elif (res_pt[0] & dp_mask) == 0:
                prev = st.dp_table.get(res_pt)
                if prev is not None:
                    a_old, b_old = prev
                    db = (st.b - b_old) % n
                    if db != 0:
                        st.k_found = ((a_old - st.a) * pow(db, -1, n)) % n
                        st.solved = True
                    else:
                        st.fruitless_collisions += 1
                        st.abandoned_walks += 1
                        st.abandoned_steps += st.trail_len
                        st.need_restart = True
                else:
                    st.dp_table[res_pt] = (st.a, st.b)
                    st.need_restart = True
            elif st.trail_len >= max_trail:
                st.abandoned_walks += 1
                st.abandoned_steps += st.trail_len
                st.need_restart = True

            if st.solved:
                results[orig_i] = SolveMetrics(
                    k_true=st.k_true,
                    k_found=st.k_found,
                    walk_steps=st.walk_steps,
                    restart_ops=st.restart_ops,
                    setup_ops=st.setup_ops,
                    dp_entries=len(st.dp_table),
                    abandoned_walks=st.abandoned_walks,
                    abandoned_steps=st.abandoned_steps,
                    fruitless_collisions=st.fruitless_collisions,
                )
            else:
                still_active.append((orig_i, st))

        active = still_active
        if len(active) <= (batch_size >> 1) and next_idx < total:
            refill()

    return [r for r in results if r is not None]


# ---------------------------------------------------------------------------
# Statistics, Pareto frontier, and theoretical predictions
# ---------------------------------------------------------------------------

def mean_ci95(vals: Sequence[float]) -> Tuple[float, float, float]:
    """Return (mean, lo_95, hi_95) using normal approximation."""
    n = len(vals)
    mu = sum(vals) / n
    var = sum((v - mu) ** 2 for v in vals) / (n - 1) if n > 1 else 0.0
    se = math.sqrt(var / n)
    half = 1.959963984540054 * se
    return mu, mu - half, mu + half


def theoretical_walk_ratio(r: int, theta: int, n: int, kappa: int = 20) -> float:
    """First-order prediction for E[walk_steps] / sqrt(pi*n/2).

    Each trail of expected length D = 2^theta visits D + 1 group elements (the restart
    point S_k plus D walked steps), so walk_steps captures fraction D/(D+1) of the
    pre-collision birthday pool (consistent with S-00023's free-restart-point effect):
      c_r * D / (D + 1) + D / sqrt(pi*n/2) + kappa * c_r * D^2 / n
    """
    L0 = math.sqrt(math.pi * n / 2.0)
    D = float(1 << theta)
    c_r = 1.0 / math.sqrt(1.0 - 1.0 / r)
    return c_r * (D / (D + 1.0)) + (D / L0) + kappa * c_r * (D * D) / n


def theoretical_main_ratio(r: int, theta: int, n: int, kappa: int = 20) -> float:
    """First-order prediction for E[walk_steps + restart_ops] / sqrt(pi*n/2).

    Because each 1-op restart (start += T) contributes 1 fresh point to the birthday pool,
    walk_steps + restart_ops pays exactly 1 op per visited group element:
      c_r + D / sqrt(pi*n/2) + kappa * c_r * D^2 / n.
    """
    L0 = math.sqrt(math.pi * n / 2.0)
    D = float(1 << theta)
    c_r = 1.0 / math.sqrt(1.0 - 1.0 / r)
    return c_r + (D / L0) + kappa * c_r * (D * D) / n


def theoretical_dp_entries(r: int, theta: int, n: int) -> float:
    """Expected DP table size at collision: c_r * sqrt(pi*n/2) / (2^theta + 1)."""
    L0 = math.sqrt(math.pi * n / 2.0)
    D = float(1 << theta)
    c_r = 1.0 / math.sqrt(1.0 - 1.0 / r)
    return (c_r * L0) / (D + 1.0)


def pareto_frontier(
    rows: Sequence[Dict[str, object]],
    cost_key: str,
    mem_key: str,
) -> List[Dict[str, object]]:
    """Return non-dominated rows minimizing (cost_key, mem_key), sorted by mem_key ascending."""
    ordered = sorted(rows, key=lambda x: (float(x[mem_key]), float(x[cost_key])))
    front: List[Dict[str, object]] = []
    best_cost = float("inf")
    for row in ordered:
        c = float(row[cost_key])
        if c < best_cost:
            front.append(row)
            best_cost = c
    return front
