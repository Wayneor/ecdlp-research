"""Pure-Python stdlib modular Cantor-Zassenhaus root-finder and Semaev S_3/S_4 pipeline over F_p.

Implements:
- Deterministic Miller-Rabin primality testing and Tonelli-Shanks modular square roots
- Univariate polynomial arithmetic over F_p[X] with linear-factor modular exponentiation
- Randomized Cantor-Zassenhaus root-finding over F_p (exact distinct roots + multiplicities)
- Short Weierstrass elliptic-curve arithmetic over F_p and quadratic-twist lifting
- Exact modular specialization of Semaev's summation polynomials S_2, S_3, and S_4
  via Semaev's closed form for S_3 and the 4x4 Sylvester resultant for S_4
- Point-sum lifting verification: every curve x-coordinate root lifts to a point tuple summing to O
"""

from __future__ import annotations

from dataclasses import dataclass
import random
from typing import Dict, List, Optional, Sequence, Tuple


# ---------------------------------------------------------------------------
# Number-theoretic primitives (pure stdlib)
# ---------------------------------------------------------------------------

def is_prime(n: int) -> bool:
    """Deterministic Miller-Rabin primality test for all 64-bit integers."""
    if n < 2:
        return False
    small_primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for sp in small_primes:
        if n == sp:
            return True
        if n % sp == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    # Deterministic witness set for all n < 2^64 (Sinclair / Jaeschke)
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


def legendre_symbol(a: int, p: int) -> int:
    """Return Legendre symbol (a/p) in {0, 1, -1} for odd prime p."""
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p - 1) >> 1, p)
    return 1 if r == 1 else -1


def tonelli_shanks(n: int, p: int) -> Optional[int]:
    """Return r in [0, p) with r^2 == n (mod p), or None if n is a non-residue."""
    n %= p
    if n == 0:
        return 0
    if p == 2:
        return n
    if pow(n, (p - 1) >> 1, p) != 1:
        return None
    if (p & 3) == 3:
        return pow(n, (p + 1) >> 2, p)

    # Factor p - 1 = q * 2^s with q odd
    q = p - 1
    s = 0
    while (q & 1) == 0:
        q >>= 1
        s += 1

    # Find smallest quadratic non-residue z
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


def find_non_residue(p: int) -> int:
    """Return the smallest quadratic non-residue modulo odd prime p."""
    d = 2
    while pow(d, (p - 1) >> 1, p) != p - 1:
        d += 1
    return d


# ---------------------------------------------------------------------------
# Univariate polynomial arithmetic over F_p[X]
# Representation: list of ints [c_0, c_1, ..., c_d] with 0 <= c_i < p, c_d != 0.
# The zero polynomial is represented by [].
# ---------------------------------------------------------------------------

Poly = List[int]


def poly_trim(a: Poly, p: int) -> Poly:
    """Normalize coefficients modulo p and strip trailing zeros."""
    res = [c % p for c in a]
    while res and res[-1] == 0:
        res.pop()
    return res


def poly_deg(a: Poly) -> int:
    """Return degree of polynomial (-1 for the zero polynomial)."""
    return len(a) - 1


def poly_monic(a: Poly, p: int) -> Poly:
    """Return monic associate of a nonzero polynomial over F_p."""
    a = poly_trim(a, p)
    if not a:
        return []
    lc = a[-1]
    if lc == 1:
        return a
    inv = pow(lc, -1, p)
    return [(c * inv) % p for c in a]


def poly_eval(a: Poly, x: int, p: int) -> int:
    """Evaluate a(x) mod p using Horner's rule."""
    acc = 0
    x %= p
    for c in reversed(a):
        acc = (acc * x + c) % p
    return acc


def poly_add(a: Poly, b: Poly, p: int) -> Poly:
    """Return (a + b) mod p."""
    na, nb = len(a), len(b)
    if na < nb:
        a, b = b, a
        na, nb = nb, na
    res = list(a)
    for i in range(nb):
        v = res[i] + b[i]
        res[i] = v - p if v >= p else v
    while res and res[-1] == 0:
        res.pop()
    return res


def poly_sub(a: Poly, b: Poly, p: int) -> Poly:
    """Return (a - b) mod p."""
    na, nb = len(a), len(b)
    n = na if na >= nb else nb
    res = [0] * n
    for i in range(na):
        res[i] = a[i]
    for i in range(nb):
        v = res[i] - b[i]
        res[i] = v + p if v < 0 else v
    while res and res[-1] == 0:
        res.pop()
    return res


def poly_mul(a: Poly, b: Poly, p: int) -> Poly:
    """Return (a * b) mod p using schoolbook multiplication."""
    if not a or not b:
        return []
    na, nb = len(a), len(b)
    res = [0] * (na + nb - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    res[i + j] += ai * bj
    res = [c % p for c in res]
    while res and res[-1] == 0:
        res.pop()
    return res


def poly_sqr(a: Poly, p: int) -> Poly:
    """Return a^2 mod p exploiting symmetry of cross terms."""
    if not a:
        return []
    n = len(a)
    res = [0] * (2 * n - 1)
    for i in range(n):
        ai = a[i]
        if ai:
            res[2 * i] += ai * ai
            two_ai = ai << 1
            for j in range(i + 1, n):
                aj = a[j]
                if aj:
                    res[i + j] += two_ai * aj
    res = [c % p for c in res]
    while res and res[-1] == 0:
        res.pop()
    return res


def poly_divmod(a: Poly, b: Poly, p: int) -> Tuple[Poly, Poly]:
    """Return (q, r) with a = q*b + r and deg(r) < deg(b) over F_p."""
    if not b:
        raise ZeroDivisionError("Polynomial division by zero")
    na, nb = len(a), len(b)
    if na < nb:
        return [], list(a)
    r = list(a)
    inv_lc = 1 if b[-1] == 1 else pow(b[-1], -1, p)
    q = [0] * (na - nb + 1)
    deg_b = nb - 1
    for shift in range(na - nb, -1, -1):
        lead = r[shift + deg_b]
        if lead:
            coef = (lead * inv_lc) % p
            q[shift] = coef
            for j in range(nb):
                r[shift + j] = (r[shift + j] - coef * b[j]) % p
    while q and q[-1] == 0:
        q.pop()
    while r and r[-1] == 0:
        r.pop()
    return q, r


def poly_mod_monic(a: Poly, mod_monic: Poly, p: int) -> Poly:
    """Reduce polynomial a modulo a monic polynomial mod_monic over F_p."""
    na, nm = len(a), len(mod_monic)
    if na < nm:
        return a
    r = list(a)
    deg_m = nm - 1
    for shift in range(na - nm, -1, -1):
        lead = r[shift + deg_m]
        if lead:
            for j in range(deg_m):
                r[shift + j] = (r[shift + j] - lead * mod_monic[j]) % p
            r[shift + deg_m] = 0
    r = r[:deg_m]
    while r and r[-1] == 0:
        r.pop()
    return r


def poly_gcd(a: Poly, b: Poly, p: int) -> Poly:
    """Return monic gcd(a, b) over F_p."""
    a = poly_trim(a, p)
    b = poly_trim(b, p)
    while b:
        _, r = poly_divmod(a, b, p)
        a, b = b, r
    return poly_monic(a, p)


def poly_from_roots(roots: Sequence[int], p: int) -> Poly:
    """Construct monic polynomial prod_{r in roots} (X - r) mod p."""
    res = [1]
    for r in roots:
        r_mod = (-r) % p
        # Multiply res by (X + r_mod)
        nxt = [0] * (len(res) + 1)
        for i, c in enumerate(res):
            nxt[i] = (nxt[i] + c * r_mod) % p
            nxt[i + 1] = (nxt[i + 1] + c) % p
        res = nxt
    return res


def _poly_mul_linear_mod_monic(u: Poly, shift_a: int, mod_monic: Poly, p: int) -> Poly:
    """Compute u(X) * (X + shift_a) mod mod_monic(X) in O(deg) field ops."""
    if not u:
        return []
    deg_m = len(mod_monic) - 1
    n = len(u)
    # Compute v(X) = X*u(X) + shift_a*u(X), degree <= deg_m
    v = [0] * (n + 1)
    if shift_a:
        for i in range(n):
            v[i] = (v[i] + u[i] * shift_a) % p
            v[i + 1] = u[i]
    else:
        for i in range(n):
            v[i + 1] = u[i]
    if len(v) > deg_m:
        lead = v[deg_m]
        if lead:
            for j in range(deg_m):
                v[j] = (v[j] - lead * mod_monic[j]) % p
        v = v[:deg_m]
    while v and v[-1] == 0:
        v.pop()
    return v


def poly_pow_linear_mod(
    shift_a: int,
    exp: int,
    mod_monic: Poly,
    p: int,
    stats: Optional[Dict[str, int]] = None,
) -> Poly:
    """Compute (X + shift_a)^exp mod mod_monic over F_p via MSB binary exponentiation.

    Each squaring costs O(d^2) field ops; each multiplication by (X + shift_a) costs O(d).
    """
    deg_m = len(mod_monic) - 1
    if deg_m <= 0:
        return []
    if exp == 0:
        return [1]
    shift_a %= p
    if deg_m == 1:
        # X == -mod_monic[0] (mod mod_monic)
        val = (shift_a - mod_monic[0]) % p
        out = pow(val, exp, p)
        return [out] if out else []

    # Start from the highest set bit so the base is (X + shift_a)
    bit_len = exp.bit_length()
    res: Poly = [shift_a, 1] if shift_a else [0, 1]
    sq_count = 0
    lin_count = 0
    for bit_idx in range(bit_len - 2, -1, -1):
        res = poly_mod_monic(poly_sqr(res, p), mod_monic, p)
        sq_count += 1
        if (exp >> bit_idx) & 1:
            res = _poly_mul_linear_mod_monic(res, shift_a, mod_monic, p)
            lin_count += 1
    if stats is not None:
        stats["sq_ops"] = stats.get("sq_ops", 0) + sq_count
        stats["lin_ops"] = stats.get("lin_ops", 0) + lin_count
    return res


def cantor_zassenhaus_roots(
    f: Poly,
    p: int,
    rng: Optional[random.Random] = None,
    stats: Optional[Dict[str, int]] = None,
) -> List[int]:
    """Find all distinct roots of univariate polynomial f(X) in F_p (odd prime p).

    Algorithm:
      1. Compute g(X) = gcd(f(X), X^p - X mod f(X)), which is the monic square-free
         product of all linear factors (X - r) with r in F_p.
      2. Recursively split every factor h of degree >= 2 via Cantor-Zassenhaus:
         sample random a in F_p and compute u = gcd(h, (X + a)^{(p-1)/2} - 1 mod h).
         No quadratic-formula shortcut is taken so degree-2 polynomials genuinely run CZ.

    Raises ValueError if f is the zero polynomial or p is not an odd prime > 2.
    """
    if p < 3 or (p & 1) == 0:
        raise ValueError("Cantor-Zassenhaus requires an odd prime p >= 3")
    f_monic = poly_monic(f, p)
    if not f_monic:
        raise ValueError("Zero polynomial has all elements of F_p as roots")
    d = len(f_monic) - 1
    if d == 0:
        return []
    if d == 1:
        return [(-f_monic[0]) % p]

    if rng is None:
        rng = random.Random(0x5E4A3B)

    # Step 1: linear-factor extraction g = gcd(f, X^p - X)
    xp = poly_pow_linear_mod(0, p, f_monic, p, stats=stats)
    xp_minus_x = poly_sub(xp, [0, 1], p)
    g = poly_gcd(f_monic, xp_minus_x, p)
    if stats is not None:
        stats["gcd_calls"] = stats.get("gcd_calls", 0) + 1

    deg_g = len(g) - 1
    if deg_g == 0:
        return []
    if deg_g == 1:
        return [(-g[0]) % p]

    # Step 2: Cantor-Zassenhaus equal-degree splitting (degree 1 factors)
    half_p = (p - 1) >> 1
    roots: List[int] = []
    stack: List[Poly] = [g]
    cz_trials = 0
    cz_splits = 0

    while stack:
        h = stack.pop()
        deg_h = len(h) - 1
        if deg_h == 1:
            roots.append((-h[0]) % p)
            continue
        while True:
            a = rng.randrange(p)
            cz_trials += 1
            # Compute t(X) = (X + a)^{(p-1)/2} - 1 mod h(X)
            t = poly_pow_linear_mod(a, half_p, h, p, stats=stats)
            t_minus_1 = poly_sub(t, [1], p)
            if not t_minus_1:
                continue
            u = poly_gcd(h, t_minus_1, p)
            if stats is not None:
                stats["gcd_calls"] = stats.get("gcd_calls", 0) + 1
            deg_u = len(u) - 1
            if 0 < deg_u < deg_h:
                cz_splits += 1
                q, rem = poly_divmod(h, u, p)
                assert not rem, "Internal error: non-exact quotient in CZ split"
                stack.append(u)
                stack.append(poly_monic(q, p))
                break

    if stats is not None:
        stats["cz_trials"] = stats.get("cz_trials", 0) + cz_trials
        stats["cz_splits"] = stats.get("cz_splits", 0) + cz_splits

    roots.sort()
    return roots


def cantor_zassenhaus_roots_with_mult(
    f: Poly,
    p: int,
    rng: Optional[random.Random] = None,
) -> List[Tuple[int, int]]:
    """Return sorted list of (root, multiplicity) pairs for f(X) in F_p."""
    roots = cantor_zassenhaus_roots(f, p, rng=rng)
    cur = poly_monic(f, p)
    out: List[Tuple[int, int]] = []
    for r in roots:
        lin = [(-r) % p, 1]
        mult = 0
        while len(cur) > 1:
            q, rem = poly_divmod(cur, lin, p)
            if rem:
                break
            cur = q
            mult += 1
        out.append((r, mult))
    return out


def quadratic_roots_mod_p(f: Poly, p: int) -> List[int]:
    """Independent root finder for deg(f) <= 2 over F_p via Tonelli-Shanks (for cross-checks)."""
    f = poly_trim(f, p)
    if not f:
        raise ValueError("Zero polynomial")
    d = len(f) - 1
    if d == 0:
        return []
    if d == 1:
        return [(-f[0] * pow(f[1], -1, p)) % p]
    if d > 2:
        raise ValueError("quadratic_roots_mod_p requires deg(f) <= 2")
    c, b, a = f[0], f[1], f[2]
    disc = (b * b - 4 * a * c) % p
    s = tonelli_shanks(disc, p)
    if s is None:
        return []
    inv2a = pow((2 * a) % p, -1, p)
    r1 = ((-b + s) * inv2a) % p
    if s == 0:
        return [r1]
    r2 = ((-b - s) * inv2a) % p
    return sorted((r1, r2))


# ---------------------------------------------------------------------------
# Short Weierstrass elliptic curve arithmetic over F_p
# ---------------------------------------------------------------------------

Point = Optional[Tuple[int, int]]  # None represents the point at infinity O


@dataclass(frozen=True)
class EllipticCurveFp:
    """Short Weierstrass elliptic curve E: y^2 = x^3 + a*x + b over F_p (p > 3)."""

    p: int
    a: int
    b: int

    def __post_init__(self) -> None:
        if self.p <= 3 or not is_prime(self.p):
            raise ValueError(f"p={self.p} must be a prime > 3")
        object.__setattr__(self, "a", self.a % self.p)
        object.__setattr__(self, "b", self.b % self.p)
        disc = (4 * pow(self.a, 3, self.p) + 27 * pow(self.b, 2, self.p)) % self.p
        if disc == 0:
            raise ValueError("Singular curve: 4a^3 + 27b^2 == 0 (mod p)")

    def rhs(self, x: int) -> int:
        p = self.p
        x %= p
        return (x * x * x + self.a * x + self.b) % p

    def is_on_curve(self, P: Point) -> bool:
        if P is None:
            return True
        x, y = P
        return (y * y - self.rhs(x)) % self.p == 0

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
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def double(self, P: Point) -> Point:
        return self.add(P, P)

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

    def sum_points(self, pts: Sequence[Point]) -> Point:
        acc: Point = None
        for pt in pts:
            acc = self.add(acc, pt)
        return acc

    def lift_x(self, x: int) -> List[Tuple[int, int]]:
        """Lift x in F_p to all affine points (x, y) on E(F_p)."""
        x %= self.p
        rhs = self.rhs(x)
        y = tonelli_shanks(rhs, self.p)
        if y is None:
            return []
        if y == 0:
            return [(x, 0)]
        y2 = self.p - y
        return [(x, y), (x, y2)] if y < y2 else [(x, y2), (x, y)]

    def is_curve_x(self, x: int) -> bool:
        rhs = self.rhs(x)
        return rhs == 0 or legendre_symbol(rhs, self.p) == 1

    def quadratic_twist(self, d: Optional[int] = None) -> Tuple["EllipticCurveFp", int]:
        """Return quadratic twist E^d: Y^2 = X^3 + a*d^2*X + b*d^3 (with X = d*x) and d."""
        if d is None:
            d = find_non_residue(self.p)
        d2 = (d * d) % self.p
        d3 = (d2 * d) % self.p
        return EllipticCurveFp(self.p, (self.a * d2) % self.p, (self.b * d3) % self.p), d

    def random_point(self, rng: random.Random) -> Tuple[int, int]:
        """Sample a random affine point on E(F_p)."""
        p = self.p
        while True:
            x = rng.randrange(p)
            pts = self.lift_x(x)
            if pts:
                return pts[rng.randrange(len(pts))]

    def random_twist_x(self, rng: random.Random) -> int:
        """Sample a random x in F_p lying strictly on the quadratic twist (not E(F_p))."""
        p = self.p
        while True:
            x = rng.randrange(p)
            if legendre_symbol(self.rhs(x), p) == -1:
                return x


# ---------------------------------------------------------------------------
# Semaev summation polynomials S_2, S_3, S_4 specialized over F_p[X]
# ---------------------------------------------------------------------------

def semaev_s2_poly(x1: int, p: int) -> Poly:
    """Return S_2(x1, X) = X - x1 in F_p[X]."""
    return [(-x1) % p, 1]


def semaev_s3_poly(x1: int, x2: int, a: int, b: int, p: int) -> Poly:
    """Return univariate polynomial S_3(x1, x2, X) in F_p[X] (degree <= 2).

    Semaev (2004) closed form (verified in T-0008 / S-00025):
      S_3(x1, x2, X) = (x1 - x2)^2 X^2
                       - 2 * ((x1 + x2)*(x1*x2 + a) + 2*b) X
                       + (x1*x2 - a)^2 - 4*b*(x1 + x2)
    """
    x1 %= p
    x2 %= p
    s = (x1 + x2) % p
    prod = (x1 * x2) % p
    diff = (x1 - x2) % p

    c2 = (diff * diff) % p
    c1 = (-2 * (s * (prod + a) + 2 * b)) % p
    t = (prod - a) % p
    c0 = (t * t - 4 * b * s) % p
    return poly_trim([c0, c1, c2], p)


def semaev_s3_eval(x1: int, x2: int, x3: int, a: int, b: int, p: int) -> int:
    """Evaluate S_3(x1, x2, x3) mod p directly."""
    x1 %= p
    x2 %= p
    x3 %= p
    s = (x1 + x2) % p
    prod = (x1 * x2) % p
    diff = (x1 - x2) % p
    c2 = (diff * diff) % p
    c1 = (-2 * (s * (prod + a) + 2 * b)) % p
    t = (prod - a) % p
    c0 = (t * t - 4 * b * s) % p
    return ((c2 * x3 + c1) * x3 + c0) % p


def semaev_s4_poly(x1: int, x2: int, x3: int, a: int, b: int, p: int) -> Poly:
    """Return univariate polynomial S_4(x1, x2, x3, X) in F_p[X] (degree <= 4).

    Computed via the exact 4x4 Sylvester resultant (verified in T-0008 / S-00025):
      S_4(x1, x2, x3, X) = Res_T(S_3(x1, x2, T), S_3(x3, X, T))
                         = (A*F(X) - C*D(X))^2 - (A*E(X) - B*D(X))*(B*F(X) - C*E(X))
    where:
      S_3(x1, x2, T) = A*T^2 + B*T + C   (scalars in F_p)
      S_3(x3, X, T)  = D(X)*T^2 + E(X)*T + F(X)  (degree-2 polynomials in F_p[X]).

    This exact algebraic formula also handles degenerate specializations (e.g. x1 == x2
    or 2-torsion points) without losing factors.
    """
    x1 %= p
    x2 %= p
    x3 %= p

    # Scalar coefficients of S_3(x1, x2, T) = A*T^2 + B*T + C
    s12 = (x1 + x2) % p
    p12 = (x1 * x2) % p
    d12 = (x1 - x2) % p
    A = (d12 * d12) % p
    B = (-2 * (s12 * (p12 + a) + 2 * b)) % p
    t12 = (p12 - a) % p
    C = (t12 * t12 - 4 * b * s12) % p

    # Degree-2 coefficients of S_3(x3, X, T) = D(X)*T^2 + E(X)*T + F(X)
    x3_sq = (x3 * x3) % p
    d0 = x3_sq
    d1 = (-2 * x3) % p
    d2 = 1

    e0 = (-2 * (a * x3 + 2 * b)) % p
    e1 = (-2 * (x3_sq + a)) % p
    e2 = (-2 * x3) % p

    f0 = (a * a - 4 * b * x3) % p
    f1 = (-2 * a * x3 - 4 * b) % p
    f2 = x3_sq

    # P(X) = A*F(X) - C*D(X)
    p0 = (A * f0 - C * d0) % p
    p1 = (A * f1 - C * d1) % p
    p2 = (A * f2 - C * d2) % p

    # Q(X) = A*E(X) - B*D(X)
    q0 = (A * e0 - B * d0) % p
    q1 = (A * e1 - B * d1) % p
    q2 = (A * e2 - B * d2) % p

    # R(X) = B*F(X) - C*E(X)
    r0 = (B * f0 - C * e0) % p
    r1 = (B * f1 - C * e1) % p
    r2 = (B * f2 - C * e2) % p

    # Expand P(X)^2 - Q(X)*R(X) directly (unrolled degree-4 expansion)
    c0 = (p0 * p0 - q0 * r0) % p
    c1 = (2 * p0 * p1 - q0 * r1 - q1 * r0) % p
    c2 = (p1 * p1 + 2 * p0 * p2 - q0 * r2 - q1 * r1 - q2 * r0) % p
    c3 = (2 * p1 * p2 - q1 * r2 - q2 * r1) % p
    c4 = (p2 * p2 - q2 * r2) % p

    return poly_trim([c0, c1, c2, c3, c4], p)


def _det4_mod(mat: List[List[int]], p: int) -> int:
    """Compute exact determinant of a 4x4 matrix over F_p via Gaussian elimination."""
    m = [[v % p for v in row] for row in mat]
    det = 1
    for col in range(4):
        pivot = -1
        for row in range(col, 4):
            if m[row][col] != 0:
                pivot = row
                break
        if pivot == -1:
            return 0
        if pivot != col:
            m[col], m[pivot] = m[pivot], m[col]
            det = (-det) % p
        pv = m[col][col]
        det = (det * pv) % p
        inv_pv = pow(pv, -1, p)
        for row in range(col + 1, 4):
            factor = (m[row][col] * inv_pv) % p
            if factor:
                for k in range(col, 4):
                    m[row][k] = (m[row][k] - factor * m[col][k]) % p
    return det


def semaev_s4_eval_sylvester(
    x1: int, x2: int, x3: int, x4: int, a: int, b: int, p: int
) -> int:
    """Independent reference evaluation of S_4(x1,x2,x3,x4) via 4x4 Sylvester determinant."""
    f = semaev_s3_poly(x1, x2, a, b, p)
    g = semaev_s3_poly(x3, x4, a, b, p)
    A = f[2] if len(f) > 2 else 0
    B = f[1] if len(f) > 1 else 0
    C = f[0] if len(f) > 0 else 0
    D = g[2] if len(g) > 2 else 0
    E = g[1] if len(g) > 1 else 0
    F = g[0] if len(g) > 0 else 0
    syl = [
        [A, B, C, 0],
        [0, A, B, C],
        [D, E, F, 0],
        [0, D, E, F],
    ]
    return _det4_mod(syl, p)


# ---------------------------------------------------------------------------
# End-to-end root finding & point-sum lifting pipeline
# ---------------------------------------------------------------------------

def solve_s3_roots(
    curve: EllipticCurveFp,
    x1: int,
    x2: int,
    rng: Optional[random.Random] = None,
    stats: Optional[Dict[str, int]] = None,
) -> Tuple[Poly, List[int]]:
    """Specialize S_3(x1, x2, X) and find all roots X in F_p via Cantor-Zassenhaus."""
    poly = semaev_s3_poly(x1, x2, curve.a, curve.b, curve.p)
    roots = cantor_zassenhaus_roots(poly, curve.p, rng=rng, stats=stats)
    return poly, roots


def solve_s4_roots(
    curve: EllipticCurveFp,
    x1: int,
    x2: int,
    x3: int,
    rng: Optional[random.Random] = None,
    stats: Optional[Dict[str, int]] = None,
) -> Tuple[Poly, List[int]]:
    """Specialize S_4(x1, x2, x3, X) and find all roots X in F_p via Cantor-Zassenhaus."""
    poly = semaev_s4_poly(x1, x2, x3, curve.a, curve.b, curve.p)
    roots = cantor_zassenhaus_roots(poly, curve.p, rng=rng, stats=stats)
    return poly, roots


def lift_and_verify_zero_sum(
    curve: EllipticCurveFp,
    xs: Sequence[int],
    root_x: int,
) -> Optional[Tuple[Tuple[int, int], ...]]:
    """Lift (xs..., root_x) to a tuple of affine points on E(F_p) summing to O.

    Returns a witness tuple (P_1, ..., P_m) with x(P_i) = xs[i], x(P_m) = root_x,
    and P_1 + ... + P_m == O, or None if no such lift exists on E(F_p).
    """
    all_x = list(xs) + [root_x]
    lifted = [curve.lift_x(x) for x in all_x]
    if any(not pts for pts in lifted):
        return None

    # Fix first point sign up to overall negation? Checking all sign combinations
    # is tiny (at most 2^4 = 16 for S_4) and finds an explicit valid tuple directly.
    m = len(lifted)
    # Recursive DFS over lifted point choices
    def search(idx: int, acc: Point, chosen: List[Tuple[int, int]]) -> Optional[Tuple[Tuple[int, int], ...]]:
        if idx == m:
            return tuple(chosen) if acc is None else None
        for pt in lifted[idx]:
            chosen.append(pt)
            res = search(idx + 1, curve.add(acc, pt), chosen)
            if res is not None:
                return res
            chosen.pop()
        return None

    return search(0, None, [])


def expected_signed_sum_xs(
    curve: EllipticCurveFp,
    pts: Sequence[Tuple[int, int]],
) -> List[int]:
    """Return sorted distinct finite x-coordinates of all signed sums +/- P_1 +/- ... +/- P_{m-1}."""
    k = len(pts)
    xs = set()
    # Fix sign of pts[0] to +1 (negating all signs leaves x-coordinate unchanged)
    for mask in range(1 << (k - 1)):
        acc: Point = pts[0]
        for j in range(1, k):
            pj = pts[j] if ((mask >> (j - 1)) & 1) == 0 else curve.neg(pts[j])
            acc = curve.add(acc, pj)
        if acc is not None:
            xs.add(acc[0])
    return sorted(xs)


def make_random_curve(p: int, rng: random.Random) -> EllipticCurveFp:
    """Sample a random nonsingular short Weierstrass curve over F_p."""
    while True:
        a = rng.randrange(1, p)
        b = rng.randrange(1, p)
        if (4 * pow(a, 3, p) + 27 * pow(b, 2, p)) % p != 0:
            return EllipticCurveFp(p, a, b)
