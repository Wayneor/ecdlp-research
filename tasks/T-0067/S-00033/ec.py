"""Pure-stdlib elliptic-curve arithmetic over F_p with instrumented op counting."""

from contextlib import contextmanager
import math

# Deterministic Miller-Rabin bases exact for all n < 3.317e24 (Sorenson & Webster 2015).
_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in _MR_BASES:
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in _MR_BASES:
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


def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p - 1) >> 1, p)
    return -1 if r == p - 1 else r


def sqrt_mod(a: int, p: int):
    """Tonelli-Shanks square root mod odd prime p, or None if non-residue."""
    a %= p
    if a == 0:
        return 0
    if p == 2:
        return a
    if pow(a, (p - 1) >> 1, p) != 1:
        return None
    if (p & 3) == 3:
        return pow(a, (p + 1) >> 2, p)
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
    t = pow(a, q, p)
    r = pow(a, (q + 1) >> 1, p)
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


class Curve:
    """Short-Weierstrass curve y^2 = x^3 + a*x + b over F_p with op counters."""

    __slots__ = ("p", "a", "b", "half_p", "ops", "_phase")

    def __init__(self, p: int, a: int, b: int):
        if p <= 3 or not is_prime(p):
            raise ValueError("p must be a prime > 3")
        a %= p
        b %= p
        if (4 * a * a * a + 27 * b * b) % p == 0:
            raise ValueError("singular curve")
        self.p = p
        self.a = a
        self.b = b
        self.half_p = (p - 1) >> 1
        self.ops = {"setup": 0, "main": 0}
        self._phase = "main"

    def reset_counts(self):
        self.ops["setup"] = 0
        self.ops["main"] = 0
        self._phase = "main"

    @contextmanager
    def setup_phase(self):
        prev = self._phase
        self._phase = "setup"
        try:
            yield
        finally:
            self._phase = prev

    @contextmanager
    def uncounted(self):
        prev = self._phase
        self._phase = None
        try:
            yield
        finally:
            self._phase = prev

    def on_curve(self, P) -> bool:
        if P is None:
            return True
        x, y = P
        p = self.p
        return (y * y - (x * x * x + self.a * x + self.b)) % p == 0

    def neg(self, P):
        if P is None:
            return None
        x, y = P
        return (x, (-y) % self.p)

    def add(self, P, Q):
        """Affine point addition / doubling. Counts 1 group op unless uncounted."""
        if self._phase is not None:
            self.ops[self._phase] += 1
        if P is None:
            return Q
        if Q is None:
            return P
        x1, y1 = P
        x2, y2 = Q
        p = self.p
        if x1 == x2:
            if (y1 + y2) % p == 0:
                return None
            lam = ((3 * x1 * x1 + self.a) * pow(2 * y1, -1, p)) % p
        else:
            lam = ((y2 - y1) * pow(x2 - x1, -1, p)) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def mul(self, k: int, P):
        """Double-and-add scalar multiplication."""
        if k == 0 or P is None:
            return None
        if k < 0:
            k = -k
            P = self.neg(P)
        R = None
        Q = P
        add = self.add
        while k:
            if k & 1:
                R = add(R, Q)
            k >>= 1
            if k:
                Q = add(Q, Q)
        return R

    def mul2(self, k1: int, P1, k2: int, P2):
        """Shamir's simultaneous scalar multiplication k1*P1 + k2*P2."""
        if k1 < 0:
            k1 = -k1
            P1 = self.neg(P1)
        if k2 < 0:
            k2 = -k2
            P2 = self.neg(P2)
        if k1 == 0:
            return self.mul(k2, P2)
        if k2 == 0:
            return self.mul(k1, P1)
        add = self.add
        P12 = add(P1, P2)
        R = None
        bits = max(k1.bit_length(), k2.bit_length())
        for i in range(bits - 1, -1, -1):
            if R is not None:
                R = add(R, R)
            b1 = (k1 >> i) & 1
            b2 = (k2 >> i) & 1
            if b1 and b2:
                R = add(R, P12)
            elif b1:
                R = add(R, P1)
            elif b2:
                R = add(R, P2)
        return R

    def random_point(self, rng):
        p = self.p
        a = self.a
        b = self.b
        while True:
            x = rng.randrange(p)
            rhs = (x * x * x + a * x + b) % p
            y = sqrt_mod(rhs, p)
            if y is not None:
                if y != 0 and rng.getrandbits(1):
                    y = p - y
                return (x, y)

    def naive_order(self) -> int:
        """Exact #E(F_p) via Legendre sum (for small primes in unit tests)."""
        p, a, b = self.p, self.a, self.b
        total = p + 1
        for x in range(p):
            total += legendre(x * x * x + a * x + b, p)
        return total

    def group_order(self, rng, max_points: int = 8):
        """Exact #E(F_p) via BSGS over the Hasse interval.

        Returns N iff a unique integer N in the Hasse interval kills a random
        point R (which rigorously proves N = #E(F_p) since #E(F_p) always kills R).
        Returns None if uniqueness is not established within max_points trials.
        """
        p = self.p
        bound = 2 * math.isqrt(p) + 1
        lo = p + 1 - bound
        hi = p + 1 + bound
        span = hi - lo + 1
        m = math.isqrt(span) + 1
        with self.uncounted():
            for _ in range(max_points):
                R = self.random_point(rng)
                if R is None:
                    continue
                # Baby steps: j*R for 0 <= j < m
                baby = {}
                cur = None
                small_order = False
                for j in range(m):
                    if cur in baby:
                        small_order = True
                        break
                    baby[cur] = j
                    cur = self.add(cur, R)
                if small_order:
                    continue
                # Giant steps: -(lo + i*m)*R == j*R  <=>  (lo + i*m + j)*R == O
                base = self.neg(self.mul(lo, R))
                step = self.neg(cur)  # -m*R
                candidates = set()
                gamma = base
                for i in range(m + 2):
                    val = baby.get(gamma)
                    if val is not None:
                        cand = lo + i * m + val
                        if lo <= cand <= hi and self.mul(cand, R) is None:
                            candidates.add(cand)
                    gamma = self.add(gamma, step)
                if len(candidates) == 1:
                    return next(iter(candidates))
        return None
