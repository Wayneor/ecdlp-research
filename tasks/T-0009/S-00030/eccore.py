"""
eccore.py -- Elliptic curves over prime fields F_p, point counting, and
cofactor-5 curve generation (lab-standard planted-curve convention).

Pure Python 3, no external dependencies. All primes are chosen with
p === 3 (mod 4) so that a modular square root is a single modular
exponentiation sqrt(a) = a^((p+1)/4) mod p.

Used by T-0009 (Semaev point decomposition vs Pollard rho).
"""
import random

_SMALL_PRIMES = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]

def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for p in _SMALL_PRIMES:
        if n % p == 0:
            return n == p
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _SMALL_PRIMES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

def _pollard_rho(n: int, rng: random.Random) -> int:
    if n % 2 == 0:
        return 2
    while True:
        c = rng.randrange(1, n)
        f = lambda x: (x * x + c) % n
        x = y = rng.randrange(2, n)
        d = 1
        while d == 1:
            x = f(x)
            y = f(f(y))
            d = _gcd(abs(x - y), n)
        if d != n:
            return d

def _gcd(a: int, b: int) -> int:
    while b:
        a, b = b, a % b
    return a

def factorize(n: int, rng: random.Random) -> dict:
    factors = {}
    for p in range(2, 100000):
        if p * p > n:
            break
        while n % p == 0:
            factors[p] = factors.get(p, 0) + 1
            n //= p
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            factors[m] = factors.get(m, 0) + 1
            continue
        d = _pollard_rho(m, rng)
        stack.append(d)
        stack.append(m // d)
    return factors


class Curve:
    __slots__ = ("p", "a", "b", "exp_sqrt")

    def __init__(self, p: int, a: int, b: int):
        assert p % 4 == 3, "p must be 3 mod 4 for single-modpow sqrt"
        self.p = p
        self.a = a % p
        self.b = b % p
        self.exp_sqrt = (p + 1) // 4

    def sqrt(self, v: int):
        v %= self.p
        if v == 0:
            return 0
        r = pow(v, self.exp_sqrt, self.p)
        if r * r % self.p == v:
            return r
        return None

    def rhs(self, x: int) -> int:
        return (x * x % self.p * x + self.a * x + self.b) % self.p

    def is_on_curve(self, P) -> bool:
        if P is None:
            return True
        x, y = P
        return (y * y - self.rhs(x)) % self.p == 0

    def lift_x(self, x: int):
        y = self.sqrt(self.rhs(x))
        if y is None:
            return None
        return (x, min(y, self.p - y))

    def neg(self, P):
        if P is None:
            return None
        return (P[0], (-P[1]) % self.p)

    def add(self, P, Q):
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
            lam = (3 * x1 * x1 + self.a) * pow(2 * y1, p - 2, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, p - 2, p) % p
        x3 = (lam * lam - x1 - x2) % p
        y3 = (lam * (x1 - x3) - y1) % p
        return (x3, y3)

    def mul(self, k: int, P):
        if P is None:
            return None
        if k < 0:
            k = -k
            P = self.neg(P)
        R = None
        while k:
            if k & 1:
                R = self.add(R, P)
            P = self.add(P, P)
            k >>= 1
        return R


def _isqrt(n: int) -> int:
    if n < 0:
        raise ValueError
    x = int(n ** 0.5)
    while x * x > n:
        x -= 1
    while (x + 1) * (x + 1) <= n:
        x += 1
    return x

def point_order_multiple(C: Curve, P):
    p = C.p
    L = 2 * _isqrt(p) + 1
    W = _isqrt(2 * L) + 1
    Pj = None
    baby = {}
    for j in range(W):
        key = (Pj[0], Pj[1]) if Pj is not None else ("inf",)
        if key not in baby:
            baby[key] = j
        Pj = C.add(Pj, P)
    base = C.mul((p + 1), P)
    neg_base = C.neg(base)
    WP = C.mul(W, P)
    sMax = L // W + 2
    for s in range(-sMax, sMax + 1):
        T = C.add(neg_base, C.mul(-s, WP))
        key = (T[0], T[1]) if T is not None else ("inf",)
        if key in baby:
            r = baby[key]
            t = r + s * W
            M = p + 1 + t
            if -L <= t <= L and C.mul(M, P) is None:
                return M
    return None

def group_order(C: Curve, rng: random.Random, tries: int = 8) -> int:
    p = C.p
    lo = p + 1 - 2 * _isqrt(p)
    hi = p + 1 + 2 * _isqrt(p)
    width = hi - lo
    lam = 1
    for _ in range(tries):
        x = rng.randrange(0, p)
        P = C.lift_x(x)
        if P is None:
            continue
        M = point_order_multiple(C, P)
        if M is None:
            continue
        fac = factorize(M, rng)
        ordP = M
        for q in fac:
            while ordP % q == 0 and C.mul(ordP // q, P) is None:
                ordP //= q
        lam = lam * ordP // _gcd(lam, ordP)
        if lam > width:
            k = (lo + lam - 1) // lam
            cand = k * lam
            if lo <= cand <= hi:
                return cand
    k = (lo + lam - 1) // lam
    cand = k * lam
    if lo <= cand <= hi:
        return cand
    raise RuntimeError("group order determination failed")


def next_prime_3mod4(n: int) -> int:
    if n <= 3:
        return 3
    n |= 1
    while True:
        if n % 4 == 3 and is_prime(n):
            return n
        n += 2

def gen_cofactor5_curve(bits: int, seed: int):
    rng = random.Random((seed << 16) ^ (bits * 0x9E3779B1))
    lo = 1 << (bits - 1)
    hi = (1 << bits) - 1
    while True:
        p = next_prime_3mod4(rng.randrange(lo, hi))
        if p > hi:
            continue
        for _ in range(400):
            a = rng.randrange(0, p)
            b = rng.randrange(0, p)
            if (4 * a * a % p * a + 27 * b * b) % p == 0:
                continue
            C = Curve(p, a, b)
            try:
                n = group_order(C, rng)
            except RuntimeError:
                continue
            if n % 5 != 0:
                continue
            r = n // 5
            if not is_prime(r):
                continue
            G = None
            for _ in range(50):
                x = rng.randrange(0, p)
                Q = C.lift_x(x)
                if Q is None:
                    continue
                H = C.mul(5, Q)
                if H is not None and C.mul(r, H) is None:
                    G = H
                    break
            if G is None:
                continue
            k = rng.randrange(2, r)
            P_target = C.mul(k, G)
            return {
                "bits": bits, "p": p, "a": a, "b": b,
                "n": n, "cofactor": 5, "r": r,
                "G": G, "k_planted": k, "P_target": P_target,
            }
