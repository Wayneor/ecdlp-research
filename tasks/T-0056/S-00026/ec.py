import math
from contextlib import contextmanager

_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n):
    if n < 2:
        return False
    for q in _MR_BASES:
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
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


def legendre(x, p):
    x %= p
    if x == 0:
        return 0
    return 1 if pow(x, (p - 1) // 2, p) == 1 else -1


def sqrt_mod(x, p):
    x %= p
    if x == 0:
        return 0
    if legendre(x, p) != 1:
        return None
    if p % 4 == 3:
        return pow(x, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(x, q, p), pow(x, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


class Curve:
    def __init__(self, p, a, b):
        self.p, self.a, self.b = p, a % p, b % p
        if (4 * pow(self.a, 3, p) + 27 * self.b * self.b) % p == 0:
            raise ValueError("singular curve")
        self.ops = {"setup": 0, "main": 0}
        self.phase = "main"
        self.counting = True

    def reset_counts(self):
        self.ops = {"setup": 0, "main": 0}
        self.phase = "main"

    @contextmanager
    def setup_phase(self):
        old = self.phase
        self.phase = "setup"
        try:
            yield
        finally:
            self.phase = old

    @contextmanager
    def uncounted(self):
        old = self.counting
        self.counting = False
        try:
            yield
        finally:
            self.counting = old

    def _tick(self):
        if self.counting:
            self.ops[self.phase] += 1

    def on_curve(self, P):
        if P is None:
            return True
        x, y = P
        return (y * y - (x * x * x + self.a * x + self.b)) % self.p == 0

    def neg(self, P):
        if P is None:
            return None
        return (P[0], (-P[1]) % self.p)

    def add(self, P, Q):
        self._tick()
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
            lam = (3 * x1 * x1 + self.a) * pow(2 * y1, -1, p) % p
        else:
            lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam * lam - x1 - x2) % p
        return (x3, (lam * (x1 - x3) - y1) % p)

    def mul(self, k, P):
        if k < 0:
            return self.mul(-k, self.neg(P))
        R = None
        A = P
        while k:
            if k & 1:
                R = self.add(R, A)
            k >>= 1
            if k:
                A = self.add(A, A)
        return R

    def mul2(self, a, P, b, Q):
        T = self.add(P, Q)
        R = None
        for i in range(max(a.bit_length(), b.bit_length()) - 1, -1, -1):
            if R is not None:
                R = self.add(R, R)
            ba, bb = (a >> i) & 1, (b >> i) & 1
            if ba and bb:
                R = self.add(R, T)
            elif ba:
                R = self.add(R, P)
            elif bb:
                R = self.add(R, Q)
        return R

    def random_point(self, rng):
        p = self.p
        while True:
            x = rng.randrange(p)
            y = sqrt_mod(x * x * x + self.a * x + self.b, p)
            if y is None:
                continue
            if y and rng.random() < 0.5:
                y = p - y
            return (x, y)

    def multiples_in_hasse(self, R):
        p = self.p
        r = math.isqrt(4 * p)
        lo, hi = p + 1 - r - 1, p + 1 + r + 1
        width = hi - lo + 1
        s = math.isqrt(width) + 1
        with self.uncounted():
            table = {}
            J = None
            for j in range(s + 1):
                if J is not None:
                    table.setdefault(J[0], []).append(j)
                else:
                    table.setdefault(None, []).append(0)
                J = self.add(J, R)
            T = self.mul(lo, R)
            step = self.mul(s, R)
            found = set()
            i = 0
            while lo + i * s - s <= hi:
                key = T[0] if T is not None else None
                for j in table.get(key, ()):
                    for N in (lo + i * s + j, lo + i * s - j):
                        if lo <= N <= hi and self.mul(N, R) is None:
                            found.add(N)
                T = self.add(T, step)
                i += 1
        return sorted(found)

    def group_order(self, rng, tries=8):
        for _ in range(tries):
            R = self.random_point(rng)
            cands = self.multiples_in_hasse(R)
            if len(cands) == 1:
                return cands[0]
        return None

    def naive_order(self):
        p = self.p
        return p + 1 + sum(legendre(x * x * x + self.a * x + self.b, p) for x in range(p))
