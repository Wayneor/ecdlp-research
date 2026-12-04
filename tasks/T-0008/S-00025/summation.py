import itertools
import json
import random
import sys

VARS = ("a", "b", "x1", "x2", "x3", "x4", "X")
NV = len(VARS)


class Poly:
    __slots__ = ("t",)

    def __init__(self, terms=None):
        self.t = {k: v for k, v in (terms or {}).items() if v != 0}

    @staticmethod
    def const(c):
        return Poly({(0,) * NV: c})

    @staticmethod
    def var(name):
        e = [0] * NV
        e[VARS.index(name)] = 1
        return Poly({tuple(e): 1})

    def _coerce(self, o):
        return o if isinstance(o, Poly) else Poly.const(o)

    def __add__(self, o):
        o = self._coerce(o)
        r = dict(self.t)
        for k, v in o.t.items():
            r[k] = r.get(k, 0) + v
        return Poly(r)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.t.items()})

    def __sub__(self, o):
        return self + (-self._coerce(o))

    def __rsub__(self, o):
        return self._coerce(o) - self

    def __mul__(self, o):
        o = self._coerce(o)
        r = {}
        for k1, v1 in self.t.items():
            for k2, v2 in o.t.items():
                k = tuple(i + j for i, j in zip(k1, k2))
                r[k] = r.get(k, 0) + v1 * v2
        return Poly(r)

    __rmul__ = __mul__

    def __pow__(self, n):
        r = Poly.const(1)
        for _ in range(n):
            r = r * self
        return r

    def __eq__(self, o):
        return self.t == self._coerce(o).t

    def coeff_in(self, name, d):
        i = VARS.index(name)
        r = {}
        for k, v in self.t.items():
            if k[i] == d:
                kk = list(k)
                kk[i] = 0
                r[tuple(kk)] = v
        return Poly(r)

    def deg_in(self, name):
        i = VARS.index(name)
        return max((k[i] for k in self.t), default=-1)

    def total_deg(self, names):
        idx = [VARS.index(n) for n in names]
        return max((sum(k[i] for i in idx) for k in self.t), default=-1)

    def subs_vars(self, mapping):
        r = {}
        for k, v in self.t.items():
            kk = [0] * NV
            for i, e in enumerate(k):
                kk[VARS.index(mapping.get(VARS[i], VARS[i]))] += e
            kk = tuple(kk)
            r[kk] = r.get(kk, 0) + v
        return Poly(r)

    def eval_mod(self, vals, p):
        pw = [{} for _ in range(NV)]
        s = 0
        for k, v in self.t.items():
            m = v
            for i, e in enumerate(k):
                if e:
                    c = pw[i]
                    if e not in c:
                        c[e] = pow(vals[i], e, p)
                    m = m * c[e] % p
            s += m
        return s % p


a, b = Poly.var("a"), Poly.var("b")
x1, x2, x3, x4, X = (Poly.var(n) for n in ("x1", "x2", "x3", "x4", "X"))


def S2():
    return x1 - x2


def S3_in(u, v, w):
    return ((u - v) ** 2) * w ** 2 \
        - 2 * ((u + v) * (u * v + a) + 2 * b) * w \
        + (u * v - a) ** 2 - 4 * b * (u + v)


def S3():
    return S3_in(x1, x2, x3)


def quad_resultant(A, B, C, D, E, F):
    return (A * F - C * D) ** 2 - (A * E - B * D) * (B * F - C * E)


def S4():
    f = S3_in(x1, x2, X)
    g = S3_in(x3, x4, X)
    assert f.deg_in("X") == 2 and g.deg_in("X") == 2
    A, B, C = (f.coeff_in("X", d) for d in (2, 1, 0))
    D, E, F = (g.coeff_in("X", d) for d in (2, 1, 0))
    r = quad_resultant(A, B, C, D, E, F)
    assert r.deg_in("X") <= 0
    return r


def det_mod(M, p):
    M = [row[:] for row in M]
    n = len(M)
    d = 1
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] % p), None)
        if piv is None:
            return 0
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            d = -d
        d = d * M[c][c] % p
        inv = pow(M[c][c], -1, p)
        for r in range(c + 1, n):
            f = M[r][c] * inv % p
            if f:
                for k in range(c, n):
                    M[r][k] = (M[r][k] - f * M[c][k]) % p
    return d % p


def sylvester_check(S4p, S3p, p, rng, trials=200):
    for _ in range(trials):
        vals = [rng.randrange(p) for _ in range(NV)]
        f = [S3p.coeff_in("X", d) for d in (2, 1, 0)]
        g = [S3p.subs_vars({"x1": "x3", "x2": "x4", "x3": "x1", "x4": "x2"}).coeff_in("X", d) for d in (2, 1, 0)]
        fv = [c.eval_mod(vals, p) for c in f]
        gv = [c.eval_mod(vals, p) for c in g]
        M = [
            [fv[0], fv[1], fv[2], 0],
            [0, fv[0], fv[1], fv[2]],
            [gv[0], gv[1], gv[2], 0],
            [0, gv[0], gv[1], gv[2]],
        ]
        if det_mod(M, p) != S4p.eval_mod(vals, p):
            return False
    return True


def sqrt_mod(n, p):
    n %= p
    if n == 0:
        return 0
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, tt = 0, t
        while tt != 1:
            tt = tt * tt % p
            i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, bb * bb % p, t * bb * bb % p, r * bb % p
    return r


class Curve:
    def __init__(self, p, A, B):
        self.p, self.a, self.b = p, A, B

    def rhs(self, x):
        p = self.p
        return (x * x * x + self.a * x + self.b) % p

    def on(self, P):
        return P is None or (P[1] * P[1] - self.rhs(P[0])) % self.p == 0

    def neg(self, P):
        return None if P is None else (P[0], (-P[1]) % self.p)

    def add(self, P, Q):
        p = self.p
        if P is None:
            return Q
        if Q is None:
            return P
        if P[0] == Q[0] and (P[1] + Q[1]) % p == 0:
            return None
        if P == Q:
            lam = (3 * P[0] * P[0] + self.a) * pow(2 * P[1], -1, p) % p
        else:
            lam = (Q[1] - P[1]) * pow(Q[0] - P[0], -1, p) % p
        x = (lam * lam - P[0] - Q[0]) % p
        y = (lam * (P[0] - x) - P[1]) % p
        return (x, y)

    def sum(self, pts):
        R = None
        for P in pts:
            R = self.add(R, P)
        return R

    def random_point(self, rng):
        while True:
            x = rng.randrange(self.p)
            y = sqrt_mod(self.rhs(x), self.p)
            if y is not None:
                if rng.random() < 0.5:
                    y = (-y) % self.p
                return (x, y)

    def two_torsion(self):
        return [(x, 0) for x in range(self.p) if self.rhs(x) == 0] if self.p < 20000 else []


def random_curve(p, rng):
    while True:
        A, B = rng.randrange(p), rng.randrange(p)
        if (4 * A ** 3 + 27 * B ** 2) % p:
            return Curve(p, A, B)


def some_sign_sum_zero(E, pts):
    first, rest = pts[0], pts[1:]
    for signs in itertools.product((1, -1), repeat=len(rest)):
        R = first
        for s, P in zip(signs, rest):
            R = E.add(R, P if s == 1 else E.neg(P))
        if R is None:
            return True
    return False


def evaluate(poly, E, pts):
    vals = [0] * NV
    vals[0], vals[1] = E.a, E.b
    for i, P in enumerate(pts):
        vals[2 + i] = P[0]
    return poly.eval_mod(vals, E.p)


def tuple_summing_to_zero(E, m, rng):
    while True:
        pts = [E.random_point(rng) for _ in range(m - 1)]
        last = E.neg(E.sum(pts))
        if last is not None:
            return pts + [last]


def special_tuples(E, m, rng):
    out = []
    P, Q = E.random_point(rng), E.random_point(rng)
    if m == 2:
        out.append([P, E.neg(P)])
        out.append([P, P])
    if m == 3:
        D = E.add(P, P)
        if D is not None:
            out.append([P, P, E.neg(D)])
        out.append([P, E.neg(P), Q])
    if m == 4:
        out.append([P, E.neg(P), Q, E.neg(Q)])
        out.append([P, P, Q, Q])
        out.append([P, E.neg(P), Q, rng.choice([Q, E.neg(Q)])])
        out.append([P, Q, E.neg(P), E.neg(Q)])
        T = E.two_torsion()
        if T:
            t = rng.choice(T)
            R = E.neg(E.sum([P, Q, t]))
            if R is not None:
                out.append([P, Q, t, R])
    return out


def symmetric_ok(poly, m):
    names = ["x1", "x2", "x3", "x4"][:m]
    for perm in itertools.permutations(names):
        q = poly.subs_vars(dict(zip(names, perm)))
        if q != poly and q != -poly:
            return False
    return True


def mutated_S3_detected(primes, rng):
    bad = ((x1 - x2) ** 2) * x3 ** 2 \
        - 2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b) * x3 \
        + (x1 * x2 - a) ** 2 + 4 * b * (x1 + x2)
    for p in primes:
        E = random_curve(p, rng)
        hits = sum(evaluate(bad, E, tuple_summing_to_zero(E, 3, rng)) != 0 for _ in range(50))
        if hits == 0:
            return False
    return True


def run(primes, curves_per_prime, trials, seed):
    rng = random.Random(seed)
    polys = {2: S2(), 3: S3(), 4: S4()}
    info = {}
    for m, P in polys.items():
        xs = ["x1", "x2", "x3", "x4"][:m]
        info[m] = {
            "deg_per_var": [P.deg_in(v) for v in xs],
            "total_deg_x": P.total_deg(xs),
            "terms": len(P.t),
            "symmetric": symmetric_ok(P, m),
        }
    S3p_X = S3_in(x1, x2, X)
    syl = all(sylvester_check(polys[4], S3p_X, p, rng, 50) for p in primes)
    info["mutation_detected"] = mutated_S3_detected(primes, rng)

    results = []
    mut = info.pop("mutation_detected")
    ok = all(i["symmetric"] for i in info.values()) and syl and mut
    ok = ok and all(d == 2 ** (m - 2) for m in (3, 4) for d in info[m]["deg_per_var"])
    ok = ok and info[2]["deg_per_var"] == [1, 1]
    for p in primes:
        for _ in range(curves_per_prime):
            E = random_curve(p, rng)
            for m, poly in polys.items():
                zero_pass = zero_total = 0
                rand_pass = rand_total = rand_expect_zero = 0
                spec_pass = spec_total = 0
                for _ in range(trials):
                    pts = tuple_summing_to_zero(E, m, rng)
                    assert all(E.on(Q) for Q in pts) and E.sum(pts) is None
                    zero_total += 1
                    zero_pass += evaluate(poly, E, pts) == 0
                for _ in range(trials):
                    pts = [E.random_point(rng) for _ in range(m)]
                    expect_zero = some_sign_sum_zero(E, pts)
                    rand_expect_zero += expect_zero
                    rand_total += 1
                    rand_pass += (evaluate(poly, E, pts) == 0) == expect_zero
                for pts in special_tuples(E, m, rng):
                    expect_zero = some_sign_sum_zero(E, pts)
                    spec_total += 1
                    spec_pass += (evaluate(poly, E, pts) == 0) == expect_zero
                r = {
                    "p": p, "a": E.a, "b": E.b, "m": m,
                    "sum_zero": [zero_pass, zero_total],
                    "random_iff": [rand_pass, rand_total],
                    "random_with_sign_relation": rand_expect_zero,
                    "special": [spec_pass, spec_total],
                }
                ok = ok and zero_pass == zero_total and rand_pass == rand_total and spec_pass == spec_total
                results.append(r)
    return ok, info, syl, mut, results


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    primes = [101, 1009, 10007, 65521]
    ok, info, syl, mut, results = run(primes, curves_per_prime=3, trials=200, seed=seed)
    for m, i in info.items():
        print(f"S{m}: deg per variable {i['deg_per_var']}, total degree in x {i['total_deg_x']}, "
              f"{i['terms']} terms over Z[a,b], symmetric up to sign={i['symmetric']}")
    print(f"S4 equals 4x4 Sylvester determinant at random points mod each p: {syl}")
    print(f"negative control (S3 with wrong sign on 4b(x1+x2)) caught on every prime: {mut}")
    for r in results:
        print(f"p={r['p']:>5} a={r['a']:>5} b={r['b']:>5} S{r['m']}: "
              f"sum=O {r['sum_zero'][0]}/{r['sum_zero'][1]} zero; "
              f"random iff {r['random_iff'][0]}/{r['random_iff'][1]} "
              f"({r['random_with_sign_relation']} had a sign relation); "
              f"special {r['special'][0]}/{r['special'][1]}")
    tot = {k: [sum(r[k][0] for r in results), sum(r[k][1] for r in results)]
           for k in ("sum_zero", "random_iff", "special")}
    print(f"TOTAL sum=O {tot['sum_zero'][0]}/{tot['sum_zero'][1]}, "
          f"random iff {tot['random_iff'][0]}/{tot['random_iff'][1]}, "
          f"special {tot['special'][0]}/{tot['special'][1]}")
    print(json.dumps({"ok": ok}, separators=(",", ":")))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
