"""
semaev.py -- Semaev summation polynomials S_3 / S_4 and Semaev point
decomposition over a small-x factor base, for m = 2 and m = 3.

S_3 in Semaev's closed form.  S_4 via its resultant structure
S_4(x1,x2,x3,x4) = Res_X( S_3(x1,x2,X), S_3(x3,x4,X) ); for m=3 this is
nested S_3 root-finding, since the u-roots of S_3(x1,x2,.) are x(P1+-P2).
Every candidate relation is independently verified by EC arithmetic.
"""
from eccore import Curve


def s3_coeffs(C: Curve, u: int, v: int):
    p, a, b = C.p, C.a, C.b
    uv = u * v % p
    s = (u + v) % p
    c2 = (u - v) * (u - v) % p
    c1 = (-2 * ((s * (uv + a)) % p + 2 * b)) % p
    c0 = ((uv - a) * (uv - a) - 4 * b * s) % p
    return c2, c1, c0

def s3_eval(C: Curve, x1: int, x2: int, x3: int) -> int:
    c2, c1, c0 = s3_coeffs(C, x1, x2)
    p = C.p
    return (c2 * x3 % p * x3 + c1 * x3 + c0) % p

def solve_quadratic(C: Curve, c2: int, c1: int, c0: int):
    p = C.p
    c2 %= p; c1 %= p; c0 %= p
    if c2 == 0:
        if c1 == 0:
            return []
        return [(-c0) * pow(c1, p - 2, p) % p]
    disc = (c1 * c1 - 4 * c2 * c0) % p
    sq = C.sqrt(disc)
    if sq is None:
        return []
    inv2a = pow(2 * c2 % p, p - 2, p)
    r1 = (-c1 + sq) * inv2a % p
    r2 = (-c1 - sq) * inv2a % p
    return [r1] if r1 == r2 else [r1, r2]

def s3_third_roots(C: Curve, u: int, v: int):
    return solve_quadratic(C, *s3_coeffs(C, u, v))


def property_test(C: Curve, rng, trials: int = 400):
    p = C.p
    ok_vanish = tot_vanish = 0
    ok_iff = tot_iff = 0
    ok_roots = tot_roots = 0
    for _ in range(trials):
        def rnd_pt():
            while True:
                x = rng.randrange(0, p)
                P = C.lift_x(x)
                if P is not None:
                    return P
        P1, P2 = rnd_pt(), rnd_pt()
        P3 = C.neg(C.add(P1, P2))
        if P3 is not None and P1[0] != P2[0]:
            tot_vanish += 1
            if s3_eval(C, P1[0], P2[0], P3[0]) == 0:
                ok_vanish += 1
        if P1[0] != P2[0]:
            tot_roots += 1
            roots = set(s3_third_roots(C, P1[0], P2[0]))
            want = set()
            s = C.add(P1, P2);  d = C.add(P1, C.neg(P2))
            if s is not None: want.add(s[0])
            if d is not None: want.add(d[0])
            if roots == want:
                ok_roots += 1
        x1, x2, x3 = P1[0], P2[0], rnd_pt()[0]
        if len({x1, x2, x3}) == 3:
            tot_iff += 1
            val0 = (s3_eval(C, x1, x2, x3) == 0)
            Q1, Q2, Q3 = C.lift_x(x1), C.lift_x(x2), C.lift_x(x3)
            found = False
            for s1 in (1, -1):
                for s2 in (1, -1):
                    for s3 in (1, -1):
                        if C.add(C.add(C.mul(s1, Q1), C.mul(s2, Q2)),
                                 C.mul(s3, Q3)) is None:
                            found = True
            if found == val0:
                ok_iff += 1
    return {
        "vanish": (ok_vanish, tot_vanish),
        "exact_iff": (ok_iff, tot_iff),
        "resultant_roots": (ok_roots, tot_roots),
    }


def build_factor_base(C: Curve, B: int):
    fb_list = []
    rep = {}
    for x in range(B):
        P = C.lift_x(x)
        if P is not None:
            fb_list.append(x)
            rep[x] = P
    return fb_list, set(fb_list), rep


def _verify(C: Curve, xs, rep, R):
    pts = [rep[x] for x in xs]
    n = len(pts)
    for mask in range(1 << n):
        acc = None
        rel = []
        for i in range(n):
            s = 1 if (mask >> i) & 1 == 0 else -1
            acc = C.add(acc, C.mul(s, pts[i]))
            rel.append((xs[i], s))
        if acc == R:
            return rel
    return None


def decompose_m2(C: Curve, R, fb_list, fb_set, rep):
    xR = R[0]
    seen = set()
    out = []
    for x1 in fb_list:
        for x2 in s3_third_roots(C, x1, xR):
            if x2 in fb_set:
                xs = tuple(sorted((x1, x2)))
                rel = _verify(C, xs, rep, R)
                if rel is not None:
                    key = frozenset(rel)
                    if key not in seen:
                        seen.add(key)
                        out.append(rel)
    return out


def decompose_m3(C: Curve, R, fb_list, fb_set, rep):
    xR = R[0]
    seen = set()
    out = []
    m = len(fb_list)
    for i in range(m):
        x1 = fb_list[i]
        P1 = rep[x1]
        for j in range(i, m):
            x2 = fb_list[j]
            P2 = rep[x2]
            us = set()
            s = C.add(P1, P2)
            d = C.add(P1, C.neg(P2))
            if s is not None: us.add(s[0])
            if d is not None: us.add(d[0])
            for u in us:
                for x3 in s3_third_roots(C, xR, u):
                    if x3 in fb_set:
                        xs = tuple(sorted((x1, x2, x3)))
                        rel = _verify(C, xs, rep, R)
                        if rel is not None:
                            key = frozenset(rel)
                            if key not in seen:
                                seen.add(key)
                                out.append(rel)
    return out
