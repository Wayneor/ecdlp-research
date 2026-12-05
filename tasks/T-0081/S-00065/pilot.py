"""Reproduce the two geometric pilots for T-0081. Python 3 standard library."""
from hashlib import sha256
from itertools import product
from math import comb
import json
from pathlib import Path


def poly(values, p):
    a = [v % p for v in values]
    while a and a[-1] == 0:
        a.pop()
    return a


def plus(a, b, p):
    out = [0] * max(len(a), len(b))
    for vals in (a, b):
        for i, v in enumerate(vals):
            out[i] += v
    return poly(out, p)


def times(a, b, p):
    out = [0] * (len(a) + len(b))
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return poly(out, p)


def rem(a, b, p):
    a = list(a)
    inverse = pow(b[-1], -1, p)
    while len(a) >= len(b):
        shift = len(a) - len(b)
        ratio = a[-1]*inverse % p
        for i, v in enumerate(b):
            a[i+shift] = (a[i+shift] - ratio*v) % p
        while a and not a[-1]:
            a.pop()
    return a


def gcd(a, b, p):
    while b:
        a, b = b, rem(a, b, p)
    return times(a, [pow(a[-1], -1, p)], p)


def modpow(a, exponent, f, p):
    result = [1]
    while exponent:
        if exponent % 2:
            result = rem(times(result, a, p), f, p)
        a = rem(times(a, a, p), f, p)
        exponent //= 2
    return result


def orbit_counts(f, p):
    degree = len(f)-1
    derivative = poly([i*f[i] for i in range(1, len(f))], p)
    assert gcd(f, derivative, p) == [1]
    x = [0, 1]
    counts = {}
    for d in range(1, degree+1):
        x = modpow(x, p, f, p)
        fixed = len(gcd(f, plus(x, [0, -1], p), p))-1
        rest = fixed - sum(k*n for k,n in counts.items() if d % k == 0)
        assert rest >= 0 and rest % d == 0
        counts[d] = rest//d
    degrees = [d for d,n in counts.items() for _ in range(n)]
    assert sum(degrees) == degree
    return degrees


def ramification(p, a, b):
    f = poly([b,a,0,1],p)
    numerator = poly([a*a,-8*b,-2*a,0,1],p)
    den = times([4],f,p)
    g = poly([-8*b*b-a**3,-4*a*b,-5*a*a,20*b,5*a,0,1],p)
    # Clear all denominators in f(x(2P)); zeros of g double to nonzero 2-torsion.
    mid = plus(times([a],numerator,p),times([b],den,p),p)
    identity = plus(times(numerator,times(numerator,numerator,p),p),
                    times(mid,times(den,den,p),p),p)
    assert identity == times(g,g,p) and gcd(f,g,p) == [1]
    return {"branch": orbit_counts(f,p), "order4_x": orbit_counts(g,p)}


def character_table(p):
    squares = {i*i % p for i in range(1,p)}
    return [0]+[1 if i in squares else -1 for i in range(1,p)]


def closed_sign_counts(p, trace, branch):
    # Number of closed x-orbits of each degree d, labeled by the character
    # of f(x) over F_(p^d). The label equals the base-field character of its norm.
    closed = {}
    trace_prev, trace_now = 2, trace
    for d in (1,2,3):
        zeros = sum(k for k in branch if d % k == 0)
        plus_n = (p**d-zeros-trace_now)//2
        counts = {0:zeros, 1:plus_n, -1:p**d-zeros-plus_n}
        for k, earlier in closed.items():
            if d%k == 0:
                for sign, n in earlier.items():
                    counts[sign**(d//k)] -= k*n
        assert all(v >= 0 and v % d == 0 for v in counts.values())
        closed[d] = {sign:n//d for sign,n in counts.items()}
        trace_prev, trace_now = trace_now, trace*trace_now-p*trace_prev
    return closed


def predicted(p, a, b, signs):
    base = [signs[(x**3+a*x+b)%p] for x in range(p)]
    branch = orbit_counts(poly([b,a,0,1],p),p)
    counts = closed_sign_counts(p,-sum(base),branch)
    rows = {kind:{s:0 for s in (-1,0,1)} for kind in ("111","12","3")}
    for m in range(4):
        for z in range(4-m):
            q = 3-m-z
            weight = comb(counts[1][-1],m)*comb(counts[1][0],z)*comb(counts[1][1],q)
            rows["111"][0 if z else (-1)**m] += weight
    for x,y in product((-1,0,1), repeat=2):
        rows["12"][x*y] += counts[1][x]*counts[2][y]
    rows["3"] = counts[3]
    assert sum(sum(row.values()) for row in rows.values()) == p**3-p**2
    return rows


def observed(p,a,b,signs):
    # A separate coefficient census. The resultant is det(f acting on F_p[X]/h).
    rows = {kind:{s:0 for s in (-1,0,1)} for kind in ("111","12","3")}
    for u,v,w in product(range(p),repeat=3):
        disc = u*u*v*v-4*v**3-4*u**3*w-27*w*w+18*u*v*w
        if not disc % p:
            continue
        root_count = sum(((x+u)*x*x+v*x+w)%p == 0 for x in range(p))
        kind = {3:"111",1:"12",0:"3"}[root_count]
        c0 = [b-w,a-v,-u]
        def shift(col):
            i,j,k = col
            return [-w*k,i-v*k,j-u*k]
        c1 = shift(c0)
        c2 = shift(c1)
        i,j,k = c0
        l,m,n = c1
        o,q,r = c2
        det = i*(m*r-n*q) - l*(j*r-k*q) + o*(j*n-k*m)
        rows[kind][signs[det%p]] += 1
    return rows


def run():
    here = Path(__file__).resolve().parent
    inputs = json.loads((here/"curves.json").read_text(encoding="utf-8-sig"))
    public = {row["id"]:ramification(*[int(row[k]) for k in ("p","a","b")]) for row in inputs}
    checks = []
    for p in (5,7,11,13,17):
        signs = character_table(p)
        for a,b in ((1,1),(2,0),(0,1)):
            if (4*a**3+27*b*b)%p == 0:
                continue
            expected = predicted(p,a,b,signs)
            assert expected == observed(p,a,b,signs)
            checks.append([p,a,b,expected])
    canonical = json.dumps([public,checks],sort_keys=True,separators=(",",":")).encode()
    return {"ok":True,"public_models":len(public),"order4_types":public,
            "toy_curves":len(checks),"cubics_examined":sum(p**3 for p,a,b,_ in checks),
            "squarefree_cubics":sum(p**3-p*p for p,a,b,_ in checks),
            "signed_cells":9*len(checks),"pilot_digest":sha256(canonical).hexdigest()}


if __name__ == "__main__":
    print(json.dumps(run(),sort_keys=True))
