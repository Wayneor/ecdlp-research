"""Explore F_p-rational isogeny components using classical modular polynomials."""
from collections import Counter, deque
from math import comb, isqrt


def _series_mul(a, b, last):
    out = [0]*(last+1)
    for i, x in enumerate(a):
        if x:
            for j in range(min(len(b), last+1-i)):
                out[i+j] += x*b[j]
    return out


def classical(ell):
    """Triangular exact q-expansion construction of the monic symmetric Phi_ell."""
    pole = ell*(ell+1)
    # Check twelve additional coefficients beyond the principal part used to solve.
    n = pole+12
    e4 = [1] + [0]*n
    for d in range(1, n+1):
        for i in range(d,n+1,d):
            e4[i] += 240*d**3
    # q*j(q) = E4^3 * product (1-q^d)^(-24).
    j1 = _series_mul(_series_mul(e4,e4,n),e4,n)
    for d in range(1,n+1):
        factor = [0]*(n+1)
        for k in range(n//d+1):
            factor[k*d] = comb(k+23,23)
        j1 = _series_mul(j1, factor, n)
    jl = [j1[k//ell] if k%ell == 0 else 0 for k in range(n+1)]
    powers, spaced = [[1]], [[1]]
    for _ in range(ell+1):
        powers.append(_series_mul(powers[-1],j1,n))
        spaced.append(_series_mul(spaced[-1],jl,n))
    residual = [0]*(n+1)   # index 0 stores the coefficient of q^(-pole).
    terms = {}

    def insert(i,j,c):
        terms[i,j] = c
        offset = pole-i-ell*j
        product = _series_mul(powers[i],spaced[j],n-offset)
        for k, v in enumerate(product):
            residual[offset+k] += c*v

    insert(ell+1,0,1)
    insert(0,ell+1,1)
    for j in range(ell,-1,-1):
        for i in range(j,-1,-1):
            c = -residual[pole-i-ell*j]
            if c:
                insert(i,j,c)
                if i != j:
                    insert(j,i,c)
    if any(residual):
        raise ArithmeticError("Modular polynomial failed q-expansion identity")
    return terms


def _trim(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def _divide(a,b,p):
    a = a[:]
    q = [0]*max(0,len(a)-len(b)+1)
    inv = pow(b[-1],-1,p)
    while len(a) >= len(b):
        shift = len(a)-len(b)
        c = q[shift] = a[-1]*inv%p
        for i,v in enumerate(b):
            a[shift+i] = (a[shift+i]-c*v)%p
        _trim(a)
    return _trim(q),a


def _gcd(a,b,p):
    while b:
        a,b = b,_divide(a,b,p)[1]
    t = pow(a[-1],-1,p)
    return [v*t%p for v in a]


def _powmod(a,k,f,p):
    def mul(x,y):
        if not x or not y:
            return []
        z = [0]*(len(x)+len(y)-1)
        for i,u in enumerate(x):
            for j,v in enumerate(y):
                z[i+j] += u*v
        return _divide(_trim([v%p for v in z]),f,p)[1]
    out = [1]
    while k:
        if k%2:
            out = mul(out,a)
        a = mul(a,a)
        k //= 2
    return out


def rational_roots(poly,p):
    """All distinct roots, first isolating gcd(poly, X^p-X)."""
    xp = _powmod([0,1],p,poly,p)
    xp += [0]*max(0,2-len(xp))
    xp[1] = (xp[1]-1)%p
    linear_part = _gcd(poly,_trim(xp),p)

    def split(f):
        if len(f) < 2:
            return []
        if len(f) == 2:
            return [(-f[0]*pow(f[1],-1,p))%p]
        for shift in range(p):
            val = _powmod([shift,1],(p-1)//2,f,p) or [0]
            val[0] = (val[0]-1)%p
            g = _gcd(f,_trim(val),p)
            if 1 < len(g) < len(f):
                return split(g) + split(_divide(f,g,p)[0])
        raise ArithmeticError("Failed to separate distinct rational roots")
    return sorted(split(linear_part))


def neighbours(phi,ell,j,p):
    poly = [0]*(ell+2)
    for (a,b),c in phi.items():
        poly[b] = (poly[b] + c*pow(j,a,p))%p
    roots = rational_roots(poly,p)
    # These four components are simple. Check that endpoints do not hide parallel
    # isogenies or branching from the exceptional j-invariants.
    for r in roots:
        derivative = sum(i*poly[i]*pow(r,i-1,p) for i in range(1,len(poly)))%p
        if derivative == 0 or r in (0,1728) or r == j:
            raise ArithmeticError("Fixture is not an ordinary simple component of this type")
    return roots


def trace_at_j(j,p):
    k = j*pow(1728-j,-1,p)%p
    a,b = 3*k%p,2*k%p
    square = bytearray(p)
    for y in range(1,(p+1)//2):
        square[y*y%p] = 1
    size = 1
    for x in range(p):
        v = (x*(x*x+a)+b)%p
        size += 2*square[v] if v else 1
    return a,b,p+1-size


def graph_case(ell,p,d_k,f,cm_polynomial,phi):
    if p%2 == 0 or any(p%i == 0 for i in range(3,isqrt(p)+1,2)):
        raise ArithmeticError("Composite field characteristic")
    anchors = rational_roots([x%p for x in cm_polynomial],p)
    start = anchors[0]
    a,b,trace = trace_at_j(start,p)
    if trace%p == 0 or trace*trace-4*p != f*f*d_k:
        raise ArithmeticError("Curve is not ordinary with stated Frobenius discriminant")
    distances = {r:0 for r in anchors}
    pending = deque(anchors)
    adjacency = {}
    while pending:
        j = pending.popleft()
        adjacency[j] = neighbours(phi,ell,j,p)
        for v in adjacency[j]:
            if v not in distances:
                distances[v] = distances[j]+1
                pending.append(v)
    # Check connectedness separately, even though several surface anchors seeded BFS.
    seen, stack = {start},[start]
    while stack:
        for v in adjacency[stack.pop()]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    if len(seen) != len(adjacency):
        raise ArithmeticError("Disconnected surface")
    height = max(distances.values())
    ff,valuation = f,0
    while ff%ell == 0:
        valuation += 1
        ff //= ell
    if valuation != height or len(anchors) != len(cm_polynomial)-1:
        raise ArithmeticError("Surface class number or conductor depth mismatch")
    for j,adj in adjacency.items():
        d = distances[j]
        if len(adj) != (1 if d == height else ell+1):
            raise ArithmeticError("Unexpected vertex degree")
        for v in adj:
            if j not in adjacency[v]:
                raise ArithmeticError("Edge lost its dual")
        if d and sum(distances[v] < d for v in adj) != 1:
            raise ArithmeticError("Wrong number of ascending edges")
        if d and any(distances[v] == d for v in adj):
            raise ArithmeticError("Non-surface horizontal edge")
    return {"ell":ell, "p":p, "bits":p.bit_length(), "D_K":d_k, "f":f,
            "model":[p,a,b], "trace":trace, "height":height,
            "crater_size":len(anchors), "surface":anchors,
            "vertices":len(adjacency), "edges":sum(map(len,adjacency.values()))//2,
            "level_sizes":[sum(x==d for x in distances.values()) for d in range(height+1)],
            "vertex_degrees":dict(sorted(Counter(map(len,adjacency.values())).items())),
            "adjacency":{str(x):ys for x,ys in sorted(adjacency.items())}}


def check_volcanoes():
    cases = [(2,34607,-11,2,[32768,1]),(3,131449,-19,3,[884736,1]),
             (5,8459641,-43,5,[884736000,1]),
             (2,33581,-23,4,[12771880859375,-5151296875,3491750,1])]
    modular = {ell:classical(ell) for ell in (2,3,5)}
    return {"examples":[graph_case(*case,modular[case[0]]) for case in cases]}
