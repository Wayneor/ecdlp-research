"""Independent Hasse-interval count using only affine rational-point arithmetic."""
from math import isqrt
from random import Random


def fixtures():
    # Two special j-invariants exercise zero traces and rational torsion.
    rows = [
        ("A16", 32971, 5, 9), ("B16", 33391, 1, 0),
        ("C16", 40031, 4, 17), ("D16", 55051, 10, 7),
        ("A17", 66571, 2, 1), ("B17", 66943, 3, 5),
        ("C17", 85027, 21, 33), ("B18", 150011, 4, 19),
        ("A18", 132887, 0, 7), ("A19", 264359, 2, 5),
        ("A20", 526931, 7, 9), ("A21", 1051591, 3, 7),
        ("A22", 2100559, 4, 9), ("A23", 4198111, 2, 5),
        ("I-016", 11224163, 7375863, 12814), ("A26", 33558659, 2, 3),
        ("A28", 134222339, 5, 7), ("A30", 536875939, 3, 2),
        ("I-017", 3316158457, 1275934064, 252488590),
        ("A36", 34359743839, 3, 8),
    ]
    for label, p, a, b in rows:
        # All moduli below 2^36. Trial division independently establishes primality.
        if p % 2 == 0 or any(p % q == 0 for q in range(3, isqrt(p)+1, 2)):
            raise ValueError(f"{label}: composite modulus")
        if (4*a**3 + 27*b*b) % p == 0:
            raise ValueError(f"{label}: singular curve")
    return rows


def naive_count(p, a, b):
    """Evaluate the Legendre sum using an exact table of nonzero squares."""
    square = bytearray(p)
    for y in range(1, (p+1)//2):
        square[y*y % p] = 1
    result = 1
    for x in range(p):
        rhs = ((x*x+a)*x+b) % p
        result += 1 if rhs == 0 else 2*square[rhs]
    return result


def _add(P, Q, p, a):
    if P is None or Q is None:
        return Q if P is None else P
    x, y = P
    u, v = Q
    if u == x:
        if (v+y) % p == 0:
            return None
        slope = (3*x*x+a)*pow(2*y, -1, p) % p
    else:
        slope = (v-y)*pow(u-x, -1, p) % p
    z = (slope*slope-x-u) % p
    return z, (slope*(x-z)-y) % p


def _mul(n, P, p, a):
    Q = None
    while n:
        if n & 1:
            Q = _add(Q, P, p, a)
        P = _add(P, P, p, a)
        n >>= 1
    return Q


def _point(rng, p, a, b):
    # For p == 1 mod 4 (I-017), its published finite point is sufficient.
    if (p, a, b) == (3316158457, 1275934064, 252488590):
        return 228833488, 1811752284
    if p % 4 != 3:
        raise ValueError("This independent oracle has fixtures with p=3 mod 4 or I-017")
    while True:
        x = rng.randrange(p)
        rhs = ((x*x+a)*x+b) % p
        y = pow(rhs, (p+1)//4, p)
        if y*y % p == rhs:
            return x, y


def _possible_sizes(P, p, a):
    radius = isqrt(4*p)
    lo, hi = p+1-radius, p+1+radius
    width = isqrt(hi-lo)+1
    baby, Q = {}, None
    for i in range(width):
        if Q in baby:
            # The first repetition, starting at zero, gives the point period.
            return set(range((-lo) % i + lo, hi+1, i))
        baby[Q] = i
        Q = _add(Q, P, p, a)
    neg = P[0], -P[1] % p
    giant = _mul(lo, neg, p, a)
    step = _mul(width, neg, p, a)
    matches = set()
    for start in range(lo, hi+1, width):
        i = baby.get(giant)
        if i is not None and start+i <= hi:
            matches.add(start+i)
        giant = _add(giant, step, p, a)
    return matches


def reference_count(p, a, b):
    """Intersect all possible annihilating group sizes until only one remains."""
    rng = Random(p+a+b)
    candidates = None
    for _ in range(64):
        P = _point(rng, p, a, b)
        if (P[1]**2 - P[0]**3 - a*P[0] - b) % p:
            raise ArithmeticError("Invalid reference point")
        possible = _possible_sizes(P, p, a)
        candidates = possible if candidates is None else candidates & possible
        if len(candidates) == 1:
            return candidates.pop()
        if not candidates:
            raise ArithmeticError("Empty Hasse candidate set")
    raise ArithmeticError("Group size not uniquely certified")
