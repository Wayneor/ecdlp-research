"""Reproduce the T-0070 shifted-prime sample using only Python's standard library."""

import argparse
import hashlib
import json
import math
import random
from statistics import median

SEED = 70020261204
STRATA = (24, 29, 34, 38, 43, 48)
BOUNDS = (256, 4096, 65536, 1048576)
# I-016..I-021: field, short Weierstrass A,B, prime subgroup order, witness x,y
PUBLIC = (
    (11224163, 7375863, 12814, 2244733, 2182593, 2348868),
    (3316158457, 1275934064, 252488590, 663240191, 228833488, 1811752284),
    (581363915983, 25163456569, 479294004506, 116272591763, 338638323508, 229223904263),
    (255776970728263, 210286312787348, 246382428107628, 51155397129493, 233036269947022, 221530870114828),
    (50619328949074099, 19065596259609190, 8029069685340286, 10123865826799481, 47182341714522323, 25890075783262639),
    (12803334342619808609, 9632078996249711984, 12217767918764143640, 2560666869161913697, 7134114634047622125, 8898154951787672197),
)
BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def prime(n):
    """Strong tests to the first twelve prime bases suffice below 2^64."""
    if not 0 <= n < 2**64:
        raise ValueError("outside verified primality range")
    if n < 2:
        return False
    for base in BASES:
        if n % base == 0:
            return n == base
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for base in BASES:
        x = pow(base, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def factor(n):
    """Trial division with deterministic prime detection on the remaining cofactor."""
    original, d, factors = n, 2, []
    while n > 1:
        if prime(n):
            factors.append([n, 1])
            break
        while n % d:
            d += 1 if d == 2 else 2
        exponent = 0
        while n % d == 0:
            exponent += 1
            n //= d
        factors.append([d, exponent])
    assert math.prod(q**e for q, e in factors) == original
    assert all(prime(q) for q, e in factors)
    return factors


def add(P, Q, p, a):
    if P is None or Q is None:
        return Q if P is None else P
    x, y = P
    u, v = Q
    if x == u:
        if (y + v) % p == 0:
            return None
        slope = (3*x*x + a) * pow(2*y, -1, p) % p
    else:
        slope = (v-y) * pow(u-x, -1, p) % p
    rx = (slope*slope - x - u) % p
    return rx, (slope*(x-rx) - y) % p


def mult(k, P, p, a):
    result = None
    for bit in bin(k)[2:]:
        result = add(result, result, p, a)
        if bit == "1":
            result = add(result, P, p, a)
    return result


def square_root(x, p):
    """Tonelli-Shanks, with None for a quadratic nonresidue."""
    if x == 0:
        return 0
    if pow(x, (p-1)//2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(x, (p+1)//4, p)
    q, s = p-1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p-1)//2, p) == 1:
        z += 1
    c, t, r = pow(z, q, p), pow(x, q, p), pow(x, (q+1)//2, p)
    while t != 1:
        i, power = 0, t
        while power != 1:
            i += 1
            power = power*power % p
        b = pow(c, 1 << (s-i-1), p)
        c, r, s = b*b % p, r*b % p, i
        t = t*c % p
    return r


def hasse(p):
    radius = math.isqrt(4*p)
    return p+1-radius, p+1+radius


def order_candidate(J, p, a):
    """Find one cofactor N/5 in Hasse's interval that annihilates J=5H."""
    lower, upper = hasse(p)
    lower, upper = (lower+4)//5, upper//5
    width = math.isqrt(upper-lower) + 1
    baby, point = {}, None
    for i in range(width):
        baby.setdefault(point, i)
        point = add(point, J, p, a)
    neg = (J[0], -J[1] % p)
    point = mult(lower, neg, p, a)
    stride = mult(width, neg, p, a)
    for start in range(lower, upper+1, width):
        i = baby.get(point)
        if i is not None and start+i <= upper:
            return start+i
        point = add(point, stride, p, a)
    raise ArithmeticError("Hasse search missed group order")


def certify(p, a, b, q, x, y):
    if not prime(p) or not prime(q) or (4*a**3 + 27*b*b) % p == 0:
        return False
    if (y*y - x**3 - a*x - b) % p != 0 or mult(q, (x, y), p, a) is not None:
        return False
    # A finite point annihilated by prime q has exact order q. The only possible
    # group cardinality among multiples of q in Hasse's interval must be 5q.
    lo, hi = hasse(p)
    return (lo+q-1)//q == hi//q == 5


def generate_curve(p, rng):
    for attempt in range(1, 10001):
        # Tate normal form E_t: y^2+(1-t)xy-ty=x^3-tx^2, 5-torsion (0,0).
        t = rng.randrange(1, p)
        a1 = 1-t
        b2, b4, b6 = a1*a1-4*t, -a1*t, t*t
        a = (24*b4-b2*b2)*pow(48, -1, p) % p
        b = (b2**3-36*b2*b4+216*b6)*pow(864, -1, p) % p
        if (4*a**3 + 27*b*b) % p == 0:
            continue
        torsion = (b2*pow(12, -1, p) % p, -t*pow(2, -1, p) % p)
        assert mult(5, torsion, p, a) is None
        J = None
        while J is None:
            x = rng.randrange(p)
            y = square_root((x**3+a*x+b) % p, p)
            if y is not None:
                J = mult(5, (x,y), p, a)
        q = order_candidate(J, p, a)
        if certify(p, a, b, q, *J):
            return (p, a, b, q, *J), attempt
    raise ArithmeticError("curve sampling exhausted; retain selected field")


def curve_sample():
    seen = {curve[0] for curve in PUBLIC}
    for i, curve in enumerate(PUBLIC, start=16):
        yield f"I-{i:03d}", curve, 0
    for bits in STRATA:
        field_rng = random.Random(SEED+bits)
        for i in range(5):
            while True:
                p = 2*field_rng.randrange(1 << (bits-2), 1 << (bits-1)) + 1
                if prime(p) and p not in seen:
                    break
            seen.add(p)
            curve, attempts = generate_curve(p, random.Random(SEED*p+i))
            yield f"F{bits}-{i+1}", curve, attempts


def dickman_grid(step_count):
    """rho'= -rho(u-1)/u, method of steps and composite trapezoidal rule."""
    values = [1.0] * (step_count+1)
    for k in range(step_count+1, 8*step_count+1):
        if k <= 2*step_count:
            values.append(1.0-math.log(k/step_count))
        else:
            delta = (values[k-1-step_count]/(k-1) + values[k-step_count]/k)/2
            values.append(values[-1]-delta)
    def rho(u):
        if u >= 8:
            if u == 8:
                return values[-1]
            raise ValueError("rho grid too short")
        i = int(u*step_count)
        fraction = u*step_count-i
        return (1-fraction)*values[i] + fraction*values[i+1]
    return rho


def small_primes(bound):
    sieve = bytearray(b"\x01")*(bound+1)
    sieve[:2] = b"\x00\x00"
    for q in range(2, math.isqrt(bound)+1):
        if sieve[q]:
            sieve[q*q::q] = bytes(1+(bound-q*q)//q)
    return [q for q, valid in enumerate(sieve) if valid]


def mean_log_fraction_uniform(p, primes):
    """Exact finite mean of log(S_B(U))/log(p) for U uniform on 1..p, up to float rounding."""
    i, total, means = 0, 0.0, []
    for B in BOUNDS:
        while i < len(primes) and primes[i] <= B:
            q = primes[i]
            i += 1
            k, multiples = p//q, 0
            while k:
                multiples += k
                k //= q
            total += math.log(q) * (multiples/p)
        means.append(total/math.log(p))
    return means


def table(rows):
    headers = ["ID", "p", "sign", "factorization"] + [f"S_{B} (log ratio)" for B in BOUNDS]
    lines = ["| " + " | ".join(headers) + " |", "| " + " | ".join(["---"]*len(headers)) + " |"]
    for row in rows:
        for label, sign in (("minus", "-1"), ("plus", "+1")):
            data = row[label]
            factors = " * ".join(str(q) if e == 1 else f"{q}^{e}" for q,e in data["factors"])
            cells = [row["id"], str(row["p"]), sign, factors]
            cells += [f"{d} ({r:.6f})" for d,r in zip(data["smooth"], data["ratios"])]
            lines.append("| " + " | ".join(cells) + " |")
    return "\n".join(lines)


def measured_result():
    rows = []
    for label, curve, attempts in curve_sample():
        p, a, b, q, x, y = curve
        assert certify(*curve)
        row = dict(id=label, bits=p.bit_length(), p=p, a=a, b=b, q=q,
                   witness=[x,y], attempts=attempts)
        for label_sign, sign in (("minus", -1), ("plus", 1)):
            factors = factor(p+sign)
            divisors = [math.prod(r**v for r,v in factors if r<=B) for B in BOUNDS]
            row[label_sign] = dict(factors=factors, smooth=divisors,
                                   ratios=[round(math.log2(d)/math.log2(p),9) for d in divisors])
        rows.append(row)
    assert len({r["p"] for r in rows}) == len(rows) == 36
    rho, coarse = dickman_grid(16384), dickman_grid(8192)
    primes = small_primes(max(BOUNDS))
    uniform_means = {r["p"]: mean_log_fraction_uniform(r["p"], primes) for r in rows}
    stats = {}
    for cohort, subset in (("public", rows[:6]), ("fresh",rows[6:]), ("all",rows)):
        stats[cohort] = {}
        for sign_name, sign in (("minus",-1), ("plus",1)):
            by_bound = []
            for col, B in enumerate(BOUNDS):
                counts = sum(r[sign_name]["smooth"][col] == r["p"]+sign for r in subset)
                u = [math.log2(r["p"]+sign)/math.log2(B) for r in subset]
                expected = sum(map(rho,u))
                assert abs(expected-sum(map(coarse,u))) < 0.00001
                half = sum(r[sign_name]["smooth"][col]**2 >= r["p"] for r in subset)
                mean = sum(r[sign_name]["ratios"][col] for r in subset)/len(subset)
                uniform = sum(uniform_means[r["p"]][col] for r in subset)/len(subset)
                by_bound.append(dict(B=B, full=counts, expected=round(expected,6),
                                     mean_ratio=round(mean,6), uniform_mean_ratio=round(uniform,6),
                                     median_ratio=round(median(r[sign_name]["ratios"][col] for r in subset),6),
                                     at_least_half=half))
            stats[cohort][sign_name] = by_bound
    digest = hashlib.sha256(json.dumps(rows,sort_keys=True,separators=(",",":")).encode()).hexdigest()
    return dict(ok=True, curves=len(rows), row_sha256=digest, seed=SEED, bounds=BOUNDS, stats=stats, rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--full", action="store_true", help="emit every curve certificate and divisor")
    mode.add_argument("--table", action="store_true", help="emit factor and smooth-divisor table")
    opts = parser.parse_args()
    result = measured_result()
    if opts.table:
        print(table(result["rows"]))
    else:
        if not opts.full:
            del result["rows"]
        print(json.dumps(result, separators=(",",":")))
