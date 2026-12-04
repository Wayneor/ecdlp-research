import argparse
import json
import math
import random
import sys

MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
MR_DETERMINISTIC_LIMIT = 3317044064679887385961981
CLASS_NUMBER_ONE = (-3, -4, -7, -8, -11, -19, -43, -67, -163)


def _small_primes(limit):
    sieve = bytearray([1]) * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(range(i * i, limit + 1, i)))
    return [i for i in range(limit + 1) if sieve[i]]


TRIAL_PRIMES = _small_primes(20000)


def is_prime(n, extra_rounds=24):
    if n < 2:
        return False
    for q in MR_BASES:
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    bases = list(MR_BASES)
    if n >= MR_DETERMINISTIC_LIMIT:
        rng = random.Random(n)
        bases += [rng.randrange(2, n - 1) for _ in range(extra_rounds)]
    for a in bases:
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


def primality_kind(n):
    if not is_prime(n):
        return "composite"
    return "proven (deterministic Miller-Rabin)" if n < MR_DETERMINISTIC_LIMIT else "probable (Miller-Rabin)"


def _brent(n, rng, max_iters):
    if n % 2 == 0:
        return 2
    used = 0
    while used < max_iters:
        y, c, m = rng.randrange(1, n), rng.randrange(1, n), 128
        g = r = q = 1
        x = ys = y
        while g == 1 and used < max_iters:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * abs(x - y) % n
                used += min(m, r - k)
                g = math.gcd(q, n)
                k += m
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
        if 1 < g < n:
            return g
    return None


def factorize(n, rho_iters=4_000_000, seed=1):
    n = abs(n)
    primes, unfactored = {}, []
    if n <= 1:
        return primes, unfactored
    for q in TRIAL_PRIMES:
        if q * q > n:
            break
        while n % q == 0:
            primes[q] = primes.get(q, 0) + 1
            n //= q
    rng = random.Random(seed)
    stack = [n] if n > 1 else []
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if is_prime(m):
            primes[m] = primes.get(m, 0) + 1
            continue
        r = math.isqrt(m)
        if r * r == m:
            stack += [r, r]
            continue
        d = _brent(m, rng, rho_iters)
        if d is None:
            unfactored.append(m)
        else:
            stack += [d, m // d]
    return dict(sorted(primes.items())), sorted(unfactored)


def ec_add(P, Q, a, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = (3 * x1 * x1 + a) * pow(2 * y1, -1, p) % p
    else:
        lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
    x3 = (lam * lam - x1 - x2) % p
    return (x3, (lam * (x1 - x3) - y1) % p)


def ec_mul(k, P, a, p):
    if P is None or k == 0:
        return None
    if k < 0:
        k, P = -k, (P[0], (-P[1]) % p)
    R = None
    while k:
        if k & 1:
            R = ec_add(R, P, a, p)
        P = ec_add(P, P, a, p)
        k >>= 1
    return R


def on_curve(P, a, b, p):
    if P is None:
        return True
    x, y = P
    return (y * y - (x * x * x + a * x + b)) % p == 0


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
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        bb = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, bb * bb % p, t * bb * bb % p, r * bb % p
    return r


def random_point(a, b, p, rng):
    while True:
        x = rng.randrange(p)
        y = sqrt_mod(x * x * x + a * x + b, p)
        if y is not None:
            return (x, y if rng.random() < 0.5 else (-y) % p)


def rho_bits(ell):
    return 0.5 * math.log2(math.pi * ell / 4) if ell and ell > 1 else 0.0


def largest_prime(primes, unfactored):
    if unfactored:
        return None
    return max(primes) if primes else 1


def embedding_degree(p, r, bound):
    if r is None or r < 2:
        return None, "no prime subgroup order"
    if r == p:
        return None, "r = p (anomalous subgroup): pairing transfer undefined, p-adic attack applies instead"
    x = p % r
    v = 1
    for k in range(1, bound + 1):
        v = v * x % r
        if v == 1:
            return k, "smallest k with r | p^k - 1"
    return None, f"k > {bound}"


def cm_info(p, t, rho_iters):
    d0 = t * t - 4 * p
    info = {"trace": t, "frobenius_discriminant": d0}
    if d0 == 0:
        info["note"] = "t^2 = 4p impossible for prime p"
        return info
    primes, unfactored = factorize(d0, rho_iters)
    if unfactored:
        info["factorization_complete"] = False
        info["unfactored"] = unfactored
        return info
    sqf, s = 1, 1
    for q, e in primes.items():
        if e % 2:
            sqf *= q
        s *= q ** (e // 2)
    d = -sqf
    if d % 4 == 1:
        dk, f = d, s
    else:
        dk, f = 4 * d, s // 2
    assert f * f * dk == d0
    info.update({
        "factorization_complete": True,
        "abs_frobenius_discriminant_factorization": {str(k): v for k, v in primes.items()},
        "fundamental_discriminant": dk,
        "frobenius_conductor": f,
        "log2_abs_fundamental_discriminant": round(math.log2(-dk), 2),
        "class_number_one": dk in CLASS_NUMBER_ONE,
    })
    return info


def j_invariant(a, b, p):
    num = 4 * pow(a, 3, p) % p
    den = (num + 27 * b * b) % p
    return 1728 * num * pow(den, -1, p) % p


def analyze(p, a, b, G, n, h, B=100, twist_cofactor_max=8, small_dk_bits=20,
            random_checks=16, rho_iters=4_000_000, seed=2024):
    a %= p
    b %= p
    G = None if G is None else (G[0] % p, G[1] % p)
    res = {"input": {"p": p, "a": a, "b": b, "G": list(G) if G else None, "n": n, "h": h,
                     "embedding_bound": B}}
    errors = []
    if not is_prime(p) or p <= 3:
        errors.append("p is not a prime > 3")
    if (4 * a ** 3 + 27 * b ** 2) % p == 0:
        errors.append("singular curve: 4a^3 + 27b^2 = 0 mod p")
    if G is None or not on_curve(G, a, b, p):
        errors.append("G is not an affine point on the curve")
    if n < 1 or h < 1:
        errors.append("n and h must be positive")
    N = n * h
    t = p + 1 - N
    if t * t > 4 * p:
        errors.append("n*h violates the Hasse bound |p+1-#E| <= 2 sqrt(p)")
    if errors:
        res["valid"] = False
        res["errors"] = errors
        return res
    nG_zero = ec_mul(n, G, a, p) is None
    if not nG_zero:
        res["valid"] = False
        res["errors"] = ["n*G != O"]
        return res
    n_kind = primality_kind(n)
    n_prime = n_kind != "composite"
    certified = n_prime and n * n > 16 * p
    rng = random.Random(seed ^ p)
    random_ok = all(ec_mul(N, random_point(a, b, p, rng), a, p) is None for _ in range(random_checks))
    if not random_ok:
        res["valid"] = False
        res["errors"] = ["#E = n*h annihilates G but not a random point: n*h is not the group order"]
        return res
    res["valid"] = True
    res["group_order"] = N
    res["order_certificate"] = (
        "rigorous: n prime, n*G = O, n > 4 sqrt(p), n*h is the unique multiple of n in the Hasse interval"
        if certified else
        f"heuristic: n*h annihilates G and {random_checks} random points")
    res["j_invariant"] = j_invariant(a, b, p)
    res["trace"] = t
    res["anomalous"] = N == p
    res["supersingular"] = t % p == 0
    res["n_primality"] = n_kind
    res["n_rho_bits"] = round(rho_bits(n), 2) if n_prime else None

    fac, unf = factorize(N, rho_iters)
    ell = largest_prime(fac, unf)
    res["order_factorization"] = {str(k): v for k, v in fac.items()}
    res["order_unfactored"] = unf
    res["largest_prime_factor"] = ell
    res["largest_prime_rho_bits"] = round(rho_bits(ell), 2) if ell else None
    res["n_squared_divides_order"] = n > 1 and N % (n * n) == 0

    r = n if n_prime else ell
    k, why = embedding_degree(p, r, B)
    res["embedding_degree_subgroup"] = r
    res["embedding_degree"] = k
    res["embedding_degree_note"] = why

    Nt = 2 * p + 2 - N
    tfac, tunf = factorize(Nt, rho_iters)
    tell = largest_prime(tfac, tunf)
    res["twist"] = {
        "order": Nt,
        "factorization": {str(q): e for q, e in tfac.items()},
        "unfactored": tunf,
        "largest_prime_factor": tell,
        "cofactor": Nt // tell if tell else None,
        "rho_bits": round(rho_bits(tell), 2) if tell else None,
    }
    res["cm"] = cm_info(p, t, rho_iters)

    flags = []
    if res["anomalous"]:
        flags.append("anomalous")
    if res["supersingular"]:
        flags.append("supersingular")
    if k is not None:
        flags.append(f"embedding_degree_{k}")
        flags.append("low_embedding_degree")
    if not n_prime:
        flags.append("n_not_prime")
    if not certified:
        flags.append("order_not_certified")
    if res["n_squared_divides_order"]:
        flags.append("n_squared_divides_order")
    if res["j_invariant"] == 0:
        flags.append("j_0")
    if res["j_invariant"] == 1728 % p:
        flags.append("j_1728")
    cm = res["cm"]
    if cm.get("factorization_complete"):
        if cm["class_number_one"]:
            flags.append("cm_class_number_one")
        if cm["log2_abs_fundamental_discriminant"] < small_dk_bits:
            flags.append("small_cm_discriminant")
    else:
        flags.append("cm_discriminant_unfactored")
    tw = res["twist"]
    if tw["cofactor"] is None:
        flags.append("twist_unfactored")
    elif tw["cofactor"] <= twist_cofactor_max:
        flags.append("small_cofactor_twist")
    else:
        flags.append("large_cofactor_twist")
    if h <= twist_cofactor_max and n_prime and not res["anomalous"] and k is None:
        flags.append("generic")
    res["flags"] = flags
    return res


def _int(v):
    return int(v, 0) if isinstance(v, str) else int(v)


def analyze_record(rec, **kw):
    G = rec.get("G") or rec.get("P") or [rec.get("Gx", rec.get("Px")), rec.get("Gy", rec.get("Py"))]
    return analyze(_int(rec["p"]), _int(rec["a"]), _int(rec["b"]), (_int(G[0]), _int(G[1])),
                   _int(rec["n"]), _int(rec.get("h", 1)), **kw)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--json", help="file with one curve record or a list of records")
    for k in ("p", "a", "b", "gx", "gy", "n", "h"):
        ap.add_argument("--" + k)
    ap.add_argument("--bound", type=int, default=100)
    args = ap.parse_args(argv)
    if args.json:
        with open(args.json) as fh:
            data = json.load(fh)
        recs = data if isinstance(data, list) else [data]
        out = [dict(id=r.get("id"), **analyze_record(r, B=args.bound)) for r in recs]
    else:
        out = analyze(_int(args.p), _int(args.a), _int(args.b), (_int(args.gx), _int(args.gy)),
                      _int(args.n), _int(args.h or 1), B=args.bound)
    json.dump(out, sys.stdout, indent=1, default=str)
    print()


if __name__ == "__main__":
    main()
