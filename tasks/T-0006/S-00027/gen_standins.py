import json
import math
import random
import sys

from ecinv import ec_add, ec_mul, is_prime, on_curve, random_point


def tate5_curve(t, p):
    a1, a2, a3 = (1 - t) % p, (-t) % p, (-t) % p
    b2 = (a1 * a1 + 4 * a2) % p
    b4 = (a1 * a3) % p
    b6 = (a3 * a3) % p
    c4 = (b2 * b2 - 24 * b4) % p
    c6 = (-b2 ** 3 + 36 * b2 * b4 - 216 * b6) % p
    return (-27 * c4) % p, (-54 * c6) % p


def bsgs_multiple(Q, lo, hi, a, p):
    m = math.isqrt(hi - lo + 1) + 1
    table = {}
    R = None
    for i in range(m):
        key = None if R is None else (R[0], (-R[1]) % p)
        table.setdefault(key, i)
        R = ec_add(R, Q, a, p)
    step = ec_mul(m, Q, a, p)
    T = ec_mul(lo, Q, a, p)
    for g in range(m + 1):
        if T in table:
            return lo + g * m + table[T]
        T = ec_add(T, step, a, p)
    return None


def find_curve(bits, rng):
    while True:
        p = rng.randrange(1 << (bits - 1), 1 << bits) | 1
        if is_prime(p):
            break
    s = math.isqrt(4 * p) + 1
    lo5, hi5 = -(-(p + 1 - s) // 5), (p + 1 + s) // 5
    tries = 0
    while True:
        tries += 1
        t = rng.randrange(2, p - 1)
        a, b = tate5_curve(t, p)
        if (4 * a ** 3 + 27 * b * b) % p == 0:
            continue
        R = random_point(a, b, p, rng)
        Q = ec_mul(5, R, a, p)
        if Q is None:
            continue
        j = bsgs_multiple(Q, lo5, hi5, a, p)
        if j is None or not is_prime(j) or j * j <= 16 * p:
            continue
        N = 5 * j
        if (p + 1 - N) ** 2 > 4 * p:
            continue
        assert on_curve(Q, a, b, p) and ec_mul(j, Q, a, p) is None
        return {"id": f"SC5-{bits}", "bits": bits, "p": p, "a": a, "b": b,
                "G": [Q[0], Q[1]], "n": j, "h": 5, "tate_parameter": t, "tries": tries}


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 6006
    rng = random.Random(seed)
    out = [find_curve(bits, rng) for bits in (24, 32, 40, 48, 56, 64)]
    json.dump({"seed": seed, "curves": out}, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main()
