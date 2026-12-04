"""Reproduce the 20..64 bit CPython residue and generic EC addition benchmark."""

import gc
import hashlib
import json
import math
import platform
import random
import statistics
import sys
import time
from collections import Counter
from fractions import Fraction


SEED = 1082026
SAMPLES = 128
BATCH = 64
ROUNDS = 7
MIN_CALIBRATION_NS = 4_000_000
METHODS = ("mul", "inv", "affine", "mixed", "batch64")


def prime64(n):
    """Deterministic Miller-Rabin bases for n < 2^64."""
    if n < 2 or n >= 2 ** 64:
        raise ValueError(n)
    if n % 2 == 0:
        return n == 2
    odd = n - 1
    e = 0
    while odd % 2 == 0:
        e += 1
        odd //= 2
    for base in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if base % n == 0:
            continue
        v = pow(base, odd, n)
        if v in (1, n - 1):
            continue
        for _ in range(e - 1):
            v = v * v % n
            if v == n - 1:
                break
        else:
            return False
    return True


def choose_prime(bits):
    p = 2 ** bits - 1
    while not prime64(p):
        p -= 4
    return p


def random_point(rng, p):
    while True:
        x = rng.randrange(p)
        rhs = (x ** 3 + 7) % p
        y = pow(rhs, (p + 1) // 4, p)
        if y * y % p == rhs:
            return x, (-y) % p if rng.getrandbits(1) else y


def affine_add(left, right, p):
    x, y = left
    u, v = right
    s = (v - y) * pow((u - x) % p, -1, p) % p
    new_x = (s * s - x - u) % p
    return new_x, (s * (x - new_x) - y) % p


def mixed_add(left, right, p):
    x, y, z = left
    u, v = right
    zz = z * z % p
    h = (u * zz - x) % p
    r = (v * (z * zz % p) - y) % p
    hh = h * h % p
    hhh = h * hh % p
    w = x * hh % p
    new_x = (r * r - hhh - 2 * w) % p
    return new_x, (r * (w - new_x) - y * hhh) % p, z * h % p


def batch_add(pairs, p):
    prefixes, denoms = [], []
    product = 1
    for (x, _), (u, _) in pairs:
        d = (u - x) % p
        prefixes.append(product)
        denoms.append(d)
        product = product * d % p
    inverse = pow(product, -1, p)
    sums = [None] * len(pairs)
    for i in range(len(pairs) - 1, -1, -1):
        (x, y), (u, v) = pairs[i]
        reciprocal = prefixes[i] * inverse % p
        inverse = inverse * denoms[i] % p
        s = (v - y) * reciprocal % p
        new_x = (s * s - x - u) % p
        sums[i] = (new_x, (s * (x - new_x) - y) % p)
    return sums


def digits(n):
    return (n.bit_length() + sys.int_info.bits_per_digit - 1) // sys.int_info.bits_per_digit


def make_case(bits):
    p = choose_prime(bits)
    if p.bit_length() != bits or p % 4 != 3:
        raise RuntimeError("Bad modulus")
    rng = random.Random(SEED + bits)
    operands = [(rng.randrange(1, p), rng.randrange(1, p)) for _ in range(SAMPLES)]
    affine_pairs, mixed_pairs = [], []
    for _ in range(SAMPLES):
        left, right = random_point(rng, p), random_point(rng, p)
        while right[0] == left[0]:
            right = random_point(rng, p)
        x, y = left
        z = rng.randrange(2, p)
        affine_pairs.append((left, right))
        mixed_pairs.append((((x * z ** 2) % p, (y * z ** 3) % p, z), right))
    blocks = [affine_pairs[i:i + BATCH] for i in range(0, SAMPLES, BATCH)]
    kernels = {
        "mul": lambda: [(x * y) % p for x, y in operands],
        "inv": lambda: [pow(x, -1, p) for x, _ in operands],
        "affine": lambda: [affine_add(l, r, p) for l, r in affine_pairs],
        "mixed": lambda: [mixed_add(l, r, p) for l, r in mixed_pairs],
        "batch64": lambda: [batch_add(block, p) for block in blocks],
    }
    checked = {method: run() for method, run in kernels.items()}
    batch_sums = [point for block in checked["batch64"] for point in block]
    for i, ((x, y), (u, v)) in enumerate(affine_pairs):
        f, g = operands[i]
        if checked["mul"][i] != divmod(f * g, p)[1] or f * checked["inv"][i] % p != 1:
            raise RuntimeError(f"field operation at {bits}/{i}")
        ax, ay = checked["affine"][i]
        jx, jy, jz = checked["mixed"][i]
        # Chord through the two inputs passes through the negation of the sum.
        if ((u - x) * (-ay - y) - (v - y) * (ax - x)) % p:
            raise RuntimeError(f"chord at {bits}/{i}")
        if ((v - y) ** 2 - (u - x) ** 2 * (x + u + ax)) % p:
            raise RuntimeError(f"third intersection at {bits}/{i}")
        if (ay ** 2 - ax ** 3 - 7) % p or batch_sums[i] != (ax, ay):
            raise RuntimeError(f"curve or batch sum at {bits}/{i}")
        if not jz or (ax * jz ** 2 - jx) % p or (ay * jz ** 3 - jy) % p:
            raise RuntimeError(f"mixed sum at {bits}/{i}")
    sample_hash = hashlib.sha256(repr(checked).encode("ascii")).hexdigest()
    diagnostics = {
        "prime": p,
        "modulus_digits": digits(p),
        "operand_digit_counts": dict(Counter(digits(n) for pair in operands for n in pair)),
        "product_digit_counts": dict(Counter(digits(x * y) for x, y in operands)),
        "check_sha256": sample_hash,
    }
    return kernels, diagnostics


def duration(run, loops):
    start = time.perf_counter_ns()
    for _ in range(loops):
        run()
    return time.perf_counter_ns() - start


def measure(kernels):
    cells = list(kernels)
    rng = random.Random(SEED)
    rng.shuffle(cells)
    loops = {}
    timings = {c: [] for c in cells}
    for c in cells:
        n = 1
        while duration(kernels[c], n) < MIN_CALIBRATION_NS:
            n *= 2
        loops[c] = n
    for _ in range(ROUNDS):
        rng.shuffle(cells)
        for c in cells:
            timings[c].append(duration(kernels[c], loops[c]))
    return loops, timings


def log_fit(points):
    """OLS log(ns/op) = intercept + exponent * log(bit length)."""
    xy = [(math.log(x), math.log(y)) for x, y in points]
    x0 = statistics.mean(x for x, _ in xy)
    y0 = statistics.mean(y for _, y in xy)
    slope = sum((x-x0)*(y-y0) for x,y in xy) / sum((x-x0)**2 for x,_ in xy)
    residual = sum((y-y0-slope*(x-x0))**2 for x,y in xy)
    variation = sum((y-y0)**2 for _,y in xy)
    return {"n": len(points), "slope": slope, "intercept": y0 - slope*x0,
            "r2": 1-residual/variation if len(points) > 2 and variation else None}


def main():
    if sys.implementation.name != "cpython" or sys.int_info.bits_per_digit != 30:
        raise SystemExit("This benchmark targets a CPython build with 30 bits per PyLong digit")
    bits_list = list(range(20, 65, 2))
    kernels, cases = {}, {}
    for bits in bits_list:
        callbacks, cases[bits] = make_case(bits)
        kernels.update({(bits, method): callback for method, callback in callbacks.items()})

    previously_enabled = gc.isenabled()
    gc.disable()
    try:
        loops, timings = measure(kernels)
    finally:
        if previously_enabled:
            gc.enable()
    medians = {}
    for bits in bits_list:
        cells = {}
        for method in METHODS:
            key = (bits, method)
            samples = timings[key]
            operations = SAMPLES * loops[key]
            median = Fraction(statistics.median(samples), operations)
            medians[key] = median
            cells[method] = {"ops_per_round": operations, "round_ns": samples,
                             "ns_per_op": float(median)}
        cases[bits]["timings"] = cells
    jumps = {}
    for lo, hi in [(28, 32), (58, 62)]:
        row = {}
        for m in METHODS:
            ratio = medians[hi, m] / medians[lo, m]
            row[m] = {"fraction": str(ratio), "ratio": float(ratio)}
        jumps[f"{lo}_to_{hi}"] = row
    fits = {}
    for lo, hi in [(20, 28), (30, 58), (60, 64), (20, 30), (32, 60), (62, 64)]:
        fits[f"{lo}_{hi}"] = {m: log_fit([(b, medians[b, m]) for b in bits_list if lo <= b <= hi])
                             for m in METHODS}
    fingerprint = hashlib.sha256("".join(cases[b]["check_sha256"] for b in bits_list)
                                 .encode("ascii")).hexdigest()
    result = {
        "ok": True, "validated_pairs": SAMPLES * len(bits_list),
        "validation_sha256": fingerprint, "samples_per_bits": SAMPLES, "rounds": ROUNDS,
        "seed": SEED, "min_calibration_ns": MIN_CALIBRATION_NS,
        "metadata": {"implementation": platform.python_implementation(),
                     "python": platform.python_version(), "system": platform.system(),
                     "machine": platform.machine(), "bits_per_digit": sys.int_info.bits_per_digit,
                     "sizeof_digit": sys.int_info.sizeof_digit,
                     "timer_resolution_s": time.get_clock_info("perf_counter").resolution},
        "cases": cases, "jumps": jumps, "fits": fits,
    }
    print(json.dumps(result, separators=(",", ":"), sort_keys=True))


if __name__ == "__main__":
    main()
