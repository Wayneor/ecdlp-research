"""Exhaustive coefficient-shift pilots for two finite point-count hypotheses."""
from array import array
from collections import Counter
from math import comb, isqrt
import json


SIZE = 48
BITS = (16, 18, 20)


def prime_for(bits):
    p = (2**bits - 2) // SIZE * SIZE + 1
    while any(p % d == 0 for d in range(3, isqrt(p) + 1, 2)):
        p -= SIZE
    return p


def subgroup(p):
    for candidate in range(2, p):
        g = pow(candidate, (p-1)//SIZE, p)
        if pow(g, SIZE//2, p) != 1 and pow(g, SIZE//3, p) != 1:
            H = {pow(g, k, p) for k in range(SIZE)}
            assert len(H) == SIZE and pow(g, SIZE, p) == 1
            return sorted(H)
    raise ArithmeticError("no subgroup generator")


def characters(p):
    chi = array("b", [-1]) * p
    chi[0] = 0
    for y in range(1, (p+1)//2):
        chi[y*y % p] = 1
    return chi + chi  # b and shift each lie in [0,p-1].


def centered_kurtosis(hist):
    n = sum(hist.values())
    s1, s2, s3, s4 = [sum(w*k**i for k, w in hist.items()) for i in range(1, 5)]
    return ((n**3*s4 - 4*n*n*s1*s3 + 6*n*s1*s1*s2 - 3*s1**4)
            / (n*s2-s1*s1)**2)


def run(bits):
    p = prime_for(bits)
    chi = characters(p)
    I = list(range(1, SIZE+1))
    shifts = [(x*x*x+x) % p for x in I]
    weights = Counter(shifts)
    # Under a uniform coefficient b the p*(second moment) is p*D-M^2.
    D = sum(w*w for w in weights.values())
    all_hist, smooth_hist = Counter(), Counter()
    for b in range(p):
        value = sum(chi[b+t] for t in shifts)
        all_hist[value] += 1
        if (4+27*b*b) % p:
            smooth_hist[value] += 1
    assert sum(k*w for k, w in all_hist.items()) == 0
    assert sum(k*k*w for k, w in all_hist.items()) == p*D - SIZE*SIZE
    kurtosis = centered_kurtosis(smooth_hist)
    prediction = 3 - 2*sum(w**4 for w in weights.values())/(D*D)

    H = subgroup(p)
    cube_counts = Counter(pow(x, 3, p) for x in H)
    assert len(cube_counts) == SIZE//3 and set(cube_counts.values()) == {3}
    cubes = sorted(cube_counts)
    excluded = {0} | {-c % p for c in cubes}
    admissible = p-len(excluded)
    balanced = 0
    for b in range(p):
        if b not in excluded:
            orbit_sum = sum(chi[b+t] for t in cubes)
            balanced += (orbit_sum == 0)
    freq, ref = balanced / admissible, comb(16, 8) / 2**16
    # Independent direct (x,y) test for the first three sample coefficients.
    if bits == 16:
        for b in (1, 2, 3):
            for a, xs in [(1, I), (0, H)]:
                lhs = Counter(y*y % p for y in range(p))
                count = sum(lhs[(x**3+a*x+b) % p] for x in xs)
                assert count == len(xs) + sum(chi[b+(x**3+a*x)%p] for x in xs)
    return dict(bits=bits, p=p, smooth=sum(smooth_hist.values()),
                interval_image_size=len(weights), interval_kurtosis=kurtosis,
                interval_reference=prediction, h1_gap=abs(kurtosis-prediction),
                h1_pass=abs(kurtosis-prediction) <= .30,
                orbit_admissible=admissible, orbit_balanced=balanced,
                orbit_rate=freq, orbit_reference=ref, h2_gap=abs(freq-ref),
                h2_pass=abs(freq-ref) <= .02)

if __name__ == "__main__":
    print(json.dumps({"ok": True, "size": SIZE, "pilots": [run(b) for b in BITS]}))
