"""Reproduce the complete fixed-seed T-0093 experiment with standard Python."""
from bisect import bisect_right
from collections import Counter
from itertools import combinations
import hashlib
import json
import math
from pathlib import Path
import random


N = 50_000
MODULI = (16, 3, 5, 7, 11)
WINDOW = 8
ALPHA = .01


def rng_for(label, phase):
    digest = hashlib.sha256(f"T-0093/v1/{label}/{phase}".encode()).digest()
    return random.Random(int.from_bytes(digest, "big"))


def add(P, Q, p, a):
    if P is None or Q is None:
        return Q if P is None else P
    x, y = P
    u, v = Q
    if x == u:
        if (y + v) % p == 0:
            return None
        numerator, denominator = 3*x*x + a, 2*y
    else:
        numerator, denominator = v - y, u - x
    slope = numerator * pow(denominator, -1, p) % p
    z = (slope*slope - x - u) % p
    return z, (slope*(x-z) - y) % p


def double_add(k, P, p, a):
    result = None
    while k:
        if k & 1:
            result = add(result, P, p, a)
        k >>= 1
        P = add(P, P, p, a)
    return result


def make_table(P, n, p, a):
    tables = []
    for offset in range(0, n.bit_length(), WINDOW):
        size = 1 << min(n.bit_length() - offset, WINDOW)
        block = [None, P]
        for _ in range(2, size):
            block.append(add(block[-1], P, p, a))
        tables.append(block)
        P = add(block[-1], P, p, a)
    return tables


def fixed(k, tables, p, a):
    P = None
    for block in tables:
        P = add(P, block[k % (1 << WINDOW)], p, a)
        k >>= WINDOW
    return P


def samples(curve):
    label, p, a, b, x, y, n, h = curve
    assert h == 5 and n % 2 and (y*y - x*x*x - a*x - b) % p == 0
    assert (4*a**3 + 27*b*b) % p and abs(h*n - p - 1)**2 <= 4*p
    P = x, y
    assert double_add(n, P, p, a) is None
    tables = make_table(P, n, p, a)
    check_rng = rng_for(label, "check")
    for k in [0, 1, n-1] + [check_rng.randrange(n) for _ in range(20)]:
        assert fixed(k, tables, p, a) == double_add(k, P, p, a)
    sg_rng = rng_for(label, "subgroup")
    subgroup = [fixed(sg_rng.randrange(1, n), tables, p, a)[0] for _ in range(N)]

    # Odd group order excludes y=0. Each accepted x has exactly two signs
    # and thus exactly the x marginal of a uniform non-identity curve point.
    full_rng = rng_for(label, "curve")
    full = []
    while len(full) < N:
        x = full_rng.randrange(p)
        rhs = (x*x*x + a*x + b) % p
        assert rhs != 0
        if pow(rhs, (p-1)//2, p) == 1:
            full.append(x)
    return subgroup, full


def chi_tail(stat, df):
    # Q(df/2, stat/2) for integer or half-integer df/2, via recurrence.
    z = stat / 2
    if not z:
        return 1.
    s = .5 if df % 2 else 1.
    tail = math.erfc(math.sqrt(z)) if df % 2 else math.exp(-z)
    while s < df / 2:
        tail += math.exp(s*math.log(z) - z - math.lgamma(s+1))
        s += 1
    return min(1., tail)


def pearson(ha, hb, masses, p):
    total = sum(ha)
    expected = [total*(m/p) for m in masses]
    c1 = sum((x-e)**2/e for x, e in zip(ha, expected))
    # Equal-sized samples. Both rows contribute to Pearson's 2-by-k statistic.
    c2 = sum((x-y)**2/(x+y) for x, y in zip(ha, hb) if x+y)
    assert all(min(x, y, e) > 5 for x, y, e in zip(ha, hb, expected))
    df = len(ha) - 1
    return (c1, chi_tail(c1, df)), (c2, chi_tail(c2, df))


def one_ks(values, p):
    # Work in common denominator p*N; test both sides of each occupied atom.
    n = len(values)
    numerator = i = 0
    while i < n:
        x = values[i]
        j = bisect_right(values, x, i)
        numerator = max(numerator, abs(i*p-n*x), abs(j*p-n*(x+1)))
        i = j
    d = numerator / (p*n)
    return d, min(1., 2*math.exp(-2*n*d*d))


def bridge_tail(n, gap):
    # Reflection formula for a random bridge of n positive and n negative
    # steps. All tie-group endpoint gaps are bounded by the ordered path max.
    if gap == 0:
        return 1.
    ratio, terms = 1., []
    for j in range(1, n+1):
        ratio *= (n-j+1) / (n+j)
        if j % gap == 0:
            terms.append(ratio if (j//gap) % 2 else -ratio)
            if ratio < 1e-18:
                break
    return min(1., max(0., 2*math.fsum(terms)))


def two_ks(A, B):
    assert len(A) == len(B)
    n = len(A)
    i = j = gap = 0
    while i < n or j < n:
        x = B[j] if i == n else A[i] if j == n else min(A[i], B[j])
        i = bisect_right(A, x, i)
        j = bisect_right(B, x, j)
        gap = max(gap, abs(i-j))
    return gap/n, bridge_tail(n, gap)


def tests(A, B, p):
    rows = []

    def record(feature, pair):
        for baseline, (stat, prob) in zip(("field", "curve"), pair):
            rows.append(dict(feature=feature, baseline=baseline, stat=stat, p=prob))

    # A single frequency table supplies the eight marginal low-bit tests.
    A8, B8 = (Counter(x % 256 for x in sample) for sample in (A, B))
    for bit in range(8):
        half = 1 << bit
        cycle, rem = divmod(p, 2*half)
        ones = cycle*half + max(0, rem-half)
        hists = []
        for freq in (A8, B8):
            count = sum(v for k, v in freq.items() if k & half)
            hists.append([len(A)-count, count])
        record(f"bit{bit}", pearson(*hists, [p-ones, ones], p))
    for m in MODULI:
        hists = []
        for sample in (A, B):
            freq = Counter(x % m for x in sample)
            hists.append([freq[k] for k in range(m)])
        q, r = divmod(p, m)
        masses = [q + int(k < r) for k in range(m)]
        record(f"mod{m}", pearson(*hists, masses, p))
    A, B = sorted(A), sorted(B)
    record("KS", (one_ks(A, p), two_ks(A, B)))
    return rows


def adjust(rows):
    hi = 0.
    for i, row in enumerate(sorted(rows, key=lambda x: x["p"])):
        hi = max(hi, min(1., (len(rows)-i)*row["p"]))
        row["holm"] = hi


def check_statistics():
    assert abs(chi_tail(3.84145882069412, 1) - .05) < 1e-12
    assert abs(chi_tail(9.21034037197618, 2) - .01) < 1e-12
    assert abs(chi_tail(16.9189776046204, 9) - .05) < 1e-12
    assert one_ks([0, 0, 3, 3], 4)[0] == .25
    assert two_ks([0, 0, 3, 3], [0, 0, 3, 3]) == (0, 1)
    for n in range(2, 8):
        hits = [0] * (n+1)
        for lefts in combinations(range(2*n), n):
            at = worst = 0
            for i in range(2*n):
                at += 1 if i in lefts else -1
                worst = max(worst, abs(at))
            for d in range(worst+1):
                hits[d] += 1
        assert all(abs(bridge_tail(n, d) - h/hits[0]) < 1e-12 for d, h in enumerate(hits))
    trial = [{"p": p} for p in [.04, .01, .5]]
    adjust(trial)
    assert [r["holm"] for r in trial] == [.08, .03, .5]


def main():
    check_statistics()
    curves = json.loads(Path(__file__).with_name("instances.json").read_text())
    all_rows = []
    for curve in curves:
        subgroup, full = samples(curve)
        rows = tests(subgroup, full, curve[1])
        for row in rows:
            row["id"] = curve[0]
        all_rows.extend(rows)
    assert len(all_rows) == 168
    adjust(all_rows)
    significant = [r for r in all_rows if r["holm"] <= ALPHA]
    print(json.dumps(dict(ok=True, size_per_sample=N, alpha=ALPHA,
                          n_tests=len(all_rows), n_significant=len(significant),
                          tests=all_rows), separators=(",", ":"), allow_nan=False))


if __name__ == "__main__":
    main()
