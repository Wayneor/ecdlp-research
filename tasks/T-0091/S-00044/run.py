"""Verify and time Schoof. The final stdout line is a machine-readable check."""

import argparse
import hashlib
import json
import platform
import sys
from math import prod
from random import Random
from statistics import median
from time import perf_counter

from reference import _mul, fixtures, naive_count, reference_count
from schoof import Polynomials, Quotient, SmallerModulus, count_points, division_polynomials


def points(p,a,b):
    return [(x,y) for x in range(p) for y in range(p) if (y*y-(x*x+a)*x-b)%p == 0]


def division_checks():
    """Check n-torsion using numerical repeated addition on ordinary finite points."""
    tested = 0
    for n in (2,3,4,5,6,7,8,11,13,17,19):
        found = False
        for p in (43,47,53,59,61,71,73,79):
            for a in range(4):
                for b in range(1,16):
                    if (4*a**3 + 27*b*b)%p == 0:
                        continue
                    order = naive_count(p,a,b)
                    if order % n or order < 2*n:
                        continue
                    poly = division_polynomials(Polynomials(p),a,b)(n)
                    degree = (n*n-(1 if n%2 else 4))//2
                    assert len(poly)-1 == degree and poly[-1] == (n if n%2 else n//2)
                    positives = negatives = 0
                    for x,y in points(p,a,b):
                        value = 0
                        for coeff in reversed(poly):
                            value = (value*x+coeff) % p
                        if n % 2 == 0:
                            value = 2*y*value % p
                        torsion = _mul(n,(x,y),p,a) is None
                        assert (value == 0) == torsion
                        positives += torsion
                        negatives += not torsion
                    if positives and negatives:
                        tested += positives+negatives
                        found = True
                        break
                if found:
                    break
            if found:
                break
        assert found, ("missing positive and negative n-torsion",n)
    return tested


def ring_checks():
    rng = Random(91)
    p = 65521
    F = Polynomials(p)
    tests = 0
    for degree in (3,7,12,31,60,180):
        m = F.poly([rng.randrange(p) for _ in range(degree)]+[1])
        R = Quotient(F,m)
        for _ in range(5):
            u,v = (F.poly(rng.randrange(p) for _ in range(degree)) for _ in range(2))
            c = [0]*(len(u)+len(v)-1)
            for i,ui in enumerate(u):
                for j,vj in enumerate(v):
                    c[i+j] += ui*vj
            assert R.mul(u,v) == F.divide(F.poly(c),m)[1]
            tests += 1
    R = Quotient(F,F.poly((-1,0,1)))
    try:
        R.invert(F.poly((-1,1)))
    except SmallerModulus as exc:
        (factor,) = exc.args
        assert len(factor)==2 and not F.divide(R.mod,factor)[1]
    else:
        raise AssertionError("nonunit incorrectly inverted")
    return tests+1


def small_curve_checks():
    tested = 0
    for p in (5,7,11,13):
        for a in range(p):
            for b in range(p):
                if (4*a**3+27*b*b)%p:
                    expected = naive_count(p,a,b)
                    got,_ = count_points(p,a,b)
                    assert got==expected,(p,a,b,got,expected)
                    tested += 1
    try:
        count_points(101,0,0)
    except ValueError:
        return tested
    raise AssertionError("singular model accepted")


def run():
    division = division_checks()
    ring = ring_checks()
    tiny = small_curve_checks()
    rows = []
    for label,p,a,b in fixtures():
        start = perf_counter()
        reference = reference_count(p,a,b)
        ref_seconds = perf_counter()-start
        direct = None
        if p <= 11224163:
            direct = naive_count(p,a,b)
            assert reference == direct
        times = []
        for _ in range(3):
            start = perf_counter()
            cardinality, residues = count_points(p,a,b)
            times.append(perf_counter()-start)
            assert cardinality == reference
            t = p+1-reference
            assert all(t % ell == r for ell,r,_ in residues)
            assert prod(ell for ell,_,_ in residues)**2 > 16*p
        rows.append(dict(label=label,p=p,a=a,b=b,bits=p.bit_length(),order=reference,
                         trace=t,residues=residues,hasse_check=True,naive=direct,
                         median_seconds=round(median(times),6),times=[round(v,6) for v in times],
                         reference_seconds=round(ref_seconds,6)))
    stable = [[r["label"],r["p"],r["a"],r["b"],r["order"],r["residues"]] for r in rows]
    digest = hashlib.sha256(json.dumps(stable,separators=(",",":")).encode()).hexdigest()
    summary = dict(ok=True,fixtures=len(rows),bsgs=len(rows),naive=sum(r["naive"] is not None for r in rows),
                   tiny_curves=tiny,division_point_checks=division,ring_checks=ring,sha256=digest)
    return dict(**summary,python=sys.version.split()[0],platform=platform.system()+" "+platform.machine(),
                cpu=platform.processor(),timing_repetitions=3,rows=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table",action="store_true",help="format the timing table as plain text")
    options = parser.parse_args()
    data = run()
    if not options.table:
        print(json.dumps(data,separators=(",",":")))
    else:
        print("curve bits count trace max_ell naive median_s")
        for r in data["rows"]:
            print(r["label"],r["bits"],r["order"],r["trace"],r["residues"][-1][0],
                  "yes" if r["naive"] is not None else "-",r["median_seconds"])
