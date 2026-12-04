"""Reproduce the finite-field Macaulay ranks, nullities, and degree-fall tables."""

import argparse
import hashlib
import json
from itertools import permutations
from math import comb, isqrt, prod
from random import Random

from macaulay import (RowBasis, degree, dense_rank, equations, evaluate,
                      macaulay_matrix, profile)

SEED = 980041
FIELDS = (65521,65537)
COLUMNS = ("D rows cols rank left_nullity Hilbert expected_H excess_H "
           "rank_top new_lower_relations").split()


def det4(rows,p):
    value = 0
    for perm in permutations(range(4)):
        inversions = sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))
        value += (-1)**inversions * prod(row[k] for row,k in zip(rows,perm))
    return value%p


def check_source(f,n,p,a,b,r,rng):
    def numeric(x,y):
        return ((x-y)**2, -2*((x+y)*(x*y+a)+2*b), (x*y-a)**2-4*b*(x+y))
    for _ in range(12):
        x,y,z = [rng.randrange(p) for _ in range(3)]
        A,B,C = numeric(x,y)
        if n == 2:
            expected = (A*r*r+B*r+C)%p
            point = (x,y)
        else:
            D,E,F = numeric(z,r)
            expected = det4(((A,B,C,0),(0,A,B,C),(D,E,F,0),(0,D,E,F)),p)
            point = (x,y,z)
        assert evaluate(f,point,p)==expected


def controls():
    p = FIELDS[0]
    x2, x2_x = {(2,):1},{(2,):1,(1,):p-1}
    for generators,expected in [([x2,x2],(1,1,0)),([x2,x2_x],(2,0,1))]:
        idx,m = macaulay_matrix(generators,1,2)
        full,top = RowBasis(p),RowBasis(p)
        for row in m:
            full.append(row)
            top.append({i:c for i,c in row.items() if i==idx[(2,)]})
        assert (len(full),len(m)-len(full),len(full)-len(top))==expected


def cases():
    for p in FIELDS:
        assert all(p%q for q in range(2,isqrt(p)+1))
        for d in (2,3,4):
            rng = Random(SEED+p+d)
            variants = [("progression",list(range(d)))]
            for i in range(3):
                choices = rng.sample(range(p-1),d)
                roots = sorted(k if k<37 else k+1 for k in choices)
                variants.append((f"random-{i+1}",roots))
            for name,roots in variants:
                for n in (2,3):
                    yield name,n,p,2,1,37,roots
    for name,roots in (("anchor-progression",[0,1,2]),("anchor-irregular",[0,1,18911])):
        for n in (2,3):
            yield name,n,65521,2,1,1,roots


def run():
    controls()
    rng = Random(SEED)
    profiles, examples = [],[]
    for name,n,p,a,b,r,roots in cases():
        gens = equations(n,p,a,b,r,roots)
        assert len(set(roots)) == len(roots)
        e = 2 if n == 2 else 4
        top = {k:c for k,c in gens[-1].items() if sum(k)==degree(gens[-1])}
        assert top == {(e,)*n:1}
        check_source(gens[-1],n,p,a,b,r,rng)
        rows,zeros = profile(gens,n,p,roots)
        if rows not in profiles:
            profiles.append(rows)
        profile_id = 1+profiles.index(rows)
        d = len(roots)
        # Materialize a separate test matrix and compare to dense Gaussian elimination.
        D = d+1 if n==3 else max(4,d+1)
        idx,test = macaulay_matrix(gens,n,D)
        dense = [[v.get(i,0) for i in range(len(idx))] for v in test]
        assert dense_rank(dense,p)==rows[D][3]
        reg = next(row[0] for row in rows if row[8]==comb(row[0]+n-1,n-1))
        first_fall = next((row[0] for row in rows if row[9]),None)
        first_excess = next((row[0] for row in rows if row[7]),None)
        examples.append(dict(kind=name,system="S"+str(n+1),p=p,a=a,b=b,r=r,
                             roots=roots,d=d,profile=profile_id,zeros=zeros,dreg_top=reg,
                             first_fall=first_fall,first_excess_H=first_excess))
    encoded = json.dumps([examples,profiles],sort_keys=True,separators=(",",":")).encode()
    return dict(ok=True,cases=len(examples),degrees_tested=sum(len(profiles[c["profile"]-1]) for c in examples),
                subregular=sum(c["first_fall"] is not None and c["first_fall"]<c["dreg_top"] for c in examples),
                sha256=hashlib.sha256(encoded).hexdigest(),fields=FIELDS,seed=SEED,columns=COLUMNS,
                examples=examples,profiles=profiles)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table",action="store_true",help="expand the degree profiles into a table")
    options = parser.parse_args()
    result = run()
    if options.table:
        print("system p d class profile"," ".join(COLUMNS))
        for case in result["examples"]:
            for row in result["profiles"][case["profile"]-1]:
                print(case["system"],case["p"],case["d"],case["kind"],case["profile"],*row)
    else:
        print(json.dumps(result,separators=(",",":")))
