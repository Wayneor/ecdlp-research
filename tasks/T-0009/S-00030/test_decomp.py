"""
test_decomp.py -- Validates the Semaev decomposer against EXHAUSTIVE brute
force on a small cofactor-5 curve, for m=2 and m=3, over many random targets,
and re-checks every returned relation by EC arithmetic.

    python3 test_decomp.py
"""
import random, itertools
from eccore import Curve, gen_cofactor5_curve
from semaev import build_factor_base, decompose_m2, decompose_m3

def main():
    rng = random.Random(11)
    cur = gen_cofactor5_curve(18, seed=5)
    C = Curve(cur["p"], cur["a"], cur["b"]); r = cur["r"]; G = cur["G"]
    B = 150
    fb_list, fb_set, rep = build_factor_base(C, B)

    def signed(xs, signs):
        acc = None
        for x, s in zip(xs, signs):
            acc = C.add(acc, C.mul(s, rep[x]))
        return acc

    trials = 25
    m2_hit = m3_hit = 0
    for t in range(trials):
        R = C.mul(rng.randrange(2, r), G)
        rels2 = decompose_m2(C, R, fb_list, fb_set, rep)
        for rel in rels2:
            assert signed([x for x, _ in rel], [s for _, s in rel]) == R
        brute2 = set()
        for a, b in itertools.combinations_with_replacement(fb_list, 2):
            for s1 in (1, -1):
                for s2 in (1, -1):
                    if C.add(C.mul(s1, rep[a]), C.mul(s2, rep[b])) == R:
                        brute2.add(frozenset([(a, s1), (b, s2)]))
        assert set(frozenset(rel) for rel in rels2) == brute2, (t, "m2")
        if brute2:
            m2_hit += 1
        rels3 = decompose_m3(C, R, fb_list, fb_set, rep)
        for rel in rels3:
            assert signed([x for x, _ in rel], [s for _, s in rel]) == R
        brute3 = set()
        for combo in itertools.combinations_with_replacement(fb_list, 3):
            for signs in itertools.product((1, -1), repeat=3):
                if signed(combo, signs) == R:
                    brute3.add(frozenset(zip(combo, signs)))
        assert set(frozenset(rel) for rel in rels3) == brute3, (t, "m3")
        if brute3:
            m3_hit += 1
    print(f"p={cur['p']} |F|={len(fb_list)}  trials={trials}")
    print("Semaev decomposer == exhaustive brute force for ALL targets (m=2, m=3). PASS")
    print(f"targets with >=1 decomposition: m2={m2_hit}/{trials}, m3={m3_hit}/{trials}")

if __name__ == "__main__":
    main()
