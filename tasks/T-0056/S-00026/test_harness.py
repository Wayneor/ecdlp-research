import json
import math
import os
import random
import unittest

from curvegen import load_instance, plant, planted_curve, validate_structure
from ec import Curve, is_prime, sqrt_mod
from harness import extrapolate, fit_power_law, run_one
from solvers import SOLVERS

HERE = os.path.dirname(os.path.abspath(__file__))


class TestArithmetic(unittest.TestCase):
    def test_is_prime(self):
        small = [q for q in range(2, 3000) if all(q % d for d in range(2, math.isqrt(q) + 1))]
        self.assertEqual([q for q in range(3000) if is_prime(q)], small)
        self.assertFalse(is_prime(3215031751))
        self.assertTrue(is_prime(2 ** 61 - 1))

    def test_sqrt_mod(self):
        for p in (13, 17, 41, 97, 1000003, 998244353):
            for x in range(1, 200):
                r = sqrt_mod(x, p)
                if r is not None:
                    self.assertEqual(r * r % p, x % p)

    def test_group_law(self):
        rng = random.Random(1)
        E = Curve(1000003, 3, 7)
        for _ in range(50):
            P, Q, R = (E.random_point(rng) for _ in range(3))
            self.assertTrue(E.on_curve(E.add(P, Q)))
            self.assertEqual(E.add(P, Q), E.add(Q, P))
            self.assertEqual(E.add(E.add(P, Q), R), E.add(P, E.add(Q, R)))
            self.assertIsNone(E.add(P, E.neg(P)))
            a, b = rng.randrange(1, 10 ** 6), rng.randrange(1, 10 ** 6)
            self.assertEqual(E.mul2(a, P, b, Q), E.add(E.mul(a, P), E.mul(b, Q)))


class TestPlantedCurves(unittest.TestCase):
    def test_small_curves_against_naive_count(self):
        for seed in range(12):
            bits = 12 + seed % 6
            rng = random.Random(seed)
            E, P, n = planted_curve(bits, rng)
            self.assertEqual(E.p.bit_length(), bits)
            self.assertEqual(E.naive_order(), 5 * n)
            self.assertTrue(is_prime(n))
            self.assertIsNotNone(P)
            self.assertTrue(E.on_curve(P))
            self.assertIsNone(E.mul(n, P))

    def test_structural_invariants_20_to_36(self):
        for bits in range(20, 37, 4):
            rng = random.Random(f"t{bits}")
            E, P, n = planted_curve(bits, rng)
            self.assertEqual(E.p.bit_length(), bits)
            checks = validate_structure(E, P, n, 5, random.Random(bits))
            self.assertTrue(all(checks.values()), checks)
            tg = plant(E, P, n, rng)
            self.assertEqual(E.mul(tg.k, P), tg.Q)

    def test_exact_order(self):
        rng = random.Random(7)
        E, P, n = planted_curve(24, rng)
        for d in (1, 5):
            self.assertIsNotNone(E.mul(d, P))
        self.assertIsNone(E.mul(n, P))
        self.assertIsNotNone(E.mul(n - 1, P))


class TestSolvers(unittest.TestCase):
    def test_solvers_recover_planted_k(self):
        for bits in (16, 20, 24):
            for c in range(3):
                rng = random.Random(f"s{bits}-{c}")
                E, P, n = planted_curve(bits, rng)
                for t in range(3):
                    tg = plant(E, P, n, rng, label=f"{bits}-{c}-{t}")
                    for name, fn in SOLVERS.items():
                        row = run_one(name, fn, tg, random.Random(t))
                        self.assertTrue(row["correct"], (name, tg.label))

    def test_edge_scalars(self):
        rng = random.Random(3)
        E, P, n = planted_curve(18, rng)
        for k in (1, 2, n - 1):
            tg = plant(E, P, n, rng)
            tg.k, tg.Q = k, E.mul(k, P)
            for name, fn in SOLVERS.items():
                self.assertTrue(run_one(name, fn, tg, random.Random(k))["correct"], (name, k))

    def test_instances_structure(self):
        with open(os.path.join(HERE, "instances.json")) as f:
            data = json.load(f)
        for d in data:
            tg = load_instance(d)
            checks = validate_structure(tg.curve, tg.P, tg.n, tg.h, random.Random(0),
                                        full_order=d["bits"] <= 40)
            self.assertTrue(all(checks.values()), (d["id"], checks))
            self.assertTrue(tg.curve.on_curve(tg.Q))


class TestFit(unittest.TestCase):
    def test_recovers_known_exponent(self):
        rng = random.Random(5)
        rows = []
        for b in range(20, 41, 2):
            for c in range(5):
                for t in range(4):
                    rows.append({"bits": b, "curve": f"{b}-{c}", "label": f"{b}-{c}-{t}",
                                 "ops_main": 3.0 * 2 ** (0.5 * b) * 2 ** rng.gauss(0, 0.5)})
        fit = fit_power_law(rows, n_boot=300)
        self.assertAlmostEqual(fit["alpha"], 0.5, delta=0.03)
        lo, hi = fit["alpha_ci_boot"]
        self.assertTrue(lo < 0.5 < hi)
        ex = extrapolate(fit, 128)
        self.assertAlmostEqual(ex["log2_cost"], math.log2(3) + 64, delta=3)
        self.assertLess(ex["log2_cost_ci"][0], ex["log2_cost"])
        self.assertLess(ex["log2_single_run_pi"][0], ex["log2_cost_ci"][0])


if __name__ == "__main__":
    unittest.main(verbosity=2)
