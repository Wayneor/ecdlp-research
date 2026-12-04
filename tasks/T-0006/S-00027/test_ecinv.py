import json
import os
import random
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from ecinv import (analyze, ec_mul, embedding_degree, factorize, is_prime, on_curve,
                   random_point, sqrt_mod, cm_info)


def brute_order(a, b, p):
    sq = bytearray(p)
    for y in range(1, p):
        sq[y * y % p] = 1
    N = 1
    for x in range(p):
        f = (x * x * x + a * x + b) % p
        N += 1 if f == 0 else (2 if sq[f] else 0)
    return N


def point_of_order(n, h, a, b, p, rng):
    while True:
        G = ec_mul(h, random_point(a, b, p, rng), a, p)
        if G is not None:
            return G


def search(pred, rng, plo, phi, tries=200000):
    for _ in range(tries):
        p = rng.randrange(plo, phi)
        if not is_prime(p):
            continue
        a, b = rng.randrange(p), rng.randrange(p)
        if (4 * a ** 3 + 27 * b * b) % p == 0:
            continue
        N = brute_order(a, b, p)
        got = pred(p, a, b, N)
        if got:
            return p, a, b, N, got
    raise RuntimeError("search failed")


class Arithmetic(unittest.TestCase):
    def test_primality_and_factor(self):
        self.assertTrue(is_prime(2 ** 61 - 1))
        self.assertFalse(is_prime(3215031751))
        self.assertFalse(is_prime(2 ** 64 + 1))
        n = (2 ** 31 - 1) * 1000003 * 1000003 * 97
        primes, unf = factorize(n)
        self.assertEqual(unf, [])
        self.assertEqual(primes, {97: 1, 1000003: 2, 2 ** 31 - 1: 1})

    def test_sqrt(self):
        rng = random.Random(1)
        for p in (13, 17, 97, 65537, 2 ** 61 - 1):
            for _ in range(20):
                x = rng.randrange(1, p)
                r = sqrt_mod(x * x, p)
                self.assertEqual(r * r % p, x * x % p)

    def test_embedding_degree_basic(self):
        self.assertEqual(embedding_degree(23, 3, 100)[0], 2)
        self.assertEqual(embedding_degree(31, 5, 100)[0], 1)
        self.assertIsNone(embedding_degree(31, 31, 100)[0])

    def test_cm_decomposition(self):
        info = cm_info(10007, 3, 10 ** 5)
        D0 = 9 - 4 * 10007
        self.assertEqual(info["frobenius_conductor"] ** 2 * info["fundamental_discriminant"], D0)
        self.assertIn(info["fundamental_discriminant"] % 4, (0, 1))


class SpecialCurves(unittest.TestCase):
    def setUp(self):
        self.rng = random.Random(7)

    def test_supersingular_j1728_embedding_2(self):
        p = next(q for q in range(40000, 80000)
                 if q % 4 == 3 and is_prime(q) and is_prime((q + 1) // 4))
        a, b, n, h = 1, 0, (p + 1) // 4, 4
        self.assertEqual(brute_order(a, b, p), p + 1)
        G = point_of_order(n, h, a, b, p, self.rng)
        r = analyze(p, a, b, G, n, h)
        self.assertTrue(r["valid"])
        self.assertTrue(r["supersingular"])
        self.assertEqual(r["trace"], 0)
        self.assertEqual(r["embedding_degree"], 2)
        self.assertIn("j_1728", r["flags"])
        self.assertTrue(r["order_certificate"].startswith("rigorous"))
        self.assertEqual(r["cm"]["fundamental_discriminant"], -p)
        self.assertNotIn("generic", r["flags"])

    def test_supersingular_j0_embedding_2(self):
        p = next(q for q in range(40000, 80000)
                 if q % 3 == 2 and is_prime(q) and (q + 1) % 6 == 0 and is_prime((q + 1) // 6))
        a, b, n, h = 0, 1, (p + 1) // 6, 6
        self.assertEqual(brute_order(a, b, p), p + 1)
        G = point_of_order(n, h, a, b, p, self.rng)
        r = analyze(p, a, b, G, n, h)
        self.assertTrue(r["supersingular"])
        self.assertEqual(r["embedding_degree"], 2)
        self.assertIn("j_0", r["flags"])

    def test_anomalous_cm_minus3(self):
        v = next(v for v in range(301, 2001, 2) if is_prime((1 + 3 * v * v) // 4))
        p = (1 + 3 * v * v) // 4
        b = next(b for b in range(1, 50) if brute_order(0, b, p) == p)
        G = random_point(0, b, p, self.rng)
        r = analyze(p, 0, b, G, p, 1)
        self.assertTrue(r["valid"])
        self.assertTrue(r["anomalous"])
        self.assertIn("anomalous", r["flags"])
        self.assertEqual(r["trace"], 1)
        self.assertIsNone(r["embedding_degree"])
        self.assertIn("anomalous", r["embedding_degree_note"])
        self.assertEqual(r["cm"]["fundamental_discriminant"], -3)
        self.assertEqual(r["cm"]["frobenius_conductor"], v)
        self.assertIn("cm_class_number_one", r["flags"])
        self.assertNotIn("generic", r["flags"])

    def test_anomalous_generic_search(self):
        p, a, b, N, _ = search(lambda p, a, b, N: N == p, self.rng, 200, 400)
        G = random_point(a, b, p, self.rng)
        r = analyze(p, a, b, G, p, 1)
        self.assertTrue(r["anomalous"])
        self.assertEqual(r["trace"], 1)

    def test_ordinary_embedding_degree_1(self):
        def pred(p, a, b, N):
            if N != p - 1:
                return None
            for h in (2, 4, 6, 8, 10, 12):
                if N % h == 0 and is_prime(N // h) and (N // h) ** 2 > 16 * p:
                    return h
            return None
        p, a, b, N, h = search(pred, self.rng, 2000, 6000)
        n = N // h
        G = point_of_order(n, h, a, b, p, self.rng)
        r = analyze(p, a, b, G, n, h)
        self.assertFalse(r["supersingular"])
        self.assertEqual(r["trace"], 2)
        self.assertEqual(r["embedding_degree"], 1)
        self.assertIn("low_embedding_degree", r["flags"])

    def test_small_cofactor_twist(self):
        def pred(p, a, b, N):
            Nt = 2 * p + 2 - N
            return is_prime(N) and any(Nt % c == 0 and is_prime(Nt // c) for c in (1, 2, 4))
        p, a, b, N, _ = search(pred, self.rng, 20000, 40000)
        G = random_point(a, b, p, self.rng)
        r = analyze(p, a, b, G, N, 1)
        self.assertIn("small_cofactor_twist", r["flags"])
        self.assertLessEqual(r["twist"]["cofactor"], 4)
        self.assertEqual(r["twist"]["order"], 2 * p + 2 - N)
        self.assertEqual(brute_order(*self._twist(a, b, p), p), r["twist"]["order"])

    def test_large_cofactor_twist(self):
        def pred(p, a, b, N):
            if not is_prime(N):
                return False
            primes, _ = factorize(2 * p + 2 - N)
            return max(primes) ** 2 < 2 * p
        p, a, b, N, _ = search(pred, self.rng, 20000, 40000)
        G = random_point(a, b, p, self.rng)
        r = analyze(p, a, b, G, N, 1)
        self.assertIn("large_cofactor_twist", r["flags"])
        self.assertLess(r["twist"]["rho_bits"], r["n_rho_bits"] - 3)

    def test_composite_n(self):
        p, a, b, N, _ = search(lambda p, a, b, N: not is_prime(N) and N % 4 != 0 and N > 100,
                               self.rng, 3000, 6000)
        G = random_point(a, b, p, self.rng)
        r = analyze(p, a, b, G, N, 1)
        self.assertTrue(r["valid"])
        self.assertIn("n_not_prime", r["flags"])
        self.assertIn("order_not_certified", r["flags"])
        self.assertEqual(r["largest_prime_factor"], max(factorize(N)[0]))
        self.assertEqual(r["embedding_degree_subgroup"], r["largest_prime_factor"])

    def test_generic_cofactor5_bruteforce(self):
        def pred(p, a, b, N):
            return N % 5 == 0 and is_prime(N // 5)
        p, a, b, N, _ = search(pred, self.rng, 20000, 40000)
        G = point_of_order(N // 5, 5, a, b, p, self.rng)
        r = analyze(p, a, b, G, N // 5, 5)
        self.assertIn("generic", r["flags"])
        self.assertFalse(r["anomalous"] or r["supersingular"])
        self.assertTrue(r["order_certificate"].startswith("rigorous"))

    def test_ordinary_j1728_cm_minus4(self):
        p, a, b, N, _ = search(lambda p, a, b, N: p % 4 == 1, self.rng, 20000, 40000)
        N = brute_order(a, 0, p)
        primes, _ = factorize(N)
        ell = max(primes)
        G = point_of_order(ell, N // ell, a, 0, p, self.rng)
        r = analyze(p, a, 0, G, ell, N // ell)
        self.assertIn("j_1728", r["flags"])
        self.assertFalse(r["supersingular"])
        self.assertEqual(r["cm"]["fundamental_discriminant"], -4)

    def test_rejects_bad_input(self):
        p, a, b = 10007, 3, 7
        N = brute_order(a, b, p)
        G = random_point(a, b, p, self.rng)
        self.assertFalse(analyze(p, -3, 2, (1, 0), 1, 1)["valid"])
        self.assertFalse(analyze(p, a, b, (G[0], G[1] + 1), N, 1)["valid"])
        self.assertFalse(analyze(p, a, b, G, N + 2, 1)["valid"])
        self.assertFalse(analyze(10008, a, b, G, N, 1)["valid"])
        r = analyze(p, a, b, G, N, 1)
        self.assertTrue(r["valid"])

    @staticmethod
    def _twist(a, b, p):
        d = next(d for d in range(2, p) if pow(d, (p - 1) // 2, p) == p - 1)
        return a * d * d % p, b * d * d * d % p


class StandIns(unittest.TestCase):
    def test_standins_certified(self):
        with open(os.path.join(HERE, "standins.json")) as fh:
            curves = json.load(fh)["curves"]
        self.assertEqual(len(curves), 6)
        for c in curves:
            r = analyze(c["p"], c["a"], c["b"], tuple(c["G"]), c["n"], c["h"])
            self.assertTrue(r["valid"], c["id"])
            self.assertTrue(r["order_certificate"].startswith("rigorous"), c["id"])
            self.assertEqual(r["group_order"] % 5, 0)
            self.assertIn("generic", r["flags"], c["id"])


if __name__ == "__main__":
    unittest.main()
