"""Comprehensive unit tests for Cantor-Zassenhaus root finding and Semaev S_3 / S_4 lifting.

Covers 6 primes spanning 16 to 32 bits (both p == 1 mod 4 and p == 3 mod 4):
  - 16-bit: 65521       (2^16 - 15)
  - 20-bit: 1048573     (2^20 - 3)
  - 24-bit: 16777213    (2^24 - 3)
  - 28-bit: 268435399   (2^28 - 57)
  - 30-bit: 1073741789  (2^30 - 35)
  - 32-bit: 4294967291  (2^32 - 5)
"""

from __future__ import annotations

import itertools
import random
import unittest

from semaev_cz import (
    EllipticCurveFp,
    cantor_zassenhaus_roots,
    cantor_zassenhaus_roots_with_mult,
    expected_signed_sum_xs,
    is_prime,
    lift_and_verify_zero_sum,
    make_random_curve,
    poly_divmod,
    poly_eval,
    poly_from_roots,
    poly_gcd,
    poly_mul,
    poly_pow_linear_mod,
    poly_trim,
    quadratic_roots_mod_p,
    semaev_s2_poly,
    semaev_s3_eval,
    semaev_s3_poly,
    semaev_s4_eval_sylvester,
    semaev_s4_poly,
    solve_s3_roots,
    solve_s4_roots,
    tonelli_shanks,
)

TEST_PRIMES = [
    (16, 65521),
    (20, 1048573),
    (24, 16777213),
    (28, 268435399),
    (30, 1073741789),
    (32, 4294967291),
]


class TestFieldAndPolyArithmetic(unittest.TestCase):
    def test_primes_and_tonelli_shanks(self) -> None:
        rng = random.Random(1001)
        for bits, p in TEST_PRIMES:
            self.assertEqual(p.bit_length(), bits)
            self.assertTrue(is_prime(p))
            self.assertEqual(tonelli_shanks(0, p), 0)
            for _ in range(40):
                x = rng.randrange(1, p)
                sq = (x * x) % p
                r = tonelli_shanks(sq, p)
                self.assertIsNotNone(r)
                assert r is not None
                self.assertEqual((r * r) % p, sq)
                self.assertIn(r, (x, p - x))
            # Check non-residues return None
            nr_checked = 0
            while nr_checked < 15:
                v = rng.randrange(1, p)
                if pow(v, (p - 1) >> 1, p) == p - 1:
                    self.assertIsNone(tonelli_shanks(v, p))
                    nr_checked += 1

    def test_polynomial_identities_and_powmod(self) -> None:
        rng = random.Random(1002)
        for _, p in TEST_PRIMES:
            for deg_a, deg_b in [(5, 3), (8, 4), (4, 6)]:
                a = [rng.randrange(p) for _ in range(deg_a)] + [rng.randrange(1, p)]
                b = [rng.randrange(p) for _ in range(deg_b)] + [rng.randrange(1, p)]
                q, r = poly_divmod(a, b, p)
                reconstructed = poly_trim(
                    [
                        ((poly_mul(q, b, p)[i] if i < len(poly_mul(q, b, p)) else 0)
                         + (r[i] if i < len(r) else 0)) % p
                        for i in range(max(len(poly_mul(q, b, p)), len(r)))
                    ],
                    p,
                )
                self.assertEqual(reconstructed, a)
                self.assertLess(len(r), len(b))

            # Cross-check poly_pow_linear_mod against naive exponentiation for small exponent
            mod_p = poly_from_roots([rng.randrange(p) for _ in range(4)], p)
            shift = rng.randrange(p)
            exp = 37
            fast = poly_pow_linear_mod(shift, exp, mod_p, p)
            slow = [1]
            lin = [shift, 1]
            for _ in range(exp):
                _, slow = poly_divmod(poly_mul(slow, lin, p), mod_p, p)
            self.assertEqual(fast, slow)

            # Check gcd captures common factor
            common = poly_from_roots([rng.randrange(p) for _ in range(2)], p)
            f1 = poly_mul(common, poly_from_roots([rng.randrange(p) for _ in range(3)], p), p)
            f2 = poly_mul(common, poly_from_roots([rng.randrange(p) for _ in range(2)], p), p)
            g = poly_gcd(f1, f2, p)
            _, rem = poly_divmod(g, common, p)
            self.assertEqual(rem, [])


class TestCantorZassenhaus(unittest.TestCase):
    def test_synthetic_split_and_mixed_polynomials(self) -> None:
        rng = random.Random(2001)
        for _, p in TEST_PRIMES:
            # 1. Purely split polynomials of degrees 1, 2, 4, 8, 12 (including 0 and p-1)
            for deg in (1, 2, 4, 8, 12):
                roots_set = set()
                if deg >= 2:
                    roots_set.add(0)
                    roots_set.add(p - 1)
                while len(roots_set) < deg:
                    roots_set.add(rng.randrange(p))
                expected = sorted(roots_set)
                f = poly_from_roots(expected, p)
                # Multiply by random nonzero scalar to test non-monic input
                scale = rng.randrange(1, p)
                f_scaled = [(c * scale) % p for c in f]
                got = cantor_zassenhaus_roots(f_scaled, p, rng=rng)
                self.assertEqual(got, expected)

            # 2. Repeated roots + multiplicities
            r1, r2, r3 = sorted({rng.randrange(p), rng.randrange(p), rng.randrange(p)})[:3] if p > 10 else (1, 2, 3)
            while len({r1, r2, r3}) < 3:
                r1, r2, r3 = rng.randrange(p), rng.randrange(p), rng.randrange(p)
            expected_mult = sorted([(r1, 1), (r2, 2), (r3, 3)])
            f_rep = poly_from_roots([r1, r2, r2, r3, r3, r3], p)
            self.assertEqual(cantor_zassenhaus_roots_with_mult(f_rep, p, rng=rng), expected_mult)

            # 3. Irreducible quadratic X^2 - nr (no roots in F_p)
            nr = 2
            while pow(nr, (p - 1) >> 1, p) != p - 1:
                nr += 1
            irred = [(-nr) % p, 0, 1]
            self.assertEqual(cantor_zassenhaus_roots(irred, p, rng=rng), [])

            # 4. Mixed product: (X - r1)(X - r2)(X^2 - nr)
            f_mixed = poly_mul(poly_from_roots([r1, r2], p), irred, p)
            self.assertEqual(cantor_zassenhaus_roots(f_mixed, p, rng=rng), sorted([r1, r2]))

            # 5. Constant and zero polynomials
            self.assertEqual(cantor_zassenhaus_roots([7 % p], p, rng=rng), [])
            with self.assertRaises(ValueError):
                cantor_zassenhaus_roots([], p, rng=rng)


class TestSemaevFormulasAndSymmetry(unittest.TestCase):
    def test_s3_symmetry_and_s4_sylvester_crosscheck(self) -> None:
        rng = random.Random(3001)
        for _, p in TEST_PRIMES:
            curve = make_random_curve(p, rng)
            # S_2 sanity
            x0 = rng.randrange(p)
            self.assertEqual(cantor_zassenhaus_roots(semaev_s2_poly(x0, p), p, rng=rng), [x0])

            # S_3 symmetry across all 6 permutations
            xs3 = [rng.randrange(p) for _ in range(3)]
            val3 = semaev_s3_eval(xs3[0], xs3[1], xs3[2], curve.a, curve.b, p)
            for perm in itertools.permutations(xs3):
                self.assertEqual(
                    semaev_s3_eval(perm[0], perm[1], perm[2], curve.a, curve.b, p),
                    val3,
                )
            # S_3 univariate matches direct eval
            p3 = semaev_s3_poly(xs3[0], xs3[1], curve.a, curve.b, p)
            self.assertEqual(poly_eval(p3, xs3[2], p), val3)

            # S_4 univariate matches 4x4 Sylvester determinant across 20 random tuples
            for _ in range(20):
                x1, x2, x3, x4 = [rng.randrange(p) for _ in range(4)]
                p4 = semaev_s4_poly(x1, x2, x3, curve.a, curve.b, p)
                fast_val = poly_eval(p4, x4, p)
                syl_val = semaev_s4_eval_sylvester(x1, x2, x3, x4, curve.a, curve.b, p)
                self.assertEqual(fast_val, syl_val)

            # S_4 full S_4 permutation symmetry (all 24 permutations)
            xs4 = [rng.randrange(p) for _ in range(4)]
            ref4 = poly_eval(semaev_s4_poly(xs4[0], xs4[1], xs4[2], curve.a, curve.b, p), xs4[3], p)
            for perm in itertools.permutations(xs4):
                v = poly_eval(semaev_s4_poly(perm[0], perm[1], perm[2], curve.a, curve.b, p), perm[3], p)
                self.assertEqual(v, ref4)


class TestSemaevRootFindingAndLifting(unittest.TestCase):
    def test_s3_and_s4_lifting_across_all_five_primes(self) -> None:
        rng = random.Random(4001)
        for _, p in TEST_PRIMES:
            for _ in range(2):  # 2 independent curves per prime
                curve = make_random_curve(p, rng)

                # --- S_3 tests: 20 random curve-point pairs ---
                for _ in range(20):
                    P1 = curve.random_point(rng)
                    P2 = curve.random_point(rng)
                    poly3, roots3 = solve_s3_roots(curve, P1[0], P2[0], rng=rng)
                    # Cross-check CZ against quadratic formula
                    self.assertEqual(roots3, quadratic_roots_mod_p(poly3, p))
                    # Exact equality with signed-sum x-coordinates
                    self.assertEqual(roots3, expected_signed_sum_xs(curve, [P1, P2]))
                    # Every root must evaluate to 0 and lift to a zero-sum tuple on E(F_p)
                    for r in roots3:
                        self.assertEqual(poly_eval(poly3, r, p), 0)
                        witness = lift_and_verify_zero_sum(curve, [P1[0], P2[0]], r)
                        self.assertIsNotNone(witness)
                        assert witness is not None
                        self.assertIsNone(curve.sum_points(witness))

                # --- S_4 tests: 15 random curve-point triples ---
                for _ in range(15):
                    P1 = curve.random_point(rng)
                    P2 = curve.random_point(rng)
                    P3 = curve.random_point(rng)
                    poly4, roots4 = solve_s4_roots(curve, P1[0], P2[0], P3[0], rng=rng)
                    self.assertEqual(roots4, expected_signed_sum_xs(curve, [P1, P2, P3]))
                    for r in roots4:
                        self.assertEqual(poly_eval(poly4, r, p), 0)
                        witness = lift_and_verify_zero_sum(curve, [P1[0], P2[0], P3[0]], r)
                        self.assertIsNotNone(witness)
                        assert witness is not None
                        self.assertIsNone(curve.sum_points(witness))

    def test_degenerate_and_special_tuples(self) -> None:
        rng = random.Random(5001)
        for _, p in TEST_PRIMES:
            # Pick a curve with a known 2-torsion point: y^2 = x^3 + a*x (root x=0 -> (0,0))
            a = rng.randrange(1, p)
            curve = EllipticCurveFp(p, a, 0)
            T2 = (0, 0)  # 2-torsion point: 2*T2 = O

            # Sample non-2-torsion points
            P = curve.random_point(rng)
            while P[1] == 0:
                P = curve.random_point(rng)
            Q = curve.random_point(rng)
            while Q[1] == 0 or Q[0] == P[0]:
                Q = curve.random_point(rng)

            # 1. S_3 doubling: x1 == x2 -> degree drops to 1, root is x(2P)
            poly_dbl, roots_dbl = solve_s3_roots(curve, P[0], P[0], rng=rng)
            two_P = curve.double(P)
            assert two_P is not None
            self.assertEqual(len(poly_dbl) - 1, 1)
            self.assertEqual(roots_dbl, [two_P[0]])
            w = lift_and_verify_zero_sum(curve, [P[0], P[0]], two_P[0])
            self.assertIsNotNone(w)
            assert w is not None
            self.assertIsNone(curve.sum_points(w))

            # 2. S_3 doubling of 2-torsion point: nonzero constant, 0 affine roots
            poly_t2, roots_t2 = solve_s3_roots(curve, T2[0], T2[0], rng=rng)
            self.assertEqual(len(poly_t2) - 1, 0)
            self.assertEqual(roots_t2, [])

            # 3. S_4 with x1 == x2: double root at Q[0] plus x(2P +/- Q)
            poly_s4_dbl = semaev_s4_poly(P[0], P[0], Q[0], curve.a, curve.b, p)
            roots_mult = cantor_zassenhaus_roots_with_mult(poly_s4_dbl, p, rng=rng)
            mult_map = dict(roots_mult)
            self.assertGreaterEqual(mult_map.get(Q[0], 0), 2)
            self.assertEqual(sorted(mult_map.keys()), expected_signed_sum_xs(curve, [P, P, Q]))

            # 4. S_4 with 2-torsion pair (T2, T2, Q): quadruple root at Q[0]
            poly_s4_t2 = semaev_s4_poly(T2[0], T2[0], Q[0], curve.a, curve.b, p)
            self.assertEqual(cantor_zassenhaus_roots_with_mult(poly_s4_t2, p, rng=rng), [(Q[0], 4)])

            # 5. S_4 with x1 == x2 == x3 (tripling): roots are x(P) and x(3P)
            three_P = curve.mul(3, P)
            poly_s4_trp, roots_s4_trp = solve_s4_roots(curve, P[0], P[0], P[0], rng=rng)
            exp_trp = sorted({P[0]} | ({three_P[0]} if three_P is not None else set()))
            self.assertEqual(roots_s4_trp, exp_trp)
            for r in roots_s4_trp:
                self.assertIsNotNone(lift_and_verify_zero_sum(curve, [P[0], P[0], P[0]], r))

            # 6. S_4 with collinear triple P + Q + R = O: degree drops from 4 to 3 (one root at O)
            R = curve.neg(curve.add(P, Q))
            assert R is not None
            poly_col, roots_col = solve_s4_roots(curve, P[0], Q[0], R[0], rng=rng)
            self.assertLessEqual(len(poly_col) - 1, 3)
            self.assertEqual(roots_col, expected_signed_sum_xs(curve, [P, Q, R]))
            for r in roots_col:
                w = lift_and_verify_zero_sum(curve, [P[0], Q[0], R[0]], r)
                self.assertIsNotNone(w)

    def test_twist_roots_mixed_inputs_and_negative_control(self) -> None:
        rng = random.Random(6001)
        for _, p in TEST_PRIMES:
            curve = make_random_curve(p, rng)
            twist, d = curve.quadratic_twist()

            # 1. Mixed (E, E^d) in S_3: quadratic is irreducible over F_p (0 roots)
            P = curve.random_point(rng)
            while P[1] == 0:
                P = curve.random_point(rng)
            xt = curve.random_twist_x(rng)
            _, roots_mix = solve_s3_roots(curve, P[0], xt, rng=rng)
            self.assertEqual(roots_mix, [])

            # 2. Pure twist inputs (E^d, E^d) in S_3: roots exist in F_p and lift on E^d!
            xt1 = curve.random_twist_x(rng)
            xt2 = curve.random_twist_x(rng)
            while xt2 == xt1:
                xt2 = curve.random_twist_x(rng)
            _, roots_tw = solve_s3_roots(curve, xt1, xt2, rng=rng)
            self.assertGreaterEqual(len(roots_tw), 1)
            for rx in roots_tw:
                # Under x -> d*x, point lifts on twist E^d: Y^2 = X^3 + a*d^2*X + b*d^3
                w_tw = lift_and_verify_zero_sum(
                    twist,
                    [(d * xt1) % p, (d * xt2) % p],
                    (d * rx) % p,
                )
                self.assertIsNotNone(w_tw)
                assert w_tw is not None
                self.assertIsNone(twist.sum_points(w_tw))

            # 2b. Pure twist triple (E^d, E^d, E^d) in S_4: all roots lift on E^d
            xt3 = curve.random_twist_x(rng)
            while xt3 in (xt1, xt2):
                xt3 = curve.random_twist_x(rng)
            _, roots_tw4 = solve_s4_roots(curve, xt1, xt2, xt3, rng=rng)
            self.assertGreaterEqual(len(roots_tw4), 1)
            for rx in roots_tw4:
                w_tw4 = lift_and_verify_zero_sum(
                    twist,
                    [(d * xt1) % p, (d * xt2) % p, (d * xt3) % p],
                    (d * rx) % p,
                )
                self.assertIsNotNone(w_tw4)
                assert w_tw4 is not None
                self.assertIsNone(twist.sum_points(w_tw4))

            # 3. Negative control: non-root x_bad fails S_4 evaluation and lifting
            P1 = curve.random_point(rng)
            P2 = curve.random_point(rng)
            P3 = curve.random_point(rng)
            poly4, roots4 = solve_s4_roots(curve, P1[0], P2[0], P3[0], rng=rng)
            root_set = set(roots4)
            bad_x = (roots4[0] + 1) % p if roots4 else 0
            while bad_x in root_set:
                bad_x = (bad_x + 1) % p
            self.assertNotEqual(poly_eval(poly4, bad_x, p), 0)
            self.assertIsNone(lift_and_verify_zero_sum(curve, [P1[0], P2[0], P3[0]], bad_x))


if __name__ == "__main__":
    unittest.main(verbosity=2)
