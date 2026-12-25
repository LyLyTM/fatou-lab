import cmath
import math
import unittest
from fractions import Fraction

from fatou.core import (C, F, F_quad, balanced, c_interval, c_scan, classify,
                        critical_points, f, fixed_points, g, grid_census,
                        iterate_exact, real_fate_f, real_fate_g,
                        reciprocal_increments, sensitivity_scan, tau_scan,
                        trajectory_ratio)


class TestRealExact(unittest.TestCase):
    def test_f_basin(self):
        self.assertEqual(real_fate_f(Fraction(-1, 2)), "to-zero")
        self.assertEqual(real_fate_f(Fraction(-1)), "fixed-1")
        self.assertEqual(real_fate_f(Fraction(0)), "zero")
        self.assertEqual(real_fate_f(Fraction(1, 10)), "escape")
        self.assertEqual(real_fate_f(Fraction(-3, 2)), "escape")

    def test_g_basin(self):
        self.assertEqual(real_fate_g(Fraction(1, 2)), "to-zero")
        self.assertEqual(real_fate_g(Fraction(1)), "fixed-1")
        self.assertEqual(real_fate_g(Fraction(-1, 10)), "escape")
        self.assertEqual(real_fate_g(Fraction(3, 2)), "escape")

    def test_conjugacy_exact(self):
        for k in range(-10, 11):
            w = Fraction(k, 7)
            self.assertEqual(g(w), -f(-w))

    def test_f_monotone_increase_on_basin(self):
        orbit = iterate_exact(f, Fraction(-9, 10), 8)
        self.assertTrue(all(orbit[i] < orbit[i + 1] < 0 for i in range(8)))

    def test_g_monotone_decrease_on_basin(self):
        orbit = iterate_exact(g, Fraction(9, 10), 8)
        self.assertTrue(all(orbit[i] > orbit[i + 1] > 0 for i in range(8)))

    def test_escape_exact(self):
        orbit = iterate_exact(f, Fraction(1, 2), 6)
        self.assertGreater(orbit[-1], 100)
        orbit = iterate_exact(g, Fraction(-1, 2), 6)
        self.assertLess(orbit[-1], -100)

    def test_parabolic_rate(self):
        incs = reciprocal_increments(Fraction(-1, 2), 10)
        self.assertTrue(all(Fraction(1, 2) < d < 1 for d in incs))
        self.assertTrue(all(incs[i] < incs[i + 1] for i in range(len(incs) - 1)))
        self.assertGreater(float(incs[-1]), 0.98)

    def test_w_rate(self):
        w = 0.5
        for _ in range(2000):
            w = g(w)
        self.assertAlmostEqual(2000 * w, 1.0, delta=0.01)


class TestCoupled(unittest.TestCase):
    def test_coupled_real_always_escapes(self):
        for iw in range(1, 100, 7):
            for iz in range(-99, 0, 7):
                kind, _, _, _ = classify(iz / 100, iw / 100, steps=2000)
                self.assertEqual(kind, "esc", (iz, iw))

    def test_two_branches_converge(self):
        for sign, kind_expected in ((+1, "pos"), (-1, "neg")):
            kind, _, z, w = classify(balanced(0.001, sign), 0.001, steps=5000)
            self.assertEqual(kind, kind_expected)
            self.assertLess(abs(z), 0.03)
            self.assertLess(abs(w), 0.001)

    def test_ratio_tracks_one(self):
        rows = trajectory_ratio(balanced(0.001, +1), 0.001, [1000, 20000])
        for _, nw, ratio in rows:
            self.assertAlmostEqual(nw, 1.0, delta=0.55)  # n*w_n -> 1 nhưng hằng số chờ 1/w0=1000
            self.assertLess(abs(abs(ratio) - 1), 0.05)

    def test_conjugate_symmetry(self):
        za, wa = balanced(0.01 + 0.003j, +1), 0.01 + 0.003j
        zb, wb = za.conjugate(), wa.conjugate()
        for _ in range(30):
            za, wa = F(za, wa)
            zb, wb = F(zb, wb)
        self.assertAlmostEqual(zb, za.conjugate(), places=12)
        self.assertAlmostEqual(wb, wa.conjugate(), places=12)

    def test_grid_symmetry(self):
        counts = grid_census(0.01, 0.5, 41, steps=1200)
        self.assertEqual(counts["pos"], counts["neg"])
        self.assertGreater(counts["pos"], 0)
        self.assertGreater(counts["esc"], 0)

    def test_sensitivity(self):
        rows = dict((a, kind) for a, kind, _ in sensitivity_scan([0.49, 0.5]))
        self.assertEqual(rows[0.49], "pos")
        self.assertEqual(rows[0.5], "esc")

    def test_tau_phase(self):
        rows = {tau: kind for tau, kind, _, _ in tau_scan([-50, 0, 30, 60])}
        self.assertEqual(rows[-50], "pos")
        self.assertEqual(rows[0], "pos")
        self.assertEqual(rows[30], "esc")
        self.assertEqual(rows[60], "neg")

    def test_c_ablation(self):
        rows = {round(c, 4): kind for c, kind, _, _ in c_scan([1, C, 9])}
        self.assertEqual(rows[1], "pos")
        self.assertEqual(rows[round(C, 4)], "pos")
        self.assertEqual(rows[9], "esc")

    def test_negative_c_real_branch(self):
        kind, _, z, _ = classify(-math.sqrt(C * 0.01), 0.01, steps=3000, c=-C)
        self.assertEqual(kind, "real")
        self.assertLess(abs(z), 0.05)

    def test_zero_c_decouples(self):
        kind, _, z, _ = classify(-0.5, 0.1, steps=3000, c=0.0)
        self.assertEqual(kind, "real")
        self.assertLess(abs(z), 0.01)

    def test_quad_ablation_branches(self):
        for sign, expected in ((+1, "pos"), (-1, "neg")):
            kind, _, _, _ = classify(balanced(0.0001, sign), 0.0001,
                                     steps=3000, map_fn=F_quad)
            self.assertEqual(kind, expected)


class TestStructure(unittest.TestCase):
    def test_fixed_points(self):
        pts = fixed_points()
        self.assertEqual(len(pts), 5)
        for z, w in pts:
            z2, w2 = F(z, w)
            self.assertLess(abs(z2 - z) + abs(w2 - w), 1e-12)

    def test_critical_points(self):
        zc, wc = critical_points()
        for z in zc:
            self.assertLess(abs(1 + 2 * z + 3 * z * z), 1e-12)
        for w in wc:
            self.assertLess(abs(1 - 2 * w + 3 * w * w), 1e-12)

    def test_c_interval(self):
        lo, hi = c_interval()
        self.assertLess(float(lo), C)
        self.assertLess(C, float(hi))
        self.assertAlmostEqual(math.sqrt(C), math.pi / 2, places=15)

    def test_balanced_cancels(self):
        w0 = 0.01 + 0.003j
        z0 = balanced(w0, +1)
        self.assertLess(abs(z0 * z0 + C * w0), 1e-15)


if __name__ == "__main__":
    unittest.main()
