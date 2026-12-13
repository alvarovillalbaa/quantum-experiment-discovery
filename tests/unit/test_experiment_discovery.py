import math
import unittest

import discovery


class DesignTests(unittest.TestCase):
    def test_pair_budgets_and_null(self):
        for kind in ("product", "product_bell", "singlet"):
            p = discovery.distribution(kind, 0.2, 0, 0.75, math.pi / 4)
            self.assertAlmostEqual(sum(p), 1)
            self.assertEqual(p[-1], 1 - 0.75**2)
            bits, risk = discovery.metrics(p, p)
            self.assertEqual(bits, 0)
            self.assertAlmostEqual(risk, 0.5)

    def test_diagonal_and_singlet_equal_one_pair_risk(self):
        for efficiency in (0, 0.25, 1):
            for kind in ("product", "singlet", "product_bell"):
                p, q = (discovery.distribution(kind, 0.19, c, efficiency, math.pi / 4)
                        for c in (0.0, 0.83))
                bits, risk = discovery.metrics(p, q)
                self.assertAlmostEqual(risk, 0.5 - efficiency**2 * 0.83 * math.sin(0.38)**2 / 4)
                self.assertTrue(0 <= bits <= 0.5)

    def test_single_pair_zero_contrast(self):
        p, q = (discovery.distribution("product", 0.25, r, 1, 0) for r in (0, 0.75))
        self.assertEqual(p, q)

    def test_optimal_product(self):
        report = discovery.run(23)
        self.assertEqual(len(report["grid"]), 36)
        self.assertAlmostEqual(report["best_product"]["angle_rad"], math.pi / 4)
        self.assertEqual(report["best_product"]["lag"], 1)
