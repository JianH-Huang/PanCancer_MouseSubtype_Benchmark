"""Unit tests verifying exact permutation floors, wild bootstrap calibration,
and sex-balance guardrails for PanCancer_MouseSubtype_Benchmark."""
import math
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from python.within_study_contrast import (
    bias_adjusted_squared_rms,
    check_sex_balance,
    equal_amplitude_wild_bootstrap,
    exact_permutation_floor,
    within_study_contrast,
)


class TestStatisticalCore(unittest.TestCase):
    def test_exact_permutation_floors(self):
        # Balanced exhaustive: observed + mirror -> 2 / C(2n, n)
        self.assertAlmostEqual(exact_permutation_floor(3, 3), 2 / 20)
        self.assertAlmostEqual(exact_permutation_floor(4, 4), 2 / 70)
        self.assertAlmostEqual(exact_permutation_floor(5, 5), 2 / 252)
        # Unbalanced exhaustive: no mirror complement -> 1 / C(n1+n2, n1)
        self.assertAlmostEqual(exact_permutation_floor(3, 4), 1 / 35)
        self.assertAlmostEqual(exact_permutation_floor(4, 5), 1 / 126)
        self.assertAlmostEqual(exact_permutation_floor(9, 5), 1 / math.comb(14, 5))
        # Monte Carlo fallback (> 5000): Phipson & Smyth 1 / (B + 1)
        self.assertAlmostEqual(exact_permutation_floor(10, 10, max_exhaustive=5000, n_mc=2000), 1 / 2001)

    def test_exhaustive_contrast_no_double_counting(self):
        # Strong separation on 3v4 must achieve exact p = 1/35 = 0.02857 < 0.05
        rng = np.random.default_rng(7)
        expr = rng.normal(0, 0.1, size=(50, 7))
        expr[:10, :3] += 5.0  # clear signal in signature 0
        sigs = [np.arange(0, 10), np.arange(10, 20)]
        res = within_study_contrast(expr, sigs, idx_plus=[0, 1, 2], idx_minus=[3, 4, 5, 6])
        self.assertTrue(res["exhaustive"])
        self.assertEqual(res["n_splits"], 35)
        self.assertAlmostEqual(res["p_floor"], 1 / 35)
        self.assertAlmostEqual(res["p_sig"][0], 1 / 35)
        self.assertAlmostEqual(res["p_amp"], 1 / 35)

    def test_chen_qin_bias_correction_unbiased(self):
        rng = np.random.default_rng(2026)
        # Under pure noise (true effect = 0), mean bias-adjusted squared RMS should be ~0
        vals = []
        for _ in range(400):
            g1 = rng.normal(0, 1.0, size=(5, 10))
            g2 = rng.normal(0, 1.0, size=(5, 10))
            _, _, _, adj = bias_adjusted_squared_rms(g1, g2)
            vals.append(adj)
        self.assertLess(abs(np.mean(vals)), 0.04)

    def test_wild_bootstrap_detects_clear_amplitude_difference(self):
        rng = np.random.default_rng(99)
        a_plus = rng.normal(3.0, 0.25, size=(4, 8))
        a_minus = rng.normal(0.0, 0.25, size=(4, 8))
        b_plus = rng.normal(0.0, 0.25, size=(4, 8))
        b_minus = rng.normal(0.0, 0.25, size=(4, 8))
        wb = equal_amplitude_wild_bootstrap(a_plus, a_minus, b_plus, b_minus)
        self.assertTrue(wb["exhaustive"])
        self.assertEqual(wb["n_patterns"], 2 ** 16)
        self.assertLess(wb["scenarios"]["restricted_fit"]["p_two_sided"], 0.01)

    def test_sex_balance_guardrail(self):
        ok = check_sex_balance(["male"] * 5, ["male"] * 4)
        self.assertEqual(ok["status"], "same_sex")
        self.assertTrue(ok["testable"])

        restr = check_sex_balance(["male"] * 6, ["male"] * 7 + ["female"] * 7)
        self.assertEqual(restr["status"], "restricted_to_male")
        self.assertEqual(sum(restr["keep_minus"]), 7)

        bad = check_sex_balance(["male"] * 5, ["male"] * 2 + ["female"] * 6)
        self.assertEqual(bad["status"], "confounded_unmatchable")
        self.assertFalse(bad["testable"])


if __name__ == "__main__":
    unittest.main()
