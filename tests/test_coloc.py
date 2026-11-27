"""Regression tests for the canonical colocalization engine."""

from __future__ import annotations

import unittest

import numpy as np
import pandas as pd

from cttnbp2.coloc import ColocResult, abf, coloc_abf, prepare, prior_sensitivity


def _simulate(shared: bool, seed: int = 42) -> tuple[pd.DataFrame, pd.DataFrame]:
    rng = np.random.default_rng(seed)
    n, se = 300, 0.02
    beta1 = np.zeros(n)
    beta2 = np.zeros(n)
    i, j = 150, (150 if shared else 170)
    beta1[i] = rng.normal(0.35, se)
    beta2[j] = rng.normal(0.35, se)
    rsids = [f"rs{k}" for k in range(n)]
    d1 = pd.DataFrame({"rsid": rsids, "beta": beta1, "se": se}).set_index("rsid")
    d2 = pd.DataFrame({"rsid": rsids, "beta": beta2, "se": se}).set_index("rsid")
    return d1, d2


class TestColoc(unittest.TestCase):
    def test_prepare_derives_se_from_p(self) -> None:
        df = pd.DataFrame({"rs": ["rs1", "rs2"], "b": [0.20, -0.10], "p": [1e-4, 0.30]})
        out = prepare(df, "rs", "b", p_col="p")
        self.assertEqual(list(out.index), ["rs1", "rs2"])
        self.assertTrue((out["se"] > 0).all())
        self.assertAlmostEqual(out.loc["rs1", "beta"], 0.20)

    def test_abf_is_canonical(self) -> None:
        beta, se, V = 0.3, 0.05, 0.15
        expected = np.sqrt(se**2 / (V + se**2)) * np.exp(
            V * beta**2 / (2 * se**2 * (V + se**2))
        )
        self.assertAlmostEqual(float(abf(beta, se, V)), float(expected), places=6)

    def test_shared_causal_variant_detected(self) -> None:
        result = coloc_abf(*_simulate(shared=True))
        self.assertIsInstance(result, ColocResult)
        self.assertGreater(result.pph4, 0.8)
        self.assertEqual(result.verdict(), "COLOCALIZED")

    def test_distinct_causal_variants_detected(self) -> None:
        result = coloc_abf(*_simulate(shared=False))
        self.assertGreater(result.pph3, 0.8)
        self.assertLess(result.pph4, 0.8)
        self.assertEqual(result.verdict(), "NOT colocalized")

    def test_posteriors_sum_to_one(self) -> None:
        result = coloc_abf(*_simulate(shared=False))
        self.assertAlmostEqual(sum(result.posteriors.values()), 1.0, places=10)

    def test_prior_sensitivity_returns_grid(self) -> None:
        d1, d2 = _simulate(shared=True)
        sens = prior_sensitivity(d1, d2, variances=(0.05, 0.15, 0.30))
        self.assertEqual(tuple(sens), (0.05, 0.15, 0.30))
        self.assertTrue(all(0 <= value <= 1 for value in sens.values()))


if __name__ == "__main__":
    unittest.main()
