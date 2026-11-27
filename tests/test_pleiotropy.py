import unittest
from pathlib import Path

import numpy as np

from cttnbp2.attention import build_evidence_tensor
from cttnbp2.pleiotropy import audit_pair, disease_scores, residualize

DATA = Path(__file__).resolve().parents[1] / "data"


class TestResidualize(unittest.TestCase):
    def test_removes_linear_dependence(self):
        rng = np.random.default_rng(0)
        x = np.concatenate([np.zeros(5), rng.uniform(0, 1, 200)])
        y = 3 + 2 * x
        r = residualize(y, x)
        self.assertLess(abs(float(np.mean(r))), 1e-9)
        np.testing.assert_allclose(r[x > 0], np.zeros(int((x > 0).sum())), atol=1e-9)

    def test_all_zero_covariate(self):
        y = np.arange(20, dtype=float)
        r = residualize(y, np.zeros(20))
        np.testing.assert_allclose(r, y - y.mean())


class TestPairAudit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tensor = build_evidence_tensor(DATA)

    def test_disease_scores_shapes(self):
        for debias in (False, True):
            s = disease_scores(self.tensor, "type 2 diabetes mellitus", debias)
            self.assertEqual(s.shape, (len(self.tensor.genes),))

    def test_audit_pair_reproducible(self):
        t = self.tensor
        a = audit_pair(
            t, "type 2 diabetes mellitus", "major depressive disorder",
            "CTTNBP2", debias=True, n_permutations=50, seed=3,
        )
        b = audit_pair(
            t, "type 2 diabetes mellitus", "major depressive disorder",
            "CTTNBP2", debias=True, n_permutations=50, seed=3,
        )
        self.assertEqual(a.gene_rank, b.gene_rank)
        self.assertEqual(a.empirical_p, b.empirical_p)
        self.assertGreaterEqual(a.gene_rank, 1)
        self.assertLessEqual(a.gene_rank, a.n_genes)


if __name__ == "__main__":
    unittest.main()
