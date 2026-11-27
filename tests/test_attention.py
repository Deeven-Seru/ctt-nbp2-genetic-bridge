import unittest
from pathlib import Path

import numpy as np

from cttnbp2.attention import (
    FEATURES,
    EvidenceAttention,
    attention_matrix,
    build_evidence_tensor,
    mask_and_predict,
    train_transfer_model,
)

DATA = Path(__file__).resolve().parents[1] / "data"


class TestEvidenceTensor(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tensor = build_evidence_tensor(DATA)

    def test_shapes(self):
        self.assertEqual(self.tensor.values.shape[1], 18)
        self.assertEqual(self.tensor.values.shape[2], len(FEATURES))
        self.assertEqual(self.tensor.observed.shape, (len(self.tensor.genes), 18))

    def test_panel_genetic_fallback(self):
        # Panel deposits store genetic scores under a top-level key.
        d = self.tensor.diseases.index("schizophrenia")
        g = self.tensor.feature_index["genetic_association"]
        row = self.tensor.gene_index["DRD2"]
        self.assertGreater(self.tensor.values[row, d, g], 0.5)

    def test_forward_and_mask_shapes(self):
        t = self.tensor
        rows = np.array([t.gene_index["CTTNBP2"], t.gene_index["DRD2"]])
        model = EvidenceAttention(n_diseases=18, n_features=len(FEATURES))
        masked = np.zeros((2, 18), dtype=bool)
        masked[:, 0] = True
        import torch

        out = model(torch.from_numpy(t.values[rows]), torch.from_numpy(masked))
        self.assertEqual(tuple(out.shape), (2, 18, len(FEATURES)))
        pred = mask_and_predict(model, t, rows, "type 2 diabetes mellitus")
        self.assertEqual(pred.shape, (2, len(FEATURES)))
        self.assertEqual(attention_matrix(model, t, "CTTNBP2").shape, (18, 18))

    def test_transfer_training_runs(self):
        rows = np.random.default_rng(0).choice(len(self.tensor.genes), 64, replace=False)
        model, losses = train_transfer_model(
            self.tensor, rows, epochs=1, batch_size=32, d_model=16, seed=1
        )
        self.assertEqual(len(losses), 2)
        self.assertTrue(all(np.isfinite(losses)))


if __name__ == "__main__":
    unittest.main()
