"""Check tracked outputs without downloading the cohort."""

from pathlib import Path
import unittest

import numpy as np
import pandas as pd
from PIL import Image
from pptx import Presentation

from src.features.enrichment import bh


class FinalArtifacts(unittest.TestCase):
    def test_held_out_model_results(self):
        models = Path("reports/modeling")
        scores = pd.read_csv(models / "model_comparison.csv", index_col="model")
        result = scores.loc["expression_logistic"]
        self.assertAlmostEqual(result.accuracy_mean, 0.9294709677419354)
        self.assertAlmostEqual(result.macro_f1_mean, 0.9279356816118346)
        self.assertAlmostEqual(result.macro_ovr_auc_mean, 0.9861056441860736)
        oof = pd.read_csv(models / "oof_predictions.csv")
        self.assertFalse(oof.duplicated(["sample_id", "model"]).any())
        self.assertTrue(oof.groupby("model").size().eq(624).all())
        self.assertTrue(oof.groupby("sample_id").fold.nunique().eq(1).all())
        np.testing.assert_allclose(oof.filter(regex=r"^probability_").sum(axis=1), 1, atol=1e-6)

    def test_gene_ranks_and_enrichment(self):
        final = Path("reports/final")
        for mode in ("held_out", "final"):
            for label, count in [("overall", 30), ("AD", 20), ("HD", 20), ("Control", 20)]:
                table = pd.read_csv(final / "shap" / f"{mode}_{label}.csv")
                self.assertEqual(len(table), count)
                self.assertTrue(table.entrez_id.is_unique and table.entrez_id.notna().all())
                self.assertTrue(table.mean_abs_shap.is_monotonic_decreasing)
        terms = pd.read_csv(final / "enrichment/terms_Control.csv")
        np.testing.assert_allclose(bh(terms.p_value), terms.q_value, atol=1e-8)
        self.assertTrue(terms.background_size.eq(19031).all())
        self.assertEqual(set(terms.library), {"GO BP", "GO MF", "GO CC", "KEGG"})
        np.testing.assert_allclose(bh([0.01, 0.04, 0.03, 1]), [0.04, 0.0533333333, 0.0533333333, 1])

    def test_poster_dimensions(self):
        folder = Path("reports/final/poster")
        poster = Presentation(folder / "BDAA_GSE33000.pptx")
        self.assertEqual(len(poster.slides), 1)
        self.assertEqual((poster.slide_width.inches, poster.slide_height.inches), (48, 36))
        with Image.open(folder / "BDAA_GSE33000.png") as preview:
            self.assertEqual(preview.size, (4800, 3600))
            preview.verify()
        self.assertTrue((folder / "BDAA_GSE33000.pdf").read_bytes().startswith(b"%PDF"))


if __name__ == "__main__":
    unittest.main()
