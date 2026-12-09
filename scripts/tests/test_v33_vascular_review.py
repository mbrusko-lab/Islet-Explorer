"""Regression cases for a bright lymphatic dot, a vessel wall and a compact lumen."""

import sys
import unittest
from pathlib import Path

import cv2
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "uniform/v33"))
from vascular_review import lymphatic_components, review_vascular


class VascularReviewTest(unittest.TestCase):
    def test_dot_track_and_closed_lumen(self):
        mask = np.zeros((80, 100), np.uint8)
        cv2.circle(mask, (12, 15), 3, 1, -1)
        cv2.line(mask, (10, 40), (65, 40), 1, 3)
        cv2.circle(mask, (75, 60), 6, 1, 2)
        evidence = mask.astype("float32") * 3
        result = lymphatic_components(mask > 0, evidence, evidence, evidence, 0.5)
        self.assertFalse(result[15, 12])
        self.assertTrue(np.all(result[40, 10:65]))
        self.assertTrue(result[60, 81])
        self.assertFalse(result[60, 75])
        self.assertFalse((result & (mask == 0)).any())

    def test_other_donors_reuse_reviewed_inputs(self):
        original = np.array([[True, False]])
        masks = {"pdpn": original}
        review_vascular("Aab_6450", None, masks, None, 0.38)
        self.assertIs(masks["pdpn"], original)


if __name__ == "__main__":
    unittest.main()
