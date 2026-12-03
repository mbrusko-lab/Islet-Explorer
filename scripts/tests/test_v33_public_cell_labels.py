"""Public classification uses the reviewed vocabulary even when the raw audit uses older terms."""
import sys
import unittest
from pathlib import Path

from pandas import DataFrame

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "uniform"))
from public_cell_labels import check_epithelial_adjudication, check_inventory, check_labels


class PublicCellLabelsTest(unittest.TestCase):
    def test_legacy_evidence_is_permitted_only_as_provenance(self):
        frame = DataFrame({
            "phenotype": ["CD8a Tcell", "Stromal"], "native_class": ["T Cell CD8a⁺", "Stromal"],
            "v33_class": ["T Cell CD8a⁺", "Stromal"], "public_broad_class": ["Immune", "Stromal"],
            "supported_compartment": ["Hematopoietic", "Mesenchymal"], "qc_typing_eligible": [True, True]})
        check_inventory(frame, "approved records")
        for column in ("phenotype", "native_class", "v33_class", "public_broad_class"):
            for value in ("Mesenchymal", "Hematopoietic", "hematopoietic lineage", "Mesenchymal — subtype undetermined"):
                with self.subTest(column=column, label=value), self.assertRaises(ValueError):
                    check_inventory(frame.assign(**{column: value}), "invalid release")
        with self.assertRaises(ValueError):
            check_labels(["Acinar", "Epithelial"], "broad_class", "Figure 1D legend")

    def test_broad_identity_cannot_create_a_subtype_or_an_unresolved_label(self):
        rows = DataFrame({"phenotype": ["Stromal", "Stromal"], "native_class": ["Stromal", "Stromal"],
            "v33_class": ["Stromal", "Stromal"], "public_broad_class": ["Stromal", "Stromal"],
            "subtype": ["Stromal", None], "subtype_status": ["assigned", "undetermined"],
            "disposition": ["named", "broad_lineage_only"], "qc_typing_eligible": [True, True]})
        check_inventory(rows, "confirmed identities")
        for field, value in (("phenotype", "Unresolved identity"), ("subtype", "Fibroblast"), ("public_broad_class", None)):
            with self.subTest(field=field), self.assertRaises(ValueError):
                altered = rows.copy()
                altered.loc[1, field] = value
                check_inventory(altered, "invalid assignment")

    def test_broad_labels_require_a_classification_disposition(self):
        rows = DataFrame({"phenotype": ["CD8a Tcell", "Unresolved identity"],
                          "native_class": ["T Cell CD8a⁺", "Unresolved identity"],
                          "v33_class": ["T Cell CD8a⁺", "Unresolved identity"],
                          "public_broad_class": ["Immune", None], "subtype": ["CD8a Tcell", None],
                          "subtype_status": ["assigned", "undetermined"], "disposition": ["named", "needs_review"],
                          "qc_typing_eligible": [True, True]})
        check_inventory(rows, "current records")
        for index, field, value in ((0, "public_broad_class", "Stromal"), (0, "public_broad_class", None),
                                    (1, "public_broad_class", "Immune"), (1, "subtype", "Neural"),
                                    (0, "qc_typing_eligible", False)):
            with self.subTest(index=index, field=field, value=value), self.assertRaises(ValueError):
                altered = rows.copy()
                altered.loc[index, field] = value
                check_inventory(altered, "invalid assignment")

    def test_qc_nulls_are_separate_from_eligible_decisions(self):
        frame = DataFrame({"phenotype": [None], "native_class": ["Excluded - cell QC"],
            "v33_class": ["Excluded - cell QC"], "qc_typing_eligible": [False]})
        check_inventory(frame, "QC record")
        with self.assertRaises(ValueError):
            check_inventory(frame.assign(qc_typing_eligible=True), "eligible record")

    def test_confirmed_exocrine_identity_reaches_the_ck19_split(self):
        cells = DataFrame({"donor": ["a"] * 4, "object_id": ["upper", "equal", "missing", "endocrine"],
            "exocrine_residual_confirmed": [True, True, True, False], "raw_compensated_CK19": [7, 5, None, 7],
            "slide_CK19_level_raw": [5] * 4, "CK19_positive": [True, False, None, True],
            "phenotype": ["Ductal cell", "Acinar cell", "Unresolved identity", "Beta cell"],
            "subtype_status": ["assigned", "assigned", "undetermined", "assigned"],
            "decision_reason": ["validated exocrine", "validated exocrine", "missing CK19", "retained core with INS"],
            "evidence_ref": ["source"] * 4})
        check_epithelial_adjudication(cells)
        for index, field, value in [(0, "phenotype", "Unresolved identity"), (1, "phenotype", "Ductal cell"),
                                    (2, "phenotype", "Acinar cell"), (2, "CK19_positive", False),
                                    (3, "decision_reason", "")]:
            with self.subTest(index=index, field=field), self.assertRaises(ValueError):
                altered = cells.copy()
                altered.loc[index, field] = value
                check_epithelial_adjudication(altered)


if __name__ == "__main__":
    unittest.main()
