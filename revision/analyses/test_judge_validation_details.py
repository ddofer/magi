"""Checks of the reporting assumptions most likely to distort this small sample."""
import unittest
import numpy as np
import pandas as pd
from judge_validation_details import checked_calls, confusion, metrics


class JudgeValidationTests(unittest.TestCase):
    def test_not_applicable_is_not_exact_discordance(self):
        m = confusion(["DISCORDANT", "CONCORDANT"], ["NOT_APPLICABLE", "PARTIAL"])
        result = metrics(m)
        self.assertEqual(result[0], 0)
        self.assertEqual(result[2], 1)
        self.assertEqual(result[5], .5)

    def test_perfect_multiclass_and_undefined_absent_class(self):
        result = metrics(np.diag([10, 10, 10, 0]))
        np.testing.assert_allclose(result[:4], 1)
        self.assertTrue(np.isnan(result[-1]))

    def test_duplicate_unknown_and_legacy_labels_rejected(self):
        for ids, labels in [(["V00", "V00"], ["PARTIAL", "PARTIAL"]),
                            (["V99"], ["PARTIAL"]), (["V00"], ["UNCERTAIN"])]:
            with self.assertRaises(ValueError):
                checked_calls(pd.DataFrame({"review_id": ids, "call": labels}), ["V00"], "call")

    def test_blank_human_calls_are_missing_not_discordant(self):
        r = checked_calls(pd.DataFrame({"review_id": ["V00", "V01"], "call": [" ", "partial"]}), ["V00", "V01"], "call")
        self.assertEqual(r.to_dict(), {"V01": "PARTIAL"})


if __name__ == "__main__":
    unittest.main()
