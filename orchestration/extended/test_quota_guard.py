"""Turn-free quota boundary and restart tests."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import quota_guard as guard


def measured(weekly, short=3, accepted=True):
    return {"ordinaryUsageAllowed": accepted, "rateLimits": {
        "primary": {"usedPercent": 100 - short, "windowDurationMins": 300},
        "secondary": {"usedPercent": 100 - weekly, "windowDurationMins": 10080}}}


class QuotaTests(unittest.TestCase):
    def test_week_with_short_window_nearly_exhausted(self):
        self.assertTrue(guard.summarize(measured(80, 3))["allowed"])
        self.assertTrue(guard.summarize(measured(51))["allowed"])
        self.assertFalse(guard.summarize(measured(50))["allowed"])
        self.assertFalse(guard.summarize(measured(49))["allowed"])
        self.assertTrue(guard.summarize(measured(50.1))["allowed"])

    def test_week_in_primary_or_missing(self):
        result = measured(80)
        result["rateLimits"]["primary"], result["rateLimits"]["secondary"] = (
            result["rateLimits"]["secondary"], result["rateLimits"]["primary"])
        self.assertEqual(guard.summarize(result)["weekly_remaining_percent"], 80)
        result["rateLimits"]["primary"] = None
        with self.assertRaisesRegex(RuntimeError, "10080"):
            guard.summarize(result)

    def test_terminal_survives_reset_and_does_not_adopt_provider_pause(self):
        with tempfile.TemporaryDirectory() as temp:
            state = guard.private_dir(Path(temp))
            def check(weekly, accepted=True):
                with patch.object(guard, "read_quota", return_value=guard.summarize(measured(weekly, 3, accepted))):
                    return guard.checked_state(state)
            self.assertFalse(check(80, False)["allowed"])
            self.assertFalse((state / "STOP").exists())
            self.assertTrue(check(80)["allowed"])
            self.assertFalse(check(50)["allowed"])
            self.assertTrue((state / "STOP").exists())
            self.assertFalse(check(100)["allowed"])
            with patch.object(guard.sys, "argv", ["quota_guard", "--project", temp, "rearm"]), \
                 patch.object(guard, "read_quota", return_value=guard.summarize(measured(100))), \
                 patch.object(guard, "ensure_watch"):
                self.assertEqual(guard.main(), 0)
            self.assertTrue(check(100)["allowed"])


if __name__ == "__main__":
    unittest.main()
