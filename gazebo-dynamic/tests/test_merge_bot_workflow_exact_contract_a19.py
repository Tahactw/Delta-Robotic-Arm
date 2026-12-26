"""Exact static contract for .github/workflows/merge-bot.yml (#508).

Exact whole-source pin is acceptance: any append/removal/rewording
fails. Structured pins document the gate as-is; no policy endorsement.
Never executes the workflow or its script. No simulation.
"""
import hashlib
import pathlib
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
SRC = ROOT / ".github" / "workflows" / "merge-bot.yml"


class TestMergeBotWorkflowExactContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = SRC.read_bytes()
        cls.txt = cls.data.decode("utf-8")

    def test_exact_source_pin(self):
        self.assertEqual(len(self.data), 2085)
        self.assertEqual(
            hashlib.sha256(self.data).hexdigest(),
            "0191edced46986cd59c8ab2d1de7f8237dd6e1db3fe7c9d2ef0d6ee7fa7be587")

    def test_trigger_permissions_job(self):
        for token in ("name: merge-bot", "pull_request:",
                      "types: [labeled]", "contents: write",
                      "pull-requests: write", "issues: write",
                      "if: github.event.label.name == 'merge:ready'",
                      "runs-on: ubuntu-latest",
                      "uses: actions/github-script@v7"):
            self.assertIn(token, self.txt)

    def test_gate_logic_and_comments(self):
        for token in ("Merge Bot refused: ${msg}",
                      "missing leader:approved",
                      "dynamics PR missing physics-gate:passed evidence",
                      "gate check is not green",
                      "stale branch: rebase on latest base and rerun gates",
                      "control-domain mutex held by PR #${rival.number}",
                      "merge_method: 'merge'"):
            self.assertIn(token, self.txt)


if __name__ == "__main__":
    unittest.main()
