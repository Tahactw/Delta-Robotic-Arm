"""Static workflow contract audit (#261). Agent 2. Text/regex only."""
import re
import unittest
from pathlib import Path

WF = Path(__file__).resolve().parents[2] / ".github" / "workflows"
EXPECTED = {
    "ci.yml": ("pull_request", "push"),
    "lease-watch.yml": ("schedule", "workflow_dispatch"),
    "merge-bot.yml": ("pull_request",),
    "queue.yml": ("pull_request", "issues"),
    "vision-tests.yml": ("push", "pull_request"),
}


def contract_errors(name, text):
    errors = []
    if not re.search(r"^name:\s*\S+", text, re.M):
        errors.append("missing name")
    if not re.search(r"^on:\s*$", text, re.M):
        errors.append("missing triggers")
    if not re.search(r"^jobs:\s*$", text, re.M):
        errors.append("missing jobs")
    if "write-all" in text:
        errors.append("write-all permission")
    for trigger in EXPECTED[name]:
        if not re.search(rf"^  {trigger}:", text, re.M):
            errors.append(f"missing trigger {trigger}")
    if name == "ci.yml":
        if not re.search(r"^  gate:\s*$", text, re.M):
            errors.append("missing gate job")
        if "needs: [lint, test, build]" not in text:
            errors.append("gate must need lint/test/build")
    return errors


class WorkflowContracts(unittest.TestCase):
    def test_all_workflows(self):
        for name in EXPECTED:
            path = WF / name
            self.assertTrue(path.exists(), name)
            self.assertEqual(contract_errors(name, path.read_text()), [], name)

    def test_mutations_fail(self):
        ci = (WF / "ci.yml").read_text()
        self.assertTrue(contract_errors("ci.yml", ci.replace(
            "needs: [lint, test, build]", "needs: [lint]")))
        self.assertTrue(contract_errors("ci.yml", ci + "\npermissions: write-all\n"))
        lease = (WF / "lease-watch.yml").read_text()
        self.assertTrue(contract_errors(
            "lease-watch.yml", lease.replace("  schedule:", "  push:")))


if __name__ == "__main__":
    unittest.main()
