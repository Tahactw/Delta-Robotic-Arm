"""Static audit: .gitignore secret/artifact coverage (#303). Pattern names only."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXISTING = ["__pycache__/", ".venv/", "pickplace/frames/",
            "pickplace/run_summary.json", "pickplace/wobble_log.json"]
SECRET = [".env", ".env.*", "*.key", "*.pem"]


def errors(text):
    lines = [ln.strip() for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    errs = [f"missing existing entry {e}" for e in EXISTING if e not in lines]
    errs += [f"missing secret pattern {s}" for s in SECRET if s not in lines]
    errs += [f"negation re-includes: {ln}" for ln in lines if ln.startswith("!")]
    return errs


class GitignoreContract(unittest.TestCase):
    def test_gitignore(self):
        self.assertEqual(errors((ROOT / ".gitignore").read_text()), [])

    def test_mutation_removing_secret_pattern_fails(self):
        text = (ROOT / ".gitignore").read_text().replace("*.key\n", "")
        self.assertTrue(errors(text))


if __name__ == "__main__":
    unittest.main()
