"""Static exact-pin contract .github/workflows/vision-tests.yml (#506)."""
import hashlib, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / ".github" / "workflows" / "vision-tests.yml"
EXPECTED_SIZE = 929
EXPECTED_SHA256 = (
    "9de031b96abe8c08238e512fb452ba106075612a47c80e48a752a7c5fe827dca")
PATHS = ('["pickplace/scripts/vision.py", "pickplace/tests/**", '
         '"gazebo-dynamic/scripts/vision.py", '
         '"gazebo-dynamic/scripts/main.py", "gazebo-dynamic/tests/**", '
         '".github/workflows/vision-tests.yml"]')
LITERALS = [
    "name: vision-tests", "permissions: {contents: read}",
    "  push:\n    paths: " + PATHS,
    "  pull_request:\n    paths: " + PATHS,
    "  vision:\n    runs-on: ubuntu-latest",
    "- uses: actions/checkout@v4",
    "- uses: actions/setup-python@v5",
    'python-version: "3.12"',
    "- run: pip install numpy opencv-python-headless",
    "- run: python -m unittest discover -s pickplace/tests -v",
    "- run: python -m unittest discover -s gazebo-dynamic/tests -v",
    "- run: python -c \"import ast; ast.parse(open("
    "'gazebo-dynamic/scripts/main.py').read())\"",
]


def errors(text):
    errs = []
    raw = text.encode()
    if len(raw) != EXPECTED_SIZE:
        errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest() != EXPECTED_SHA256:
        errs.append("exact whole-source pin differs")
    for lit in LITERALS:
        if lit not in text:
            errs.append(f"missing: {lit}")
    return errs


class VisionWorkflow(unittest.TestCase):
    def setUp(self):
        self.text = SRC.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        for app in ["# Verified canonical.\n",
                    "# تم التحقق.\n", "# arbitrary extra line\n"]:
            self.assertTrue(errors(self.text + app), app)
        self.assertTrue(errors(self.text.replace(
            "permissions: {contents: read}\n", "", 1)))
        self.assertTrue(errors(self.text.replace(
            "vision-tests", "vision-testz", 1)))
        self.assertTrue(errors(self.text.replace(
            '"3.12"', '"3.13"', 1)))


if __name__ == "__main__":
    unittest.main()
