"""Static audit: workflow action-reference pinning (#348). Text/regex only."""
import re
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WF = ROOT / ".github" / "workflows"
PINNED = {
    "ci.yml": Counter({"actions/checkout@v4": 3, "actions/setup-python@v5": 3}),
    "vision-tests.yml": Counter({"actions/checkout@v4": 1, "actions/setup-python@v5": 1}),
    "queue.yml": Counter({"actions/github-script@v7": 1}),
    "merge-bot.yml": Counter({"actions/github-script@v7": 1}),
    "lease-watch.yml": Counter({"actions/github-script@v7": 1}),
}
REF = re.compile(r"^actions/[a-z0-9-]+@v[0-9]+$")


def uses(text):
    return Counter(re.findall(r"(?m)^\s*-?\s*uses:\s*(\S+)\s*$", text))


def errors(name, text):
    errs = []
    got = uses(text)
    if name in PINNED and got != PINNED[name]:
        errs.append(f"{name}: uses {dict(got)} != pinned {dict(PINNED[name])}")
    for ref in got:
        if not REF.match(ref):
            errs.append(f"{name}: unpinned/non-first-party action ref {ref}")
    return errs


class ActionRefs(unittest.TestCase):
    def test_pinned(self):
        self.assertEqual(sorted(p.name for p in WF.glob("*.yml")), sorted(PINNED))
        for name in PINNED:
            self.assertEqual(errors(name, (WF / name).read_text()), [], name)

    def test_mutations_fail(self):
        ci = (WF / "ci.yml").read_text()
        self.assertTrue(errors("ci.yml", ci.replace("actions/checkout@v4", "actions/checkout@main", 1)))
        self.assertTrue(errors("ci.yml", ci.replace("actions/checkout@v4", "someone/action@v1", 1)))
        self.assertTrue(errors("ci.yml", ci.replace("actions/checkout@v4", "actions/checkout", 1)))
        self.assertTrue(errors("ci.yml", ci.replace("actions/checkout@v4", "docker://alpine:3.8", 1)))
        self.assertTrue(errors("ci.yml", ci + "\n      - uses: actions/cache@v4\n"))


if __name__ == "__main__":
    unittest.main()
