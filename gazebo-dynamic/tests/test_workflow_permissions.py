"""Static audit: workflow least-privilege permissions (#333). Text/regex only."""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
WF = ROOT / ".github" / "workflows"
PINNED = {
    "ci.yml": {"contents": "read"},
    "lease-watch.yml": {"issues": "write"},
    "merge-bot.yml": {"contents": "write", "pull-requests": "write", "issues": "write"},
    "queue.yml": {"contents": "read", "issues": "write", "pull-requests": "write"},
    "vision-tests.yml": {"contents": "read"},
}


def parse_permissions(text):
    m = re.search(r"(?m)^permissions:\s*(?:\{([^}]*)\})?\s*$", text)
    if not m:
        return None
    if m.group(1) is not None:
        out = {}
        for part in m.group(1).split(","):
            if ":" in part:
                k, v = part.split(":", 1)
                out[k.strip()] = v.strip()
        return out
    out = {}
    for ln in text[m.end():].splitlines():
        mm = re.match(r"^  ([\w-]+):\s*(\w+)\s*$", ln)
        if mm:
            out[mm.group(1)] = mm.group(2)
        elif ln.strip():
            break
    return out


def errors(name, text):
    errs = []
    perms = parse_permissions(text)
    if perms is None:
        errs.append(f"{name}: no explicit top-level permissions block")
    elif name in PINNED and perms != PINNED[name]:
        errs.append(f"{name}: permissions {perms} != pinned {PINNED[name]}")
    if "write-all" in text:
        errs.append(f"{name}: write-all present")
    if "pull_request_target" in text:
        errs.append(f"{name}: pull_request_target present")
    for ln in text.splitlines():
        if re.search(r"run:.*secrets\.", ln):
            errs.append(f"{name}: secrets reference in run line")
    return errs


class WorkflowPermissions(unittest.TestCase):
    def test_all_workflows_pinned(self):
        files = sorted(p.name for p in WF.glob("*.yml"))
        self.assertEqual(files, sorted(PINNED))
        for name in files:
            self.assertEqual(errors(name, (WF / name).read_text()), [], name)

    def test_mutations_fail(self):
        ci = (WF / "ci.yml").read_text()
        self.assertTrue(errors("ci.yml", ci.replace("permissions:\n  contents: read\n", "")))
        self.assertTrue(errors("ci.yml", ci.replace("contents: read", "contents: write")))
        self.assertTrue(errors("ci.yml", ci.replace("pull_request:", "pull_request_target:")))
        self.assertTrue(errors("ci.yml", ci + "\n      - run: echo ${{ secrets.TOKEN }}\n"))


if __name__ == "__main__":
    unittest.main()
