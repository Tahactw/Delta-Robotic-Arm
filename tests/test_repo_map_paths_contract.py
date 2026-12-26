"""Static contract: REPO_MAP.md referenced paths resolve in-tree (#334).

Exclusion rule (explicit, documented): a backtick token is NOT treated as a
repo path when it contains whitespace (command/label), starts with a URL
scheme, '/', '$' or '#', or contains ':' (label/env assignment) or '*'
(glob). Everything else containing '/' or ending in a known extension or
'/' must resolve relative to the repo root. No generated-output allowlist
entries are needed on the current tree.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXTS = (".py", ".md", ".yml", ".yaml", ".json", ".sh", ".sdf", ".STEP",
        ".txt", ".toml", ".cfg", ".xml", ".xacro", ".urdf")
ALLOWLIST = {}  # path -> reason; empty: every referenced path exists


def is_repo_path(tok):
    if any(c in tok for c in " \t:*") or tok.startswith(("http", "/", "$", "#")):
        return False
    return "/" in tok or tok.endswith(EXTS)


def referenced(text):
    return [t.strip() for t in re.findall(r"`([^`]+)`", text) if is_repo_path(t.strip())]


def errors(text, exists):
    return [f"REPO_MAP path missing in-tree: {p}" for p in referenced(text)
            if p not in ALLOWLIST and not exists(p)]


class RepoMapPaths(unittest.TestCase):
    def setUp(self):
        self.text = (ROOT / "REPO_MAP.md").read_text()

    def test_all_paths_resolve(self):
        self.assertGreater(len(referenced(self.text)), 50)
        self.assertEqual(errors(self.text, lambda p: (ROOT / p).exists()), [])

    def test_mutations_fail(self):
        paths = referenced(self.text)
        victim = next(p for p in paths if p.endswith(".py"))
        mutated = self.text.replace(victim, victim.replace(".py", "_renamed.py"), 1)
        self.assertTrue(errors(mutated, lambda p: (ROOT / p).exists()))
        dirs = [p for p in paths if p.endswith("/")]
        if dirs:
            mutated = self.text.replace(dirs[0], dirs[0].rstrip("/") + "_gone/", 1)
            self.assertTrue(errors(mutated, lambda p: (ROOT / p).exists()))


if __name__ == "__main__":
    unittest.main()
