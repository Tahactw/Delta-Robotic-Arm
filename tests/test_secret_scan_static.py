"""Tracked-tree credential-shape scan (#337). Text/regex only.

Every pattern is built by concatenation so this file never matches itself.
A real hit must be reported as file+line only, never with the value.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BINARY_EXTS = {".stl", ".png", ".mp4", ".step", ".obj", ".so", ".jpg", ".jpeg", ".gif"}
PATTERNS = {
    "github-token": re.compile("gh" + "p_" + r"[A-Za-z0-9]{36,}"),
    "github-pat": re.compile("github" + "_pat_" + r"[A-Za-z0-9_]{20,}"),
    "aws-access-key": re.compile("AK" + "IA" + r"[0-9A-Z]{16}"),
    "pem-private-key": re.compile("-----BEGIN " + r"(?:RSA |EC |OPENSSH )?PRIVATE KEY-----"),
    "slack-token": re.compile("xo" + "x" + r"[baprs]-[A-Za-z0-9-]{10,}"),
    "telegram-bot-token": re.compile(r"\b\d{8,}:" + r"[A-Za-z0-9_-]{35}\b"),
}


def scan_text(text):
    hits = []
    for i, ln in enumerate(text.splitlines(), 1):
        for name, pat in PATTERNS.items():
            if pat.search(ln):
                hits.append((name, i))
    return hits


def scan_tree(root):
    hits = []
    for p in sorted(root.rglob("*")):
        if not p.is_file() or ".git" in p.parts or p.suffix.lower() in BINARY_EXTS:
            continue
        try:
            text = p.read_text(errors="strict")
        except (UnicodeDecodeError, OSError):
            continue
        for name, line in scan_text(text):
            hits.append(f"{p.relative_to(root)}:{line} {name}")
    return hits


class SecretScan(unittest.TestCase):
    def test_tracked_tree_clean(self):
        self.assertEqual(scan_tree(ROOT), [])

    def test_synthetic_shapes_match(self):
        samples = [
            "gh" + "p_" + "A" * 36,
            "github" + "_pat_" + "B" * 22,
            "AK" + "IA" + "C" * 16,
            "-----BEGIN " + "RSA PRIVATE KEY-----",
            "xo" + "xb-" + "1234567890ab",
            "123456789:" + "D" * 35,
        ]
        for s in samples:
            self.assertTrue(scan_text(s), s[:12])

    def test_clean_samples_do_not_match(self):
        for s in ["issue #337", "head 8946a60fd79f", "/delta/joint_cmd",
                  "seed 7 gate 6/6", "1.40 N·m", "motor_1"]:
            self.assertEqual(scan_text(s), [], s)


if __name__ == "__main__":
    unittest.main()
