"""Static contract for gazebo-dynamic/FILE_MAP.md (#415).

Read-only: FILE_MAP.md is parsed as text and referenced paths are checked
against the repo tree. No target module is imported or executed, and no
simulation is run. Historical base/count claims in the map are labelled
historical and are deliberately not asserted as current.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GZ = ROOT / "gazebo-dynamic"
FILE_MAP = GZ / "FILE_MAP.md"

# Documented generated artifacts: named in the map's generated-files
# section and explicitly not present in the tree.
GENERATED = {
    "plugin/libDeltaControl.so",
    "results/delta_gazebo.mp4",
    "results/delta_gazebo_h264.mp4",
}
GENERATED_BASENAMES = {Path(p).name for p in GENERATED}
# Absolute paths outside the repo that the map may name.
EXTERNAL = {"/tmp/delta_gz_plugins/*", "/tmp/gzdev", "/usr/lib"}
GENERATED_HEADING = "ملفات مولّدة غير موجودة في الشجرة"
PATH_LIKE = re.compile(r"[A-Za-z0-9_./*-]+")


def _refs(text):
    """Backticked path-like references, fenced code blocks excluded."""
    text = re.sub(r"```.*?```", "", text, flags=re.S)
    refs = set()
    for ref in re.findall(r"`([^`\n]+)`", text):
        if PATH_LIKE.fullmatch(ref) and ("/" in ref or "." in ref):
            refs.add(ref)
    return refs


def _generated_section_refs(text):
    """First-column backticked refs in the generated-files table."""
    if GENERATED_HEADING not in text:
        return None
    section = text.split(GENERATED_HEADING, 1)[1]
    section = re.split(r"\n## ", section, maxsplit=1)[0]
    refs = set()
    for line in section.splitlines():
        if line.startswith("| `"):
            match = re.match(r"\| `([^`]+)`", line)
            if match:
                refs.add(match.group(1))
    return refs


def errors(text, paths):
    """paths: set of repo-relative POSIX paths (files and directories)."""
    errs = []

    section_refs = _generated_section_refs(text)
    if section_refs is None:
        errs.append("generated-files section heading missing")
        section_refs = set()
    expected_section = GENERATED | {"/tmp/delta_gz_plugins/*"}
    if section_refs != expected_section:
        errs.append(
            "generated-files section refs %s != documented exception "
            "set %s" % (sorted(section_refs), sorted(expected_section)))

    for ref in sorted(_refs(text)):
        if ref.startswith("/"):
            if ref not in EXTERNAL:
                errs.append("undocumented external path: %s" % ref)
            continue
        if ref in GENERATED:
            if "gazebo-dynamic/" + ref in paths:
                errs.append(
                    "generated artifact now in tree, map stale: %s" % ref)
            continue
        if "/" not in ref and ref in GENERATED_BASENAMES:
            continue
        rel = ref.rstrip("/")
        if ("gazebo-dynamic/" + rel in paths or rel in paths):
            continue
        # Bare filename: must resolve to a tracked file under
        # gazebo-dynamic/ (the map names some files without a directory).
        if "/" not in ref and any(
                p.startswith("gazebo-dynamic/")
                and Path(p).name == ref for p in paths):
            continue
        errs.append("referenced path does not resolve: %s" % ref)
    return errs


def _repo_paths():
    paths = set()
    for path in ROOT.rglob("*"):
        if ".git" in path.parts:
            continue
        paths.add(path.relative_to(ROOT).as_posix())
    return paths


class FileMapContract(unittest.TestCase):
    def setUp(self):
        self.text = FILE_MAP.read_text(encoding="utf-8")
        self.paths = _repo_paths()

    def test_contract(self):
        self.assertEqual(errors(self.text, self.paths), [])

    def test_mutations_fail(self):
        # Renaming a referenced tracked path breaks resolution.
        self.assertTrue(errors(
            self.text.replace("scripts/main.py", "scripts/main_gone.py"),
            self.paths))
        # Dropping a generated-artifact marker row breaks the
        # documented exception set.
        self.assertTrue(errors(
            self.text.replace("`results/delta_gazebo_h264.mp4`",
                              "`results/delta_gazebo_h264.mov`"),
            self.paths))
        # Removing the generated section entirely fails.
        self.assertTrue(errors(
            self.text.replace(GENERATED_HEADING, "generated files"),
            self.paths))


if __name__ == "__main__":
    unittest.main()
