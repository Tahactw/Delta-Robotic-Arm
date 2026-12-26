"""Static contract: gazebo-dynamic/README.md paths/operating point (#312).

Text/path checks only; no target code is imported or executed.
"""
import re
import unittest
from pathlib import Path

GAZEBO = Path(__file__).resolve().parents[1]
ROOT = GAZEBO.parent
README = GAZEBO / "README.md"
# Documented generated outputs of a run; not committed in-tree.
GENERATED = {"results/delta_gazebo.mp4"}
ENV_LINE = "CUBES=12 N_COLORS=3 CUBE_MASS_G=50 ARRIVAL_GAP_S=11.0 BELT=0.10"


def sections(text):
    out = {}
    parts = re.split(r"(?m)^## ", text)
    for part in parts[1:]:
        title = part.split("\n", 1)[0].strip().lower()
        out[title] = part
    return out


def referenced_paths(text):
    secs = sections(text)
    scoped = ""
    for title, body in secs.items():
        if title.startswith(("run", "vision module", "throughput")):
            scoped += body + "\n"
    scoped = re.sub(r"```.*?```", "", scoped, flags=re.S)
    paths = []
    for tok in re.findall(r"`([^`]+)`", scoped):
        tok = tok.strip().rstrip(".,;")
        if " " in tok or "=" in tok or tok.startswith(("-", "/", "http")):
            continue
        if "/" in tok or tok.endswith((".py", ".md", ".sh", ".json", ".csv")):
            paths.append(tok[2:] if tok.startswith("./") else tok)
    return paths


def errors(text, exists):
    errs = []
    for p in referenced_paths(text):
        if p in GENERATED:
            continue
        if not (exists(GAZEBO / p) or exists(ROOT / p) or exists(GAZEBO / "scripts" / p)):
            errs.append(f"referenced path missing in-tree: {p}")
    for needle in ("Rb 74.65 mm", "Rp 34.7 mm", "L1 129.9 mm", "L2 315.7 mm",
                   "1.40 N·m", "6/6 verified in both", ENV_LINE):
        if needle not in text:
            errs.append(f"missing exact claim: {needle}")
    if "seeds 7 and 42" not in text:
        errs.append("seed 7/42 claim missing")
    withdrawn = re.search(r"20-cube / gap 9\.0 s point[^)]*withdrawn", text, re.S)
    if not withdrawn:
        errs.append("20-cube/gap-9.0 point not labelled withdrawn")
    if "Verified operating" not in text:
        errs.append("verified operating point section missing")
    return errs


class GazeboReadmeContract(unittest.TestCase):
    def setUp(self):
        self.text = README.read_text()

    def test_readme_contract(self):
        self.assertEqual(errors(self.text, Path.exists), [])

    def test_mutations_fail(self):
        renamed = self.text.replace("scripts/vision.py", "scripts/vision_renamed.py")
        self.assertTrue(errors(renamed, Path.exists))
        gap = self.text.replace("ARRIVAL_GAP_S=11.0", "ARRIVAL_GAP_S=9.0")
        self.assertTrue(errors(gap, Path.exists))
        geom = self.text.replace("Rb 74.65 mm", "Rb 74.95 mm")
        self.assertTrue(errors(geom, Path.exists))


if __name__ == "__main__":
    unittest.main()
