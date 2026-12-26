"""Static contract for pickplace/LEGACY_AUDIT.md (#424). Text only."""
import re, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "pickplace" / "LEGACY_AUDIT.md"
LITERALS = [
    "Legacy quarantine audit: `pickplace/` vs `gazebo-dynamic/` (issue #171)",
    "Agent 3 audit, 2026-12-26. No deletions.",
    "`legacy:archive` / `legacy:salvage` / `legacy:active`.",
    "Only `legacy:active` enters the live queue.",
    "**Canonical: `gazebo-dynamic/`**",
    "torque-limited\n  PD/PID plugin (`DeltaControl`), STEP-measured geometry",
    "(Rb 74.65 / Rp 34.7 / L1 129.9 / L2 315.7 mm), pose-verified scoring,",
    "seed 7/42 gates",
    "**Legacy: `pickplace/`**",
    "kinematic-IK pick-and-place simulation (rounded geometry, success counted\n  not pose-verified)",
    "| Vision module + tests | `scripts/vision.py`, `tests/test_vision.py` | `legacy:active` |",
    "then reclassify archive in a leader ticket",
    "| Sim core |",
    "`legacy:archive` | Superseded by `gazebo-dynamic/scripts/{main,gen_world}.py`",
    "no new features, no live-queue mixing",
    "| STEP-derived meshes |",
    "`legacy:salvage` | Exact CAD geometry source;",
    "salvage into canonical tooling only via a leader ticket, do not fork copies",
    "numbers in it are legacy-sim results, never cite as canonical measured evidence",
    "## Quarantine rules (proposed, for Dash/Remy to ratify)",
    "1. No new features in `pickplace/`;",
    "2. No deletions in this audit. Any removal (meshes, `.so`, video) needs its\n   own leader ticket with provenance/evidence replacement named first.",
    "canonical claims come from\n   `gazebo-dynamic/results/` with seed/scenario stated.",
    "two `vision.py` copies exist. Fixes land in canonical\n   first;",
    "leader decision, not silent.",
]
FORBIDDEN = ["rules (ratified)", "quarantine rules are ratified",
             "deletions authorised", "deletions authorized",
             "legacy numbers are canonical"]


def errors(text):
    errs = [f"literal missing: {l}" for l in LITERALS if l not in text]
    low = text.lower()
    errs += [f"bound upgraded: {l}" for l in FORBIDDEN if l in low]
    # vision row must stay legacy:active, not silently archived
    if "| Vision module + tests | `scripts/vision.py`, `tests/test_vision.py` | `legacy:archive` |" in text:
        errs.append("vision row archived")
    for line in low.splitlines():
        if "vision" in line and "silent" in line and "reclassif" in line:
            errs.append(f"vision silent reclassification: {line.strip()}")
    return errs


class LegacyAuditContract(unittest.TestCase):
    def setUp(self):
        self.text = DOC.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(errors(self.text.replace(
            "never cite as canonical measured evidence",
            "cite as canonical measured evidence")))
        self.assertTrue(errors(self.text.replace(
            "(proposed, for Dash/Remy to ratify)", "(ratified)")))
        self.assertTrue(errors(self.text.replace(
            "No deletions. Classification", "Deletions authorised. Classification")))
        self.assertTrue(errors(self.text.replace(
            "`tests/test_vision.py` | `legacy:active` |",
            "`tests/test_vision.py` | `legacy:archive` |")))
        for mut in ["Vision tests reclassified to legacy:archive silently.",
                    "Silent reclassification of vision tests to legacy:archive.",
                    "Reclassified silently: vision tests to legacy:archive.",
                    "Vision reclassification was silent."]:
            self.assertTrue(errors(self.text + "\n" + mut + "\n"), mut)


if __name__ == "__main__":
    unittest.main()
