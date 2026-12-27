"""Static parity contract (#1167): scripts/main.py phase/state
strings vs CONTROL.md phase names.

main.py publishes these phase strings (via record/move/dwell,
which feed set_phase -> /delta/phase): starting, tracking,
to/descend/grip/lift/carry/place/release <color>, home, done.
CONTROL.md names only the trajectory phases
approach/descend/lift/carry/place/home: it calls the approach
phase "approach" where main.py says "to <color>", and it never
names starting, grip or done.  That divergence is pinned exactly.
Stdlib only; parsed as AST/text, the target script is never
imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MAIN = ROOT / "scripts" / "main.py"
CONTROL = ROOT / "CONTROL.md"

EXPECTED_PHASES = {
    "starting", "tracking", "to {color}", "descend {color}",
    "grip {color}", "lift {color}", "carry {color}",
    "place {color}", "release {color}", "home", "done",
}
CONTROL_NAMED = ["approach", "descend", "lift", "carry", "place",
                 "home"]


def main_phase_strings():
    tree = ast.parse(MAIN.read_text())
    phases = set()
    for node in ast.walk(tree):
        if not (isinstance(node, ast.Call)
                and isinstance(node.func, ast.Name)
                and node.func.id in ("record", "move", "dwell")):
            continue
        for arg in node.args:
            if isinstance(arg, ast.Constant) and isinstance(arg.value, str):
                phases.add(arg.value)
            elif isinstance(arg, ast.JoinedStr):
                phases.add("".join(
                    part.value if isinstance(part, ast.Constant)
                    else "{color}" for part in arg.values))
    return phases


def test_main_phase_strings_exact():
    assert main_phase_strings() == EXPECTED_PHASES


def test_control_md_phase_names_pinned_divergence():
    text = CONTROL.read_text()
    # The one place CONTROL.md enumerates phases, as a slash list.
    assert "approach/descend/lift/carry/place/home" in text
    for name in CONTROL_NAMED:
        assert re.search(rf"\b{name}\b", text), name
    # main.py says "to <color>", never "approach".
    assert "approach" not in MAIN.read_text()
    assert "to {color}" in main_phase_strings()
    # These published phases are never named in CONTROL.md.
    for name in ("starting", "grip", "done"):
        assert not re.search(rf"\b{name}\b", text), name
