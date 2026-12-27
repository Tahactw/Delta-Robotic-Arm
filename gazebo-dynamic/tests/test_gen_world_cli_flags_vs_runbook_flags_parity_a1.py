"""Static parity contract (#1123): gen_world.py CLI flags vs
RUNBOOK.md gen_world flags.

gen_world.py accepts --seed, --cubes and --out (default
worlds/pickplace.sdf).  RUNBOOK.md shows gen_world.py invoked twice,
both times with --seed and --cubes only; --out appears nowhere in
RUNBOOK.md.  This pins that divergence exactly.  Stdlib only;
parsed as AST/text, the target script is never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
GEN_WORLD = ROOT / "scripts" / "gen_world.py"
RUNBOOK = ROOT / "RUNBOOK.md"

EXPECTED_FLAGS = {"--seed", "--cubes", "--out"}
EXPECTED_DEFAULTS = {"--seed": None, "--cubes": None,
                     "--out": "worlds/pickplace.sdf"}


def gen_world_flags():
    tree = ast.parse(GEN_WORLD.read_text())
    flags = {}
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr == "add_argument"
                and node.args
                and isinstance(node.args[0], ast.Constant)):
            default = None
            for kw in node.keywords:
                if kw.arg == "default":
                    default = ast.literal_eval(kw.value)
            flags[node.args[0].value] = default
    return flags


def runbook_gen_world_flag_sets():
    sets = []
    for line in RUNBOOK.read_text().splitlines():
        if "gen_world.py" in line:
            sets.append(set(re.findall(r"--[a-z][a-z-]*", line)))
    return sets


def test_gen_world_cli_flags_exact():
    assert gen_world_flags() == EXPECTED_DEFAULTS
    assert set(gen_world_flags()) == EXPECTED_FLAGS


def test_runbook_gen_world_flags_pinned_divergence():
    sets = runbook_gen_world_flag_sets()
    assert len(sets) == 2
    for flags in sets:
        assert flags == {"--seed", "--cubes"}
    # --out is accepted by the script but undocumented in RUNBOOK.md.
    assert "--out" not in RUNBOOK.read_text()
    documented = set().union(*sets)
    assert EXPECTED_FLAGS - documented == {"--out"}
