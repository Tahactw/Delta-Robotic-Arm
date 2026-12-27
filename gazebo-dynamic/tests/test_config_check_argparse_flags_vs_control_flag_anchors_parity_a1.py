"""Static parity contract (#1284): config_check.py argparse flag
names vs CONTROL.md flag anchors.

config_check.py defines seven --flags; CONTROL.md mentions three
--flag anchors (--control-realism for main.py, --pid-log/--pd-log
for pid_pd_metrics.py). The sets are disjoint -- CONTROL.md
documents none of config_check.py's flags. That divergence is
pinned exactly: adding/renaming a config_check flag or a CONTROL
flag anchor fails here first. Stdlib only; target code is parsed
as AST/text, never imported or executed.
"""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONFIG_CHECK = ROOT / "scripts" / "config_check.py"
CONTROL = ROOT / "CONTROL.md"

EXPECTED_CONFIG_FLAGS = {
    "json", "readme", "root", "run-sh", "runbook", "strict",
    "world",
}
EXPECTED_CONTROL_ANCHORS = {"control-realism", "pd-log", "pid-log"}


def config_check_argparse_flags():
    tree = ast.parse(CONFIG_CHECK.read_text())
    flags = []
    for node in ast.walk(tree):
        if (
            isinstance(node, ast.Call)
            and isinstance(node.func, ast.Attribute)
            and node.func.attr == "add_argument"
            and node.args
            and isinstance(node.args[0], ast.Constant)
            and isinstance(node.args[0].value, str)
            and node.args[0].value.startswith("--")
        ):
            flags.append(node.args[0].value[2:])
    return flags


def control_flag_anchors():
    return re.findall(r"--([a-z][a-z0-9-]*)", CONTROL.read_text())


def test_config_check_argparse_flags_exact():
    flags = config_check_argparse_flags()
    assert len(flags) == len(set(flags)) == 7
    assert set(flags) == EXPECTED_CONFIG_FLAGS


def test_control_flag_anchors_exact():
    assert set(control_flag_anchors()) == EXPECTED_CONTROL_ANCHORS


def test_config_flags_and_control_anchors_disjoint():
    # Pinned divergence: CONTROL.md documents no config_check flag.
    assert (
        set(config_check_argparse_flags())
        & set(control_flag_anchors())
        == set()
    )
