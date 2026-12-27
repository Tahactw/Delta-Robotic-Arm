"""Exact static contract for gazebo-dynamic/scripts/preflight.py (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never imports/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "preflight.py"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 16693
    assert hashlib.sha256(data).hexdigest() == (
        "31d4d8725a462103e76076470c5dbf8254d9f509ffea82faedcfe96e4ad08e88"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 425
    assert lines[0] == "#!/usr/bin/env python3"
    assert lines[1] == (
        '"""Preflight checker for the gazebo-dynamic simulation (issue #43).'
    )
    assert lines[-2:] == [
        'if __name__ == "__main__":',
        "    raise SystemExit(main())",
    ]
    for anchor in (
        "Verifies, *without running the simulation*, that this machine and this",
        "The checker itself uses only the standard library.  It never starts",
        "    0  all checks pass (warnings allowed unless ``--strict``)",
        "    2  usage error / gazebo-dynamic root not found",
    ):
        assert anchor in text
    imports = [
        line for line in lines
        if line.startswith(("import ", "from "))
    ]
    assert imports == [
        "from __future__ import annotations",
        "import argparse",
        "import importlib.util",
        "import json",
        "import os",
        "import shutil",
        "import subprocess",
        "import sys",
        "import xml.etree.ElementTree as ET",
        "from dataclasses import asdict, dataclass",
        "from pathlib import Path",
        "from typing import Iterable, Optional, Sequence",
    ]
    assert 'PASS, WARN, FAIL = "PASS", "WARN", "FAIL"' in lines
    for name in (
        "REQUIRED_FILES", "REQUIRED_MODULES", "TOOLS", "COLOUR_GROUPS",
        "COLOUR_MIN_COUNT", "EXPECTED_COLOUR",
    ):
        assert f"{name} = " in text or f"{name} = (" in text or f"{name} = {{" in text
    assert re.findall(r"^class (\w+):", text, flags=re.MULTILINE) == ["Check"]
    assert re.findall(r"^def (\w+)\(", text, flags=re.MULTILINE) == [
        "classify_colour", "find_root", "check_files", "check_modules",
        "check_tools", "check_world_validation", "robot_visual_colours",
        "check_colours", "run", "render_text", "build_parser", "main",
    ]
    for anchor in (
        '    parser.add_argument("--root", metavar="DIR",',
        '    parser.add_argument("--json", action="store_true",',
        '    parser.add_argument("--strict", action="store_true",',
        '    parser.add_argument("--no-validate-world", action="store_true",',
        '    parser.add_argument("--allow-unbuilt-plugin", action="store_true",',
        "        return 2",
        "    return 1 if failed else 0",
    ):
        assert anchor in lines
