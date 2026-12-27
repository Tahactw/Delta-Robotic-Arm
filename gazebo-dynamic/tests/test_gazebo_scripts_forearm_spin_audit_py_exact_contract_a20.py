"""Exact static contract for gazebo-dynamic/scripts/forearm_spin_audit.py.

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never imports/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = (
    pathlib.Path(__file__).resolve().parents[1]
    / "scripts" / "forearm_spin_audit.py"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 19688
    assert hashlib.sha256(data).hexdigest() == (
        "6d4b51c4697ad27b1f70cb4a6ca81c710f746589db39dab52445229d6c23577a"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 449
    assert lines[0] == "#!/usr/bin/env python3"
    assert lines[1] == (
        '"""Forearm axial-rotation (spin) audit for the Delta Gazebo model.'
    )
    assert lines[-2:] == [
        'if __name__ == "__main__":',
        "    raise SystemExit(main())",
    ]
    imports = [
        line for line in lines
        if line.startswith(("import ", "from "))
    ]
    assert imports == [
        "from __future__ import annotations",
        "import argparse",
        "import csv",
        "import json",
        "import math",
        "import sys",
        "import tempfile",
        "import xml.etree.ElementTree as ET",
        "from dataclasses import asdict, dataclass, field",
        "from pathlib import Path",
        "from typing import Iterable, Optional, Sequence",
    ]
    for anchor in (
        'EXPECTED_RODS = [f"rod{i}_{j}" for i in range(3) for j in range(2)]',
        "TORQUE_CAP = 1.40",
    ):
        assert anchor in lines
    definitions = re.findall(
        r"^(?:def|class) (\w+)", text, flags=re.MULTILINE
    )
    assert definitions == [
        "DataError", "RodAudit", "SeedEvidence", "_floats", "audit_world",
        "audit_plugin", "verdict_text", "seed_evidence", "render_text",
        "_synthetic_sdf", "run_self_test", "build_parser", "main",
    ]
    for anchor in (
        '    parser.add_argument("sdf", nargs="?",',
        '    parser.add_argument("--plugin", help="DeltaControl.cc path "',
        '    parser.add_argument("--results", help="results dir with seed logs "',
        '    parser.add_argument("--json", action="store_true", help="Emit JSON.")',
        '    parser.add_argument("--self-test", action="store_true",',
        "        return 2",
        "    return 1 if problems else 0",
    ):
        assert anchor in lines
