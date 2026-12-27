"""Exact static contract for gazebo-dynamic/scripts/closure_report.py (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never imports/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = (
    pathlib.Path(__file__).resolve().parents[1]
    / "scripts" / "closure_report.py"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 6146
    assert hashlib.sha256(data).hexdigest() == (
        "d3e91674f6622ef2a7cefb875d98e93fc4789261d1a47f554565edf80772eaf9"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 187
    assert lines[0] == "#!/usr/bin/env python3"
    assert lines[1] == (
        '"""Closure-error report for the Delta Gazebo dynamic simulation.'
    )
    assert lines[23] == '"""'
    assert lines[-2:] == [
        'if __name__ == "__main__":',
        "    sys.exit(main())",
    ]
    for anchor in (
        "``closure_mm`` column: mean, p95, max, and threshold breaches.",
        "spring-damper penalty constraints, not hard joints, so a small closure",
        "    0  every sample is at or below the fail threshold",
        "    1  at least one sample breaches the fail threshold",
        "    2  no usable data (missing file, missing column, or empty column)",
        "    python3 scripts/closure_report.py --warn-mm 1 --fail-mm 3",
        "With no CSV arguments, the tool reads ``../results/control_log*.csv``",
    ):
        assert anchor in text
    imports = [
        line for line in lines
        if line.startswith(("import ", "from __future__"))
    ]
    assert imports == [
        "from __future__ import annotations",
        "import argparse",
        "import csv",
        "import glob",
        "import hashlib",
        "import math",
        "import os",
        "import re",
        "import sys",
    ]
    assert 'COLUMN = "closure_mm"' in lines
    assert re.findall(r"^def (\w+)\((.*)\)", text, flags=re.MULTILINE) == [
        ("percentile", "values: list[float], pct: float"),
        ("summarize", "values: list[float], thresholds: list[float]"),
        ("seed_label", "path: str"),
        ("read_closure", "path: str"),
        ("file_digest", "path: str"),
        ("report", "paths: list[str], warn_mm: float, fail_mm: float"),
        ("self_test", ""),
        ("default_paths", ""),
        ("main", "argv: list[str] | None = None"),
    ]
    assert re.findall(
        r'^        "(\w+)":', text, flags=re.MULTILINE
    ) == ["n", "mean", "p95", "max", "breaches"]
    for anchor in (
        '        raise ValueError("percentile of empty data")',
        "    rank = (pct / 100.0) * (len(ordered) - 1)",
        "            t: sum(1 for v in values if v > t) for t in thresholds",
        '    match = re.search(r"seed(\\d+)", os.path.basename(path))',
        "        if reader.fieldnames is None or COLUMN not in reader.fieldnames:",
        '        raise ValueError(f"{path}: \'{COLUMN}\' column is empty")',
        "    digest = hashlib.md5()",
        "        for chunk in iter(lambda: handle.read(65536), b\"\"):",
        "    thresholds = sorted({warn_mm, fail_mm})",
        "        if digest in seen:",
        '        print(f"RESULT: FAIL max closure {worst:.4f}mm > {fail_mm:g}mm")',
        '    print(f"RESULT: PASS max closure {worst:.4f}mm <= {fail_mm:g}mm")',
        "    values = [0.0, 0.5, 1.0, 2.0, 4.0]",
        "    assert stats[\"breaches\"] == {1.0: 2, 3.0: 1}",
        '    pattern = os.path.join(here, "..", "results", "control_log*.csv")',
        "    return sorted(glob.glob(pattern))",
        '    parser.add_argument("csv", nargs="*", help="control_log CSV files")',
        '    parser.add_argument("--warn-mm", type=float, default=1.0)',
        '    parser.add_argument("--fail-mm", type=float, default=3.0)',
        '    parser.add_argument("--self-test", action="store_true")',
        '        print("error: no control_log*.csv files found", file=sys.stderr)',
        "    except (OSError, ValueError) as exc:",
    ):
        assert anchor in lines
