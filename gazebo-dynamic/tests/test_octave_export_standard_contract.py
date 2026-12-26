"""Static contract: octave-pid-a graphs-A4 export standard (#345).

Pins README-A4.md standard vs delta_export_png.m constants vs
check_png_export.py floor (deliberately below the standard), plus the
documented audit of gazebo-dynamic/results/pid_compare.png.
Stdlib text/AST parsing only; Octave is not run and the checker is
not imported.
"""
import ast
import re
import struct
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
A4 = ROOT / "octave-pid-a" / "graphs-A4"
README = A4 / "README-A4.md"
HELPER = A4 / "delta_export_png.m"
CHECKER = A4 / "check_png_export.py"
AUDIT_PNG = ROOT / "gazebo-dynamic" / "results" / "pid_compare.png"

STD_W, STD_H, STD_DPI = 3000, 1875, 300


def const_value(node):
    if isinstance(node, ast.Constant):
        return node.value
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Mult):
        return const_value(node.left) * const_value(node.right)
    raise ValueError("not a constant")


def constants(text):
    out = {}
    for node in ast.parse(text).body:
        if not isinstance(node, ast.Assign) or len(node.targets) != 1:
            continue
        target = node.targets[0]
        try:
            if isinstance(target, ast.Name):
                out[target.id] = const_value(node.value)
            elif isinstance(target, ast.Tuple):
                for elt, val in zip(target.elts, node.value.elts):
                    if isinstance(elt, ast.Name):
                        out[elt.id] = const_value(val)
        except (ValueError, AttributeError):
            continue
    return out


def errors(readme, helper, checker, png):
    errs = []
    flat = re.sub(r"\s+", " ", readme)
    for phrase in ("white background", "10 x 6.25 in", "300 dpi",
                   ">= 3000 x 1875 px", "DejaVu Sans >= 11 pt",
                   "grid alpha 0.25", "linewidth >= 1.8",
                   "Titles <= ~85 chars per line",
                   "Legend entries exactly `PD` / `PID`"):
        if phrase not in flat:
            errs.append(f"README-A4 standard phrase missing: {phrase!r}")
    for phrase in ('"papersize", [10, 6.25]', '"paperposition", [0, 0, 10, 6.25]',
                   '"-r300"', '"color", "white"', '"fontname", "DejaVu Sans"',
                   '"fontsize", 11', 'xlabel (ax, xlabel_text, "fontsize", 12)',
                   'ylabel (ax, ylabel_text, "fontsize", 12)',
                   'title (ax, title_text, "fontsize", 13',
                   '"gridalpha", 0.25', "length (title_text) > 85"):
        if phrase not in helper:
            errs.append(f"delta_export_png.m constant missing: {phrase!r}")
    floor = constants(checker)
    expected = {"MIN_W": 1600, "MIN_H": 1000, "MIN_DPI": 200,
                "MIN_BYTES": 10240}
    for name, value in expected.items():
        if floor.get(name) != value:
            errs.append(f"checker {name}={floor.get(name)} != {value}")
    if not (floor.get("MIN_W", 0) < STD_W and floor.get("MIN_H", 0) < STD_H
            and floor.get("MIN_DPI", 0) < STD_DPI):
        errs.append("checker floor must stay strictly below the standard")
    audit = re.search(r"pid_compare\.png` \(main\): (\d+) x (\d+) px, "
                      r"~(\d+) dpi, ([\d,]+) B", flat)
    if not audit:
        errs.append("README-A4 audit line for pid_compare.png not found")
        return errs
    doc_w, doc_h, _doc_dpi, doc_bytes = audit.groups()
    if int(doc_bytes.replace(",", "")) != len(png):
        errs.append(f"audit size {doc_bytes} B != file {len(png)} B")
    if png[:8] != b"\x89PNG\r\n\x1a\n" or png[12:16] != b"IHDR":
        errs.append("pid_compare.png is not a PNG with IHDR first")
        return errs
    width, height = struct.unpack(">II", png[16:24])
    if (width, height) != (int(doc_w), int(doc_h)):
        errs.append(f"PNG dims {width}x{height} != audit {doc_w}x{doc_h}")
    if not (width < STD_W and height < STD_H):
        errs.append("audited PNG must stay below the export standard")
    if not (width < expected["MIN_W"] and height < expected["MIN_H"]):
        errs.append("audited PNG dims inconsistent with documented FAIL")
    if "checker reports FAIL" not in flat:
        errs.append("README-A4 must keep the checker FAIL explicit")
    return errs


class OctaveExportStandardContract(unittest.TestCase):
    def setUp(self):
        self.readme = README.read_text()
        self.helper = HELPER.read_text()
        self.checker = CHECKER.read_text()
        self.png = AUDIT_PNG.read_bytes()

    def check(self, readme=None, helper=None, checker=None):
        return errors(readme or self.readme, helper or self.helper,
                      checker or self.checker, self.png)

    def test_octave_export_standard_contract(self):
        self.assertEqual(self.check(), [])

    def test_mutations_fail(self):
        self.assertTrue(self.check(helper=self.helper.replace("-r300", "-r150")))
        self.assertTrue(self.check(
            helper=self.helper.replace('"papersize", [10, 6.25]',
                                       '"papersize", [10, 5]')))
        self.assertTrue(self.check(checker=self.checker.replace(
            "1600, 1000, 200", "3000, 1875, 300")))


if __name__ == "__main__":
    unittest.main()
