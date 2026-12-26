"""Static contract: Octave A4 export standard vs helper/checker (#345)."""
import ast
import struct
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
A4 = ROOT / "octave-pid-a" / "graphs-A4"
PNG = ROOT / "gazebo-dynamic" / "results" / "pid_compare.png"


def checker_floors(src):
    tree = ast.parse(src)
    for node in tree.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and \
                isinstance(node.targets[0], ast.Tuple):
            names = [e.id for e in node.targets[0].elts if isinstance(e, ast.Name)]
            if names == ["MIN_W", "MIN_H", "MIN_DPI", "MIN_BYTES"]:
                return [ast.literal_eval(v) if not isinstance(v, ast.BinOp)
                        else eval(compile(ast.Expression(v), "<floor>", "eval"),
                                  {"__builtins__": {}}, {})
                        for v in node.value.elts]
    return None


def check(readme, helper, checker, png_size, png_dims):
    errors = []
    for token in ["10 x 6.25 in", "300 dpi", "3000 x 1875", "grid alpha 0.25",
                  "91,633 B", "checker reports FAIL"]:
        if token not in readme:
            errors.append(f"README missing {token!r}")
    for token in ['"papersize", [10, 6.25]', '"-r300"', '"fontsize", 11',
                  '"fontsize", 12', '"fontsize", 13', '"gridalpha", 0.25',
                  "length (title_text) > 85"]:
        if token not in helper:
            errors.append(f"helper missing {token!r}")
    floors = checker_floors(checker)
    if floors != [1600, 1000, 200, 10240]:
        errors.append(f"checker floors {floors}")
    else:
        if not (floors[0] < 3000 and floors[1] < 1875 and floors[2] < 300):
            errors.append("checker floor not strictly below standard")
    if png_size != 91633:
        errors.append(f"pid_compare.png size {png_size} != 91633")
    if not (png_dims[0] < 3000 and png_dims[1] < 1875):
        errors.append(f"pid_compare.png dims {png_dims} not below standard")
    return errors


class TestOctaveExportStandard(unittest.TestCase):
    def setUp(self):
        self.readme = (A4 / "README-A4.md").read_text()
        self.helper = (A4 / "delta_export_png.m").read_text()
        self.checker = (A4 / "check_png_export.py").read_text()
        data = PNG.read_bytes()[:24]
        self.assertEqual(data[:8], b"\x89PNG\r\n\x1a\n")
        self.dims = struct.unpack(">II", data[16:24])
        self.size = PNG.stat().st_size

    def test_contract(self):
        self.assertEqual(
            check(self.readme, self.helper, self.checker, self.size, self.dims), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.readme, self.helper.replace("-r300", "-r150"),
                              self.checker, self.size, self.dims))
        self.assertTrue(check(self.readme, self.helper.replace("[10, 6.25]", "[10, 5]"),
                              self.checker, self.size, self.dims))
        self.assertTrue(check(self.readme, self.helper,
                              self.checker.replace("1600, 1000, 200", "3000, 1875, 300"),
                              self.size, self.dims))


if __name__ == "__main__":
    unittest.main()
