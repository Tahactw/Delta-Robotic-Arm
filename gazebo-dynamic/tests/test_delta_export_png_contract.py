"""Static contract: delta_export_png.m export standard (#563). Text only."""
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FILE = ROOT / "octave-pid-a" / "graphs-A4" / "delta_export_png.m"
ANCHORS = [
    "function delta_export_png (fig, filename)",
    "function delta_style_axes (ax, xlabel_text, ylabel_text, title_text)",
    "10x6.25 in at 300 dpi (>=3000x1875 px)",
    '"papersize", [10, 6.25]',
    '"paperposition", [0, 0, 10, 6.25]',
    '"fontsize", 11, "fontname", "DejaVu Sans"',
    'print (fig, filename, "-dpng", "-r300")',
    "filename must end in .png",
    '"gridalpha", 0.25',
    "length (title_text) > 85",
    '"fontsize", 13, "fontweight", "bold"',
]


def check(text):
    return [f"anchor {a!r} missing" for a in ANCHORS if a not in text]


class TestDeltaExportPngContract(unittest.TestCase):
    def setUp(self):
        self.text = FILE.read_text()

    def test_contract(self):
        self.assertEqual(check(self.text), [])

    def test_mutations_fail(self):
        self.assertTrue(check(self.text.replace('"-r300"', '"-r150"')))
        self.assertTrue(check(self.text.replace("[10, 6.25]", "[8, 5]")))


if __name__ == "__main__":
    unittest.main()
