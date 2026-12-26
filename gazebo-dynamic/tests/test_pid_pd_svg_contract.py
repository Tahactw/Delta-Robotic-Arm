"""Static contract: results/pid_pd SVG trio (#520). Analytic only."""
import math
import re
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DIR = ROOT / "gazebo-dynamic" / "results" / "pid_pd"
EXPECT = {
    "error.svg": ("Tracking error (analytic)", "err (rad)"),
    "response.svg": ("Joint step response (analytic)", "q (rad)"),
    "torque.svg": ("Torque (analytic)", "tau (N*m)"),
}


def check(text, title, ylabel):
    errors = []
    try:
        root = ET.fromstring(text)
    except ET.ParseError as exc:
        return [f"XML: {exc}"]
    if not root.tag.endswith("svg"):
        errors.append("root not svg")
    if root.get("width") != "720" or root.get("height") != "360":
        errors.append(f"canvas {root.get('width')}x{root.get('height')} != 720x360")
    texts = [el.text for el in root.iter() if el.tag.endswith("text")]
    for want in [title, ylabel, "t (s)"]:
        if want not in texts:
            errors.append(f"label {want!r} missing")
    lines = [el for el in root.iter() if el.tag.endswith("polyline")]
    if not lines:
        errors.append("no polyline")
    for line in lines:
        for pair in line.get("points", "").split():
            try:
                x, y = (float(v) for v in pair.split(","))
            except ValueError:
                errors.append(f"bad point {pair}")
                continue
            if not (math.isfinite(x) and math.isfinite(y)
                    and 0 <= x <= 720 and 0 <= y <= 360):
                errors.append(f"point {pair} outside canvas")
    for ref in re.findall(r'(?:href|src)="([^"]+)"', text):
        errors.append(f"external reference {ref}")
    if "Gazebo-measured" in text:
        errors.append("analytic SVG labelled Gazebo-measured")
    return errors


class TestPidPdSvgContract(unittest.TestCase):
    def test_contract(self):
        for name, (title, ylabel) in EXPECT.items():
            with self.subTest(name=name):
                self.assertEqual(check((DIR / name).read_text(), title, ylabel), [])

    def test_mutations_fail(self):
        text = (DIR / "error.svg").read_text()
        self.assertTrue(check(text.replace('width="720"', 'width="721"'),
                              *EXPECT["error.svg"]))
        self.assertTrue(check(text.replace("(analytic)", "(Gazebo-measured)"),
                              *EXPECT["error.svg"]))


if __name__ == "__main__":
    unittest.main()
