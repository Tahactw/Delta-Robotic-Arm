"""Static audit of scripts/fleet_metrics.py (#237). Agent 2.

Verdict on main cd37d04: defect is real. Line 2 opens a triple-quote
docstring that is never closed, so lines 3-12 (imports and code) sit
inside the string and the file does not parse. This test documents
that exact defect; fixing the script is Dash's call after this report.
When the docstring is closed, update this test to assert a clean parse
with top-level structure instead.
"""
import ast
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "fleet_metrics.py"


class FleetMetricsStatic(unittest.TestCase):
    def test_unterminated_docstring_defect_documented(self):
        text = SCRIPT.read_text()
        lines = text.splitlines()
        self.assertTrue(lines[1].startswith('"""'))
        self.assertEqual(text.count('"""'), 1)
        with self.assertRaises(SyntaxError):
            ast.parse(text)


if __name__ == "__main__":
    unittest.main()
