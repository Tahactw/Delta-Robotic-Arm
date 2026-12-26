"""Strict JSON audit: no NaN/Infinity, no duplicate keys (#352). Read-only."""
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PINNED = {
    "gazebo-dynamic/hardware_interface.json",
    "gazebo-dynamic/results/pid_compare.json",
    "gazebo-dynamic/results/pid_pd/pid_vs_pd.json",
    "gazebo-dynamic/results/run_result.json",
    "gazebo-dynamic/results/run_result_seed42.json",
    "gazebo-dynamic/results/run_result_seed7.json",
}


def strict_parse(text):
    def no_constant(name):
        raise ValueError(f"non-standard JSON constant: {name}")

    def no_duplicates(pairs):
        obj = {}
        for k, v in pairs:
            if k in obj:
                raise ValueError(f"duplicate JSON key: {k}")
            obj[k] = v
        return obj

    return json.loads(text, parse_constant=no_constant,
                      object_pairs_hook=no_duplicates)


def errors(text):
    try:
        data = strict_parse(text)
    except ValueError as e:
        return [str(e)]
    if not isinstance(data, dict):
        return ["top level is not an object"]
    return []


class StrictJson(unittest.TestCase):
    def test_tracked_set_pinned_and_clean(self):
        found = {str(p.relative_to(ROOT)) for p in ROOT.rglob("*.json")
                 if ".git" not in p.parts}
        self.assertEqual(found, PINNED)
        for rel in sorted(PINNED):
            self.assertEqual(errors((ROOT / rel).read_text()), [], rel)

    def test_mutations_fail(self):
        self.assertTrue(errors('{"a": NaN}'))
        self.assertTrue(errors('{"a": Infinity}'))
        self.assertTrue(errors('{"a": -Infinity}'))
        self.assertTrue(errors('{"a": 1, "a": 2}'))
        self.assertTrue(errors('{"a": {"b": 1, "b": 2}}'))
        self.assertTrue(errors('[1, 2, 3]'))


if __name__ == "__main__":
    unittest.main()
