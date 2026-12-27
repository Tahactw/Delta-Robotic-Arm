"""control.py vs main.py phase/state string pin (#1011, Agent 1).

Static only: AST-parse gazebo-dynamic/scripts/control.py and
gazebo-dynamic/scripts/main.py; never import or execute either.
Pins current agreement/divergence exactly; harmonizes nothing.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "gazebo-dynamic" / "scripts"

# Status argument position in main.py's phase-driving calls.
STATUS_ARG = {"record": 0, "move": 2, "dwell": 1}


def _tree(name):
    return ast.parse((SCRIPTS / name).read_text(encoding="utf-8"))


def _strings(tree):
    return {n.value for n in ast.walk(tree)
            if isinstance(n, ast.Constant) and isinstance(n.value, str)}


def _status_literals(tree):
    """Literal/template status values passed to record/move/dwell,
    in source order; pass-through Name arguments are skipped."""
    out = []
    calls = [n for n in ast.walk(tree) if isinstance(n, ast.Call)
             and isinstance(n.func, ast.Name)
             and n.func.id in STATUS_ARG]
    for call in sorted(calls, key=lambda c: (c.lineno, c.col_offset)):
        arg = call.args[STATUS_ARG[call.func.id]]
        if isinstance(arg, ast.Constant) and isinstance(arg.value, str):
            out.append(arg.value)
        elif isinstance(arg, ast.JoinedStr):
            out.append("".join(
                v.value if isinstance(v, ast.Constant) else "{color}"
                for v in arg.values))
    return out


class ControlMainPhaseStringParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.control_tree = _tree("control.py")
        cls.main_tree = _tree("main.py")

    def test_main_phase_string_set(self):
        # The full phase vocabulary main.py drives, in source order:
        # fixed phases plus per-colour templated phases.
        self.assertEqual(_status_literals(self.main_tree), [
            "starting", "tracking", "to {color}", "descend {color}",
            "grip {color}", "lift {color}", "carry {color}",
            "place {color}", "release {color}", "home", "done",
        ])

    def test_control_defines_no_phase_strings(self):
        # Divergence, pinned as-is: control.py enumerates none of
        # main.py's phase names -- PhaseLogger keys its summary by
        # whatever phase string the caller passes in.
        phases = {"starting", "tracking", "to", "descend", "grip",
                  "lift", "carry", "place", "release", "home", "done"}
        self.assertEqual(phases & _strings(self.control_tree), set())
        self.assertEqual(phases & _strings(self.main_tree),
                         {"starting", "tracking", "home", "done"})

    def test_phase_logger_accepts_arbitrary_phase(self):
        logger = next(n for n in self.control_tree.body
                      if isinstance(n, ast.ClassDef)
                      and n.name == "PhaseLogger")
        record = next(n for n in logger.body
                      if isinstance(n, ast.FunctionDef)
                      and n.name == "record")
        self.assertEqual([a.arg for a in record.args.args],
                         ["self", "phase", "torque", "closure_error",
                          "tracking_error"])
        self.assertEqual([d.value for d in record.args.defaults],
                         [None, None])
        # Summary entry keys are metric names, not phase names.
        summary = next(n for n in logger.body
                       if isinstance(n, ast.FunctionDef)
                       and n.name == "summary")
        keys = {k.value for n in ast.walk(summary)
                if isinstance(n, ast.Dict) for k in n.keys
                if isinstance(k, ast.Constant)}
        self.assertEqual(keys, {"samples", "saturated",
                                "max_abs_torque", "max_closure_error",
                                "max_tracking_error"})

    def test_phase_topic_only_in_main(self):
        # main.py publishes phases on /delta/phase via set_phase();
        # control.py has no such topic string.
        self.assertIn("/delta/phase", _strings(self.main_tree))
        self.assertNotIn("/delta/phase", _strings(self.control_tree))
        set_phase = next(n for n in self.main_tree.body
                         if isinstance(n, ast.FunctionDef)
                         and n.name == "set_phase")
        self.assertEqual([a.arg for a in set_phase.args.args],
                         ["status"])


if __name__ == "__main__":
    unittest.main()
