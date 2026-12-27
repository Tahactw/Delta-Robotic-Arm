"""Exact static contract for scripts/control.py (Delta #773).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/AST only, never import source.
"""
import ast, hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "scripts/control.py"
DEFS = ["_require_finite", "SCurveProfile", "move_duration", "PathSegment",
        "FeedforwardParams", "gravity_inertia_feedforward", "TorqueController",
        "BacklashCompensator", "DropPlanner", "PhaseLogger", "ActuatorModel"]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 22359, len(b)
    assert hashlib.sha256(b).hexdigest() == "abc4b71020177139e41fd1ed4250a9fd7838fadaece1cf18bee7c7239b40ca3f"
    lines = b.decode().splitlines()
    assert len(lines) == 488, len(lines)
    assert lines[0] == '"""Control upgrade for the Delta pick-and-place robot (issue #5, Agent 2).'
    assert lines[-1] == "        return list(applied)"
    assert '__main__' not in b.decode()
    tree = ast.parse(b.decode())
    assert [n.name for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef))] == DEFS

if __name__ == "__main__":
    test_contract()
    print("PASS control exact contract")
