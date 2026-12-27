"""Exact static contract for scripts/scenario.py (Delta #756).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/AST only, never import source.
"""
import ast, hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "scripts/scenario.py"
DEFS = ["_f", "_i", "ik_angles", "reachable", "Scenario", "analytic_point"]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 22164, len(b)
    assert hashlib.sha256(b).hexdigest() == "5787decef08f5bab77a817da2e05853f16da7e1a8f1d6269a9359934ad30bfbb"
    lines = b.decode().splitlines()
    assert len(lines) == 489, len(lines)
    assert lines[0] == "#!/usr/bin/env python3"
    assert lines[-1] == "    }"
    assert '__main__' not in b.decode()
    tree = ast.parse(b.decode())
    assert [n.name for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef))] == DEFS

if __name__ == "__main__":
    test_contract()
    print("PASS scenario exact contract")
