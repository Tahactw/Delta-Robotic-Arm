"""Exact static contract for scripts/gen_world.py (Delta #765).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/AST only, never import source.
"""
import ast, hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "scripts/gen_world.py"
DEFS = ["v", "quat_z_to", "R_axis", "rpy_from_R", "R_z_to", "mat", "link",
        "box", "cyl", "sph", "robot", "cube", "boxbin", "world"]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 16653, len(b)
    assert hashlib.sha256(b).hexdigest() == "1fa3415f919e51f93bac0ca4265c146dbb06170adb11288881853fecd7f6122a"
    lines = b.decode().splitlines()
    assert len(lines) == 254, len(lines)
    assert lines[0] == "import numpy as np, sys, os"
    assert lines[-1] == '    print("wrote",a.out)'
    tree = ast.parse(b.decode())
    assert [n.name for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef))] == DEFS

if __name__ == "__main__":
    test_contract()
    print("PASS gen_world exact contract")
