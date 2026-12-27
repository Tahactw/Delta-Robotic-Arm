"""Exact static contract for scripts/sweep.py (Delta #736).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/AST only, never import source.
"""
import ast, hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "scripts/sweep.py"
DEFS = ["write_csv", "analytic", "preflight_point", "run_point", "gazebo", "main"]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 10280, len(b)
    assert hashlib.sha256(b).hexdigest() == "4bb26af5169212f7b913877a01a93ca79334bdbf38b17dc0dc535164c2706348"
    lines = b.decode().splitlines()
    assert len(lines) == 231, len(lines)
    assert lines[0] == "#!/usr/bin/env python3"
    assert lines[-2] == 'if __name__ == "__main__":'
    assert lines[-1] == "    sys.exit(main())"
    tree = ast.parse(b.decode())
    assert [n.name for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef))] == DEFS

if __name__ == "__main__":
    test_contract()
    print("PASS sweep exact contract")
