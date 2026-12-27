"""Exact static contract for scripts/spin_decay.py (Delta #734).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/AST only, never import source.
"""
import ast, hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "scripts/spin_decay.py"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 7328, len(b)
    assert hashlib.sha256(b).hexdigest() == "114712b2dadf19c442ded6d9c0103f4ac96a510638e37c841d88e0f486d4997f"
    lines = b.decode().splitlines()
    assert len(lines) == 159, len(lines)
    assert lines[0] == "#!/usr/bin/env python3"
    assert lines[-2] == 'if __name__ == "__main__":'
    assert lines[-1] == "    sys.exit(main(sys.argv))"
    tree = ast.parse(b.decode())
    assert [n.name for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef))] == ["_f", "analyze", "main"]

if __name__ == "__main__":
    test_contract()
    print("PASS spin_decay exact contract")
