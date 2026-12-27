"""Exact static contract for scripts/seed_gate.py (Delta #748).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/AST only, never import source.
"""
import ast, hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "scripts/seed_gate.py"
DEFS = ["DataError", "SeedResult", "Thresholds", "_require_int", "load_run_result",
        "_parse_finite", "load_control_log", "evaluate_seed", "evaluate",
        "render_text", "_write_fixture", "run_self_test", "parse_seeds",
        "build_parser", "main"]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 18266, len(b)
    assert hashlib.sha256(b).hexdigest() == "50d622dd1e70e60325593668f065862fcfd99f95f57d9b1434ba1fab72743c29"
    lines = b.decode().splitlines()
    assert len(lines) == 422, len(lines)
    assert lines[0] == "#!/usr/bin/env python3"
    assert lines[-2] == 'if __name__ == "__main__":'
    assert lines[-1] == "    raise SystemExit(main())"
    tree = ast.parse(b.decode())
    assert [n.name for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef))] == DEFS

if __name__ == "__main__":
    test_contract()
    print("PASS seed_gate exact contract")
