"""Exact static contract for scripts/log_triage.py (Delta #726).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/AST only, never import source.
"""
import ast, hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "scripts/log_triage.py"
DEFS = ["DataError", "SeedTriage", "Thresholds", "_parse_finite", "_runs",
        "triage_result_json", "triage_control_log", "classify", "triage_seed",
        "render_text", "_write_fixture", "self_test", "parse_seeds", "main"]

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 19690, len(b)
    assert hashlib.sha256(b).hexdigest() == "1848cffde9de80e44a7772d1c5b68f84b18d7f45d18d53f0e6a56f063f07568e"
    lines = b.decode().splitlines()
    assert len(lines) == 442, len(lines)
    assert lines[0] == "#!/usr/bin/env python3"
    assert lines[-2] == 'if __name__ == "__main__":'
    assert lines[-1] == "    sys.exit(main())"
    assert any(l.startswith("DEFAULT_TORQUE_CAP = 1.40") for l in lines)
    tree = ast.parse(b.decode())
    assert [n.name for n in tree.body if isinstance(n, (ast.FunctionDef, ast.ClassDef))] == DEFS

if __name__ == "__main__":
    test_contract()
    print("PASS log_triage exact contract")
