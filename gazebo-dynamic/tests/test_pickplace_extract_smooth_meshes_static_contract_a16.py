"""Static AST contract for pickplace/scripts/extract_smooth_meshes.py (Delta #483).
Agent 16, 2026-12-27 EET (Cairo). Legacy bound: pins legacy script as-is;
does not endorse meshes/parameters/output as canonical/verified/current.
Never imports or executes the source.
"""
import ast, hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[2] / "pickplace/scripts/extract_smooth_meshes.py"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 9387, len(b)
    assert hashlib.sha256(b).hexdigest() == "cbceee927708f8a45b6e9900ef04a866e0897dd0ab7a2f8609751bdd9517812a"
    tree = ast.parse(b.decode())
    doc = ast.get_docstring(tree) or ""
    for s in ["local only", "4 mm", "0.9 rad", "0.6 mm", "0.25 rad",
              "crease split at 45 deg", "models/DeltaFixed/meshes/*.obj"]:
        assert s in doc, s
    imports = []
    for n in tree.body:
        if isinstance(n, ast.Import):
            imports += [a.name for a in n.names]
        elif isinstance(n, ast.ImportFrom):
            imports.append(n.module)
    assert imports[:5] == ["math", "os", "sys", "time", "numpy"], imports
    assert all(m.startswith("OCP.") for m in imports[5:]), imports
    assert len(imports) == 18, imports
    funcs = [n.name for n in tree.body if isinstance(n, ast.FunctionDef)]
    assert funcs == ["params_for", "load_components", "gz", "arm_index",
                     "origins", "write_obj_smooth", "main"], funcs

if __name__ == "__main__":
    test_contract()
    print("PASS extract_smooth_meshes static contract")
