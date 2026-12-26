"""AST audit of Python execution surface in non-test sources (#349).

Parses only; never imports or executes audited modules.
"""
import ast
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FORBIDDEN_CALLS = {"eval", "exec", "compile", "__import__"}
FORBIDDEN_IMPORTS = {"pickle", "marshal", "shelve"}


def sources(root):
    return sorted(p for p in root.rglob("*.py")
                  if ".git" not in p.parts and "tests" not in p.parts)


def errors(text, name="<src>"):
    errs = []
    try:
        tree = ast.parse(text)
    except SyntaxError as e:
        return [f"{name}: does not parse: {e}"]
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                if a.name.split(".")[0] in FORBIDDEN_IMPORTS:
                    errs.append(f"{name}: forbidden import {a.name}")
        if isinstance(node, ast.ImportFrom) and node.module:
            if node.module.split(".")[0] in FORBIDDEN_IMPORTS:
                errs.append(f"{name}: forbidden import {node.module}")
        if isinstance(node, ast.Call):
            f = node.func
            if isinstance(f, ast.Name) and f.id in FORBIDDEN_CALLS:
                errs.append(f"{name}: bare {f.id}() call")
            if isinstance(f, ast.Attribute) and isinstance(f.value, ast.Name):
                if f.value.id == "os" and f.attr in ("system", "popen"):
                    errs.append(f"{name}: os.{f.attr}() call")
                if f.value.id == "subprocess":
                    if not node.args or not isinstance(node.args[0], ast.List):
                        errs.append(f"{name}: subprocess.{f.attr} first arg not a list literal")
            for kw in node.keywords:
                if kw.arg == "shell" and isinstance(kw.value, ast.Constant) \
                        and kw.value.value is True:
                    errs.append(f"{name}: shell=True")
    return errs


class ExecSurface(unittest.TestCase):
    def test_tree_clean(self):
        files = sources(ROOT)
        self.assertGreater(len(files), 20)
        all_errs = []
        for p in files:
            all_errs += errors(p.read_text(), str(p.relative_to(ROOT)))
        self.assertEqual(all_errs, [])

    def test_mutations_fail(self):
        self.assertTrue(errors("eval('1')"))
        self.assertTrue(errors("import os\nos.system('ls')"))
        self.assertTrue(errors("import subprocess\nsubprocess.run(['ls'], shell=True)"))
        self.assertTrue(errors("import pickle"))
        self.assertTrue(errors("import subprocess\nsubprocess.run('ls')"))

    def test_re_compile_allowed(self):
        self.assertEqual(errors("import re\nre.compile('x')"), [])


if __name__ == "__main__":
    unittest.main()
