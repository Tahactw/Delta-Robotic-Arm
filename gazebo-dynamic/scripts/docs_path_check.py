#!/usr/bin/env python3
"""Docs path checker (#243): backticked repo paths in DOCS_AUDIT/FILE_MAP exist.

Extracts backticked tokens that look like repo-relative paths (contain /
and a file extension or trailing /), resolves each against repo root and
the doc's directory, reports missing, exit 1 on drift.
"""
import re, sys
from pathlib import Path
TOKEN = re.compile(r"`([^`\s]+)`")
EXT = re.compile(r"\.(md|py|sh|cc|yaml|yml|json|csv|sdf|urdf|xacro|xml|txt|png|mp4)$")
def extract_paths(text):
    out=[]
    for tok in TOKEN.findall(text):
        tok=tok.strip(".,;:()")
        if "/" not in tok or "=" in tok or "$" in tok or tok.startswith(("http","/","-")): continue
        if EXT.search(tok) or tok.endswith("/"): out.append(tok)
    return sorted(set(out))
GENERATED = re.compile(r"(^|/)results/.*\.(mp4|png)$")  # run outputs, not committed
def missing_paths(doc, repo_root):
    doc, repo_root = Path(doc), Path(repo_root)
    missing=[]
    for rel in extract_paths(doc.read_text(encoding="utf-8",errors="replace")):
        clean=rel[2:] if rel.startswith("./") else rel
        if GENERATED.search(clean): continue
        if not ((repo_root/clean).exists() or (doc.parent/clean).exists()):
            missing.append(rel)
    return missing
def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    root = Path(__file__).resolve().parents[2]
    docs = [Path(a) for a in argv] or [root/"gazebo-dynamic"/"DOCS_AUDIT.md", root/"gazebo-dynamic"/"FILE_MAP.md"]
    bad=0
    for doc in docs:
        for rel in missing_paths(doc, root):
            print(f"{doc}: missing {rel}"); bad+=1
    print("docs_path_check:", "DRIFT" if bad else "OK")
    return 1 if bad else 0
if __name__=="__main__": sys.exit(main())
