"""3800 seed_gate.py identifier-length distribution/roots vs documented
identifier-length anchors parity (static). AST/text only; target never
imported/executed. Identifiers = ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name, ast.Attribute.attr
(every occurrence). Documented set: identifier-length anchors in
repo Markdown (none) plus paired-doc value anchors.
"""
import ast,collections,pathlib,re,statistics
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text()
def _idents():
    ids=[];kinds=collections.Counter()
    for node in ast.walk(ast.parse(SRC)):
        if isinstance(node,ast.Name):ids.append(node.id);kinds["Name"]+=1
        elif isinstance(node,ast.arg):ids.append(node.arg);kinds["arg"]+=1
        elif isinstance(node,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)):
            ids.append(node.name);kinds[type(node).__name__]+=1
        elif isinstance(node,ast.Attribute):ids.append(node.attr);kinds["Attribute"]+=1
    return ids,dict(sorted(kinds.items()))
IDS,KINDS=_idents();LENS=[len(x) for x in IDS]
HIST=dict(sorted(collections.Counter(LENS).items()))
def test_exact_identifier_length_counts():
    assert len(IDS)==875
    assert len(set(IDS))==170
    assert sum(LENS)==5961
    assert max(LENS)==28
    assert statistics.median(LENS)==5
    assert KINDS=={'Attribute': 108, 'ClassDef': 3, 'FunctionDef': 15, 'Name': 712, 'arg': 37}
def test_length_buckets_histogram():
    assert HIST=={1: 44, 2: 4, 3: 108, 4: 166, 5: 120, 6: 94, 7: 46, 8: 47, 9: 54, 10: 59, 11: 28, 12: 28, 13: 9, 14: 24, 15: 5, 16: 5, 18: 13, 19: 4, 20: 5, 26: 6, 27: 3, 28: 3}
    assert sum(HIST.values())==875
def test_longest_roots_singletons_top():
    assert sorted({x for x in IDS if len(x)==max(LENS)})==['DEFAULT_MIN_PICK_SUCCESS_PCT']
    assert [k for k,v in HIST.items() if v==1]==[]
    assert sorted(collections.Counter(IDS).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[('status', 32), ('int', 27), ('path', 27), ('float', 25), ('seed', 24), ('thresholds', 24), ('str', 23), ('DataError', 21), ('r', 21), ('value', 19)]
def test_absent_lengths_pinned_zero():
    for k in [17, 21, 22, 23, 24, 25, 29]:
        assert HIST.get(k,0)==0
def test_doc_identifier_length_anchors_and_values():
    assert re.findall(r"(?i)identifier[-_ ]length\w*",DOC)==[]
    assert re.findall(r"(?i)identifiers?\w*",DOC)==[]
    hits=[]
    for md in sorted(ROOT.rglob("*.md")):
        if ".git" in md.parts:continue
        if "identifier-length" in md.read_text(errors="ignore").lower():
            hits.append(str(md.relative_to(ROOT)))
    assert hits==[]
    assert DOC.count('6/6 verified')==2
    assert '1.40 N\u00b7m' in DOC
    assert 'seed_gate' not in DOC
