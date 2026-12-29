"""3799 pid_compare.py identifier-length distribution/roots vs documented
identifier-length anchors parity (static). AST/text only; target never
imported/executed. Identifiers = ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name, ast.Attribute.attr
(every occurrence). Documented set: identifier-length anchors in
repo Markdown (none) plus paired-doc value anchors.
"""
import ast,collections,pathlib,re,statistics
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text()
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
    assert len(IDS)==450
    assert len(set(IDS))==134
    assert sum(LENS)==1862
    assert max(LENS)==19
    assert statistics.median(LENS)==3.0
    assert KINDS=={'Attribute': 63, 'FunctionDef': 5, 'Name': 374, 'arg': 8}
def test_length_buckets_histogram():
    assert HIST=={1: 104, 2: 46, 3: 79, 4: 87, 5: 32, 6: 18, 7: 28, 8: 18, 9: 3, 10: 9, 11: 2, 12: 7, 13: 5, 14: 6, 16: 3, 17: 2, 19: 1}
    assert sum(HIST.values())==450
def test_longest_roots_singletons_top():
    assert sorted({x for x in IDS if len(x)==max(LENS)})==['saturation_fraction']
    assert [k for k,v in HIST.items() if v==1]==[19]
    assert sorted(collections.Counter(IDS).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[('r', 18), ('rows', 18), ('x', 18), ('_', 15), ('p', 12), ('axes', 9), ('col', 9), ('path', 9), ('t', 9), ('len', 8)]
def test_absent_lengths_pinned_zero():
    for k in [15, 18, 20]:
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
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp \u00b10.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
