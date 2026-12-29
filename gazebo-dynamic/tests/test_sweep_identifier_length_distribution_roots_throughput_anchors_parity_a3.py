"""3801 sweep.py identifier-length distribution/roots vs documented
identifier-length anchors parity (static). AST/text only; target never
imported/executed. Identifiers = ast.Name.id, ast.arg.arg,
FunctionDef/AsyncFunctionDef/ClassDef .name, ast.Attribute.attr
(every occurrence). Documented set: identifier-length anchors in
repo Markdown (none) plus paired-doc value anchors.
"""
import ast,collections,pathlib,re,statistics
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text()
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
    assert len(IDS)==415
    assert len(set(IDS))==102
    assert sum(LENS)==2055
    assert max(LENS)==21
    assert statistics.median(LENS)==4
    assert KINDS=={'Attribute': 94, 'FunctionDef': 6, 'Name': 296, 'arg': 19}
def test_length_buckets_histogram():
    assert HIST=={1: 20, 2: 40, 3: 71, 4: 112, 5: 34, 6: 45, 7: 22, 8: 30, 9: 15, 10: 8, 11: 1, 12: 10, 14: 3, 15: 2, 21: 2}
    assert sum(HIST.values())==415
def test_longest_roots_singletons_top():
    assert sorted({x for x in IDS if len(x)==max(LENS)})==['MAX_CLAIMED_PER_COLOR']
    assert [k for k,v in HIST.items() if v==1]==[11]
    assert sorted(collections.Counter(IDS).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[('args', 18), ('path', 17), ('r', 16), ('str', 16), ('os', 15), ('ap', 13), ('rows', 13), ('belt', 12), ('cubes', 12), ('gap', 12)]
def test_absent_lengths_pinned_zero():
    for k in [13, 16, 17, 18, 19, 20, 22]:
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
    assert DOC.count('cycle 10.36 s/cube')==2
    assert 'MEASURED-VERIFIED 12/12' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
