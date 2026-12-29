"""3591 sweep.py ast-branch count/roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Branch count =
len(list(ast.iter_child_nodes(node))); documented set is exact
ast-branch anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text()
NODES=list(ast.walk(ast.parse(SRC)))
COUNTS=[len(list(ast.iter_child_nodes(x))) for x in NODES]
HIST=dict(sorted(collections.Counter(COUNTS).items()))
def test_exact_ast_branch_counts():
    assert len(NODES)==1387
    assert sum(c>0 for c in COUNTS)==749
    assert sum(c==0 for c in COUNTS)==638
    assert max(COUNTS)==32
    assert len(HIST)==16
    assert sum(COUNTS)==1386==len(NODES)-1
def test_exact_child_count_histogram():
    assert HIST=={0: 638, 1: 431, 2: 202, 3: 61, 4: 24, 5: 9, 6: 5, 7: 4, 8: 1, 9: 3, 10: 4, 11: 1, 12: 1, 16: 1, 23: 1, 32: 1}
def test_max_child_roots_singletons_top_types():
    assert dict(sorted(collections.Counter(type(x).__name__ for x,c in zip(NODES,COUNTS) if c==max(COUNTS)).items()))=={'Dict': 1}
    assert [k for k,v in HIST.items() if v==1]==[8, 11, 12, 16, 23, 32]
    per={}
    for x,c in zip(NODES,COUNTS):per[type(x).__name__]=max(per.get(type(x).__name__,0),c)
    assert sorted(per.items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[('Dict', 32), ('Module', 23), ('FunctionDef', 16), ('List', 10), ('Try', 10), ('arguments', 10), ('Call', 9), ('Tuple', 6), ('JoinedStr', 5), ('For', 4)]
def test_absent_child_counts_pinned_zero():
    for k in [13, 14, 15, 17, 18, 19, 20, 21, 22, 24, 25, 26, 27, 28, 29, 30, 31]:
        assert HIST.get(k,0)==0
    assert HIST.get(33,0)==0
def test_doc_ast_branch_anchors_and_values():
    assert re.findall(r'(?i)ast[-_ ]branch\w*',DOC)==[]
    assert re.findall(r'(?i)branch\w*',DOC)==[]
    assert 'sweep ast-branch' not in DOC.lower()
    assert 'MEASURED-VERIFIED 12/12' in DOC
    assert 'cycle 10.36 s/cube' in DOC
    assert 'saturation 0.79%' in DOC
    assert '13.0 cubes/min claim are withdrawn' in DOC
