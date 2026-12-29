"""3589 pid_compare.py ast-branch count/roots vs PID.md (static).
AST/text only; target never imported/executed. Branch count =
len(list(ast.iter_child_nodes(node))); documented set is exact
ast-branch anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text()
NODES=list(ast.walk(ast.parse(SRC)))
COUNTS=[len(list(ast.iter_child_nodes(x))) for x in NODES]
HIST=dict(sorted(collections.Counter(COUNTS).items()))
def test_exact_ast_branch_counts():
    assert len(NODES)==1606
    assert sum(c>0 for c in COUNTS)==853
    assert sum(c==0 for c in COUNTS)==753
    assert max(COUNTS)==23
    assert len(HIST)==17
    assert sum(COUNTS)==1605==len(NODES)-1
def test_exact_child_count_histogram():
    assert HIST=={0: 753, 1: 448, 2: 220, 3: 141, 4: 13, 5: 15, 6: 4, 7: 1, 8: 3, 9: 1, 10: 1, 11: 1, 12: 1, 13: 1, 16: 1, 18: 1, 23: 1}
def test_max_child_roots_singletons_top_types():
    assert dict(sorted(collections.Counter(type(x).__name__ for x,c in zip(NODES,COUNTS) if c==max(COUNTS)).items()))=={'FunctionDef': 1}
    assert [k for k,v in HIST.items() if v==1]==[7, 9, 10, 11, 12, 13, 16, 18, 23]
    per={}
    for x,c in zip(NODES,COUNTS):per[type(x).__name__]=max(per.get(type(x).__name__,0),c)
    assert sorted(per.items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[('FunctionDef', 23), ('Dict', 18), ('Module', 13), ('For', 11), ('List', 9), ('Tuple', 8), ('Import', 6), ('Call', 5), ('With', 4), ('AugAssign', 3)]
def test_absent_child_counts_pinned_zero():
    for k in [14, 15, 17, 19, 20, 21, 22]:
        assert HIST.get(k,0)==0
    assert HIST.get(24,0)==0
def test_doc_ast_branch_anchors_and_values():
    assert re.findall(r'(?i)ast[-_ ]branch\w*',DOC)==[]
    assert re.findall(r'(?i)branch\w*',DOC)==[]
    assert 'pid-compare ast-branch' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
