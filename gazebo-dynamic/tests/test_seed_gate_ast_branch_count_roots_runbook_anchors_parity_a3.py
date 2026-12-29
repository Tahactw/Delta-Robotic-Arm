"""3590 seed_gate.py ast-branch count/roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Branch count =
len(list(ast.iter_child_nodes(node))); documented set is exact
ast-branch anchors.
"""
import ast,collections,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text()
NODES=list(ast.walk(ast.parse(SRC)))
COUNTS=[len(list(ast.iter_child_nodes(x))) for x in NODES]
HIST=dict(sorted(collections.Counter(COUNTS).items()))
def test_exact_ast_branch_counts():
    assert len(NODES)==3025
    assert sum(c>0 for c in COUNTS)==1694
    assert sum(c==0 for c in COUNTS)==1331
    assert max(COUNTS)==35
    assert len(HIST)==18
    assert sum(COUNTS)==3024==len(NODES)-1
def test_exact_child_count_histogram():
    assert HIST=={0: 1331, 1: 1012, 2: 383, 3: 190, 4: 56, 5: 18, 6: 13, 7: 4, 8: 4, 9: 1, 10: 1, 11: 3, 12: 2, 13: 2, 15: 1, 19: 2, 34: 1, 35: 1}
def test_max_child_roots_singletons_top_types():
    assert dict(sorted(collections.Counter(type(x).__name__ for x,c in zip(NODES,COUNTS) if c==max(COUNTS)).items()))=={'Module': 1}
    assert [k for k,v in HIST.items() if v==1]==[9, 10, 15, 34, 35]
    per={}
    for x,c in zip(NODES,COUNTS):per[type(x).__name__]=max(per.get(type(x).__name__,0),c)
    assert sorted(per.items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[('Module', 35), ('FunctionDef', 34), ('JoinedStr', 19), ('arguments', 19), ('ClassDef', 13), ('Call', 11), ('Dict', 8), ('With', 8), ('For', 6), ('Tuple', 6)]
def test_absent_child_counts_pinned_zero():
    for k in [14, 16, 17, 18, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33]:
        assert HIST.get(k,0)==0
    assert HIST.get(36,0)==0
def test_doc_ast_branch_anchors_and_values():
    assert re.findall(r'(?i)ast[-_ ]branch\w*',DOC)==[]
    assert re.findall(r'(?i)branch\w*',DOC)==[]
    assert 'seed-gate ast-branch' not in DOC.lower()
    assert '6/6 verified' in DOC
    assert '1.40 N·m' in DOC
    assert 'seed_gate' not in DOC
