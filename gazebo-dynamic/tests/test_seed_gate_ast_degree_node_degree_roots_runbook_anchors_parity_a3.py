"""3770 seed_gate.py ast-degree node-degree/roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Degree = number of child
AST nodes via ast.iter_child_nodes plus 1 for the parent edge; root
Module has no parent edge. Documented set is exact ast-degree anchors.
"""
import ast,collections,pathlib,re,statistics
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text()
def _walk():
    pairs=[]
    def rec(node,is_root=False):
        ch=list(ast.iter_child_nodes(node))
        pairs.append((len(ch)+(0 if is_root else 1),type(node).__name__))
        for c in ch:rec(c)
    rec(ast.parse(SRC),True);return pairs
PAIRS=_walk();D=[d for d,_ in PAIRS];ROOT_DEG=D[0]
HIST=dict(sorted(collections.Counter(D).items()))
def test_exact_ast_degree_counts():
    assert len(D)==3025
    assert ROOT_DEG==35
    assert len(HIST)==17
    assert sum(D)==6048
    assert max(D)==35
    assert statistics.median(D)==2
def test_degree_buckets_and_histogram():
    assert [sum(d==0 for d in D),sum(d==1 for d in D),sum(d==2 for d in D),sum(3<=d<=5 for d in D),sum(6<=d<=9 for d in D),sum(d>=10 for d in D)]==[0, 1331, 1012, 629, 39, 14]
    assert HIST=={1: 1331, 2: 1012, 3: 383, 4: 190, 5: 56, 6: 18, 7: 13, 8: 4, 9: 4, 10: 1, 11: 1, 12: 3, 13: 2, 14: 2, 16: 1, 20: 2, 35: 2}
def test_max_degree_roots_singletons_top():
    assert dict(sorted(collections.Counter(t for d,t in PAIRS if d==max(D)).items()))=={'FunctionDef': 1, 'Module': 1}
    assert [k for k,v in HIST.items() if v==1]==[10, 11, 16]
    assert sorted(collections.Counter(D).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[(1, 1331), (2, 1012), (3, 383), (4, 190), (5, 56), (6, 18), (7, 13), (8, 4), (9, 4), (12, 3)]
def test_absent_degrees_pinned_zero():
    for k in [36]:
        assert HIST.get(k,0)==0
def test_doc_ast_degree_anchors_and_values():
    assert re.findall(r"(?i)ast[-_ ]degree\w*",DOC)==[]
    assert re.findall(r"(?i)node[-_ ]degree\w*",DOC)==[]
    assert re.findall(r"(?i)degrees?\w*",DOC)==[]
    assert 'seed_gate' not in DOC
    assert DOC.count('6/6 verified')==2
    assert DOC.count('1.40')==2
