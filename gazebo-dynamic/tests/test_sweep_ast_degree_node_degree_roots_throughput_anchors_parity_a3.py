"""3771 sweep.py ast-degree node-degree/roots vs THROUGHPUT.md (static).
AST/text only; target never imported/executed. Degree = number of child
AST nodes via ast.iter_child_nodes plus 1 for the parent edge; root
Module has no parent edge. Documented set is exact ast-degree anchors.
"""
import ast,collections,pathlib,re,statistics
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/sweep.py").read_text();DOC=(ROOT/"gazebo-dynamic/THROUGHPUT.md").read_text()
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
    assert len(D)==1387
    assert ROOT_DEG==23
    assert len(HIST)==16
    assert sum(D)==2772
    assert max(D)==33
    assert statistics.median(D)==2
def test_degree_buckets_and_histogram():
    assert [sum(d==0 for d in D),sum(d==1 for d in D),sum(d==2 for d in D),sum(3<=d<=5 for d in D),sum(6<=d<=9 for d in D),sum(d>=10 for d in D)]==[0, 638, 431, 287, 19, 12]
    assert HIST=={1: 638, 2: 431, 3: 202, 4: 61, 5: 24, 6: 9, 7: 5, 8: 4, 9: 1, 10: 3, 11: 4, 12: 1, 13: 1, 17: 1, 23: 1, 33: 1}
def test_max_degree_roots_singletons_top():
    assert dict(sorted(collections.Counter(t for d,t in PAIRS if d==max(D)).items()))=={'Dict': 1}
    assert [k for k,v in HIST.items() if v==1]==[9, 12, 13, 17, 23, 33]
    assert sorted(collections.Counter(D).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[(1, 638), (2, 431), (3, 202), (4, 61), (5, 24), (6, 9), (7, 5), (8, 4), (11, 4), (10, 3)]
def test_absent_degrees_pinned_zero():
    for k in [34]:
        assert HIST.get(k,0)==0
def test_doc_ast_degree_anchors_and_values():
    assert re.findall(r"(?i)ast[-_ ]degree\w*",DOC)==[]
    assert re.findall(r"(?i)node[-_ ]degree\w*",DOC)==[]
    assert re.findall(r"(?i)degrees?\w*",DOC)==[]
    assert DOC.count('MEASURED-VERIFIED 12/12')==1
    assert DOC.count('cycle 10.36 s/cube')==2
    assert DOC.count('saturation 0.79%')==2
    assert '13.0 cubes/min claim are withdrawn' in DOC
