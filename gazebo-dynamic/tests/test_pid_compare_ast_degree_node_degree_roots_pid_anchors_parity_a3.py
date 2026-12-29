"""3769 pid_compare.py ast-degree node-degree/roots vs PID.md (static).
AST/text only; target never imported/executed. Degree = number of child
AST nodes via ast.iter_child_nodes plus 1 for the parent edge; root
Module has no parent edge. Documented set is exact ast-degree anchors.
"""
import ast,collections,pathlib,re,statistics
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text()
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
    assert len(D)==1606
    assert ROOT_DEG==13
    assert len(HIST)==16
    assert sum(D)==3210
    assert max(D)==24
    assert statistics.median(D)==2.0
def test_degree_buckets_and_histogram():
    assert [sum(d==0 for d in D),sum(d==1 for d in D),sum(d==2 for d in D),sum(3<=d<=5 for d in D),sum(6<=d<=9 for d in D),sum(d>=10 for d in D)]==[0, 753, 448, 374, 23, 8]
    assert HIST=={1: 753, 2: 448, 3: 220, 4: 141, 5: 13, 6: 15, 7: 4, 8: 1, 9: 3, 10: 1, 11: 1, 12: 1, 13: 2, 17: 1, 19: 1, 24: 1}
def test_max_degree_roots_singletons_top():
    assert dict(sorted(collections.Counter(t for d,t in PAIRS if d==max(D)).items()))=={'FunctionDef': 1}
    assert [k for k,v in HIST.items() if v==1]==[8, 10, 11, 12, 17, 19, 24]
    assert sorted(collections.Counter(D).items(),key=lambda kv:(-kv[1],kv[0]))[:10]==[(1, 753), (2, 448), (3, 220), (4, 141), (6, 15), (5, 13), (7, 4), (9, 3), (13, 2), (8, 1)]
def test_absent_degrees_pinned_zero():
    for k in [25]:
        assert HIST.get(k,0)==0
def test_doc_ast_degree_anchors_and_values():
    assert re.findall(r"(?i)ast[-_ ]degree\w*",DOC)==[]
    assert re.findall(r"(?i)node[-_ ]degree\w*",DOC)==[]
    assert re.findall(r"(?i)degrees?\w*",DOC)==[]
    assert 'pid-compare ast-degree' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp \u00b10.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
