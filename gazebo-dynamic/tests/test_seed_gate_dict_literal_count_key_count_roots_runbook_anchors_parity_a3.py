"""2747 seed_gate.py dict-literal count/key-count roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Count/roots are AST
Dict nodes and their key counts; documented set is exact
seed-gate dict-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.Dict)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,len(x.keys),tuple(type(k).__name__ if k else None for k in x.keys),tuple(type(v).__name__ for v in x.values)) for x in NODES]
KEYS=[r[1] for r in ROWS]
def test_exact_dict_literal_count(): assert len(NODES)==4
def test_exact_dict_literal_rows(): assert ROWS==[(260, 4, ('Constant', 'Constant', 'Constant', 'Constant'), ('Name', 'Name', 'Name', 'Name')), (310, 4, ('Constant', 'Constant', 'Constant', 'Constant'), ('Constant', 'Constant', 'Constant', 'Constant')), (411, 3, ('Constant', 'Constant', 'Constant'), ('Call', 'ListComp', 'Call')), (413, 1, ('Constant',), ('Attribute',))]
def test_exact_dict_key_count_list(): assert KEYS==[4, 4, 3, 1] and sorted(KEYS)==[1, 3, 4, 4]
def test_exact_dict_key_counts(): assert {e:KEYS.count(e) for e in set(KEYS)}=={1: 1, 3: 1, 4: 2}
def test_doc_dict_literal_anchors_and_values():
    assert re.findall(r'(?i)dict[- ]literal',DOC)==[]
    assert 'seed-gate dict-literal' not in DOC.lower()
    assert '1.40' in DOC
    assert '6/6' in DOC
    assert 'seed_gate' not in DOC
    assert re.findall(r'(?i)dict\w*',DOC)==[]
