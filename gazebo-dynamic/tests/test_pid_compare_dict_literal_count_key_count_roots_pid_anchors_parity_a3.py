"""2746 pid_compare.py dict-literal count/key-count roots vs PID.md (static).
AST/text only; target never imported/executed. Count/roots are AST
Dict nodes and their key counts; documented set is exact
pid-compare dict-literal anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.Dict)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,len(x.keys),tuple(type(k).__name__ if k else None for k in x.keys),tuple(type(v).__name__ for v in x.values)) for x in NODES]
KEYS=[r[1] for r in ROWS]
def test_exact_dict_literal_count(): assert len(NODES)==9
def test_exact_dict_literal_rows(): assert ROWS==[(66, 9, ('Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant'), ('Name', 'Name', 'Call', 'Name', 'BinOp', 'BinOp', 'Call', 'Call', 'BinOp')), (87, 1, ('Constant',), ('Constant',)), (90, 8, ('Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant', 'Constant'), ('Call', 'BinOp', 'BinOp', 'Call', 'Call', 'BinOp', 'BinOp', 'Call')), (101, 3, ('Constant', 'Constant', 'Constant'), ('Call', 'Call', 'Call')), (114, 0, (), ()), (114, 0, (), ()), (121, 0, (), ()), (126, 4, ('Constant', 'Constant', 'Constant', 'Constant'), ('Dict', 'Name', 'Name', 'Name')), (126, 5, ('Constant', 'Constant', 'Constant', 'Constant', 'Constant'), ('Name', 'Name', 'Name', 'Constant', 'Name'))]
def test_exact_dict_key_count_list(): assert KEYS==[9, 1, 8, 3, 0, 0, 0, 4, 5] and sorted(KEYS)==[0, 0, 0, 1, 3, 4, 5, 8, 9]
def test_exact_dict_key_counts(): assert {e:KEYS.count(e) for e in set(KEYS)}=={0: 3, 1: 1, 3: 1, 4: 1, 5: 1, 8: 1, 9: 1}
def test_doc_dict_literal_anchors_and_values():
    assert re.findall(r'(?i)dict[- ]literal',DOC)==[]
    assert 'pid-compare dict-literal' not in DOC.lower()
    assert 'kp=8, kd=0.55, ki=1.2' in DOC
    assert 'integral clamp ±0.03' in DOC
    assert 'hard cap 1.40' in DOC
    assert 'PD seed 42 | interrupted by VM restart, not claimed' in DOC
    assert re.findall(r'(?i)dict\w*',DOC)==['diction']
