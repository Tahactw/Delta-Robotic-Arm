"""2235 pid_compare.py return value root names vs PID.md (static).
AST/text only; target never imported/executed. Row = (value node type,
first value Name root or None, all value Name roots); Return nodes in
source order.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
def _rows():
    rows=[]
    for x in ast.walk(TREE):
        if isinstance(x,ast.Return):
            if x.value is None: rows.append((x.lineno,x.col_offset,("None",None,())))
            else:
                r=tuple(v.id for v in ast.walk(x.value) if isinstance(v,ast.Name))
                rows.append((x.lineno,x.col_offset,(type(x.value).__name__,r[0] if r else None,r)))
    return [r for _,_,r in sorted(rows)]
ROWS=_rows();VALUES=[r[1] for r in ROWS]
def test_exact_count(): assert len(ROWS)==5
def test_exact_rows(): assert ROWS==[('Tuple', 'inertia', ('inertia', 'grav')), ('Tuple', 'rows', ('rows', 'ki', 'payload_kg', 'settling', 'max', 'max', 'math', 'ctl', 'Q_STEP', 'sum', 'ss', 'len', 'ss', 'math', 'abs', 'tau', 'rows', 'sum', 'len', 'rows', 'qdes', 'sum', 'len', 'rows', '_', '_', '_', 'tau', 'max', 'tau', 'tau', 'rows', 'qq', 'e', 'e', 'rows', '_', '_', '_', 'tau', 'rows', '_', '_', 'e', '_', '_', 'qq', '_', '_')), ('Dict', None, ()), ('Dict', 'len', ('len', 'r', 'max', 'taus', 'max', 'max', 'track', 'math', 'len', 'r', 'sum', 'len', 'r', 'sum', 'track', 'len', 'track', 'sum', 'len', 'taus', 'sum', 'float', 'x', 'r', 'float', 'x', 'r', 'x', 't', 't', 't', 'taus', 'int', 'x', 'r', 'x', 'float', 'x')), ('Dict', 'stats', ('stats', 'stats', 'stats', 'float', 'float', 'x', 'x'))]
def test_exact_value_type_order(): assert [r[0] for r in ROWS]==['Tuple', 'Tuple', 'Dict', 'Dict', 'Dict']
def test_exact_value_root_set_and_none_count():
    assert {x for x in VALUES if x}=={'inertia', 'stats', 'rows', 'len'}
    assert VALUES.count(None)==1
def test_doc_return_anchors_and_values():
    assert re.findall(r'(?i)return\w*',DOC)==[]
    assert 'pid-compare return' not in DOC.lower()
    assert 'kp=8' in DOC and 'kd=0.55' in DOC and 'ki=1.2' in DOC and '1.40' in DOC and '0.03' in DOC
    assert 'PD seed 42' in DOC and 'not claimed' in DOC
