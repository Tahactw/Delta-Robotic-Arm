"""1842 pid_compare.py call keyword-argument names vs PID.md (static).
AST/text only; target never imported/executed.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/pid_compare.py").read_text();DOC=(ROOT/"gazebo-dynamic/PID.md").read_text();TREE=ast.parse(SRC)
def _calls():
    rows=[]
    for n in ast.walk(TREE):
        if isinstance(n,ast.Call) and n.keywords:
            rows.append((n.lineno,n.col_offset,ast.unparse(n.func),tuple(k.arg for k in n.keywords)))
    return [(f,ks) for _,_,f,ks in sorted(rows)]
CALLS=_calls();NAMES=[k for _,ks in CALLS for k in ks]
def test_exact_calls_with_keywords(): assert CALLS==[('FeedforwardParams', ('payload_mass',)), ('TorqueController', ('ki', 'cap')), ('max', ('default',)), ('ap.add_argument', ('action', 'default', 'help')), ('ap.add_argument', ('default',)), ('os.makedirs', ('exist_ok',)), ('json.dump', ('indent',)), ('open', ('newline',)), ('plt.subplots', ('figsize', 'sharex')), ('axes[0][col].plot', ('label',)), ('axes[1][col].plot', ('label',)), ('axes[0][col].axhline', ('ls', 'c', 'lw')), ('ax.grid', ('alpha',)), ('fig.savefig', ('dpi',)), ('json.dumps', ('indent',))]
def test_exact_keyword_names_in_order(): assert NAMES==['payload_mass', 'ki', 'cap', 'default', 'action', 'default', 'help', 'default', 'exist_ok', 'indent', 'newline', 'figsize', 'sharex', 'label', 'label', 'ls', 'c', 'lw', 'alpha', 'dpi', 'indent']
def test_exact_keyword_name_set_and_star_star():
    assert {k for k in NAMES if k}=={'lw', 'help', 'newline', 'cap', 'sharex', 'action', 'alpha', 'exist_ok', 'indent', 'payload_mass', 'figsize', 'c', 'dpi', 'ki', 'label', 'ls', 'default'}
    assert NAMES.count(None)==0
def test_doc_keyword_anchors_divergence():
    assert re.findall(r"(?i)\bkeyword\w*\b",DOC)==[]
    assert re.findall(r"(?i)\bkwargs?\b",DOC)==[]
def test_value_anchors_kept():
    assert "kp=8, kd=0.55, ki=1.2" in DOC and "hard cap 1.40" in DOC and "±0.03" in DOC
    assert "PD seed 42 | interrupted by VM restart, not claimed" in DOC
