"""2417 seed_gate.py annotated-assignment count/target roots vs RUNBOOK.md (static).
AST/text only; target never imported/executed. Count/roots are AST AnnAssign
nodes and their target root names; documented set is exact annotated-assignment anchors.
"""
import ast,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parents[2]
SRC=(ROOT/"gazebo-dynamic/scripts/seed_gate.py").read_text();DOC=(ROOT/"gazebo-dynamic/RUNBOOK.md").read_text();TREE=ast.parse(SRC)
def _root(x):
    while isinstance(x,(ast.Attribute,ast.Subscript)): x=x.value
    return x.id if isinstance(x,ast.Name) else None
NODES=sorted([x for x in ast.walk(TREE) if isinstance(x,ast.AnnAssign)],key=lambda x:(x.lineno,x.col_offset))
ROWS=[(x.lineno,type(x.target).__name__,_root(x.target),ast.unparse(x.annotation),x.value is not None) for x in NODES]
def test_exact_annassign_count(): assert len(NODES)==19
def test_exact_annassign_rows(): assert ROWS==[(76, 'Name', 'seed', 'int', False), (77, 'Name', 'cubes', 'int', True), (78, 'Name', 'sorted_cubes', 'int', True), (79, 'Name', 'verified', 'int', True), (80, 'Name', 'pick_success_pct', 'Optional[float]', True), (81, 'Name', 'log_rows', 'int', True), (82, 'Name', 'closure_mean_mm', 'Optional[float]', True), (83, 'Name', 'closure_max_mm', 'Optional[float]', True), (84, 'Name', 'saturation_pct', 'Optional[float]', True), (85, 'Name', 'saturated_rows', 'int', True), (86, 'Name', 'failures', 'list[str]', True), (95, 'Name', 'min_pick_success_pct', 'float', True), (96, 'Name', 'max_closure_mean_mm', 'float', True), (97, 'Name', 'max_closure_max_mm', 'float', True), (98, 'Name', 'max_saturation_pct', 'float', True), (99, 'Name', 'cap', 'float', True), (149, 'Name', 'closure', 'list[float]', True), (274, 'Name', 'failures', 'list[str]', True), (334, 'Name', 'seeds', 'list[int]', True)]
def test_exact_target_root_set(): assert sorted({r[2] for r in ROWS if r[2]})==sorted(['cap', 'closure', 'closure_max_mm', 'closure_mean_mm', 'cubes', 'failures', 'log_rows', 'max_closure_max_mm', 'max_closure_mean_mm', 'max_saturation_pct', 'min_pick_success_pct', 'pick_success_pct', 'saturated_rows', 'saturation_pct', 'seed', 'seeds', 'sorted_cubes', 'verified'])
def test_no_annotated_assignment_phrase_in_source(): assert 'annotated-assignment' not in SRC.lower() and 'annassign' not in SRC.lower()
def test_doc_annotated_assignment_anchors_and_values():
    assert re.findall(r'(?i)annotated[- ]assignment',DOC)==[]
    assert 'seed-gate annotated-assignment' not in DOC.lower()
    assert re.findall(r'(?i)annassign',DOC)==[]
    assert re.findall(r'(?i)annotat\w*',DOC)==[]
    assert 'seed_gate' not in DOC and '6/6 verified' in DOC and '1.40' in DOC
