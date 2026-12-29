"""closure_report.py AST parent-child edges vs FILE_MAP.md (#3564). Static AST/text."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/closure_report.py"
DOC = GD / "FILE_MAP.md"
class AstEdges(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        cls.edges = Counter()
        for node in ast.walk(tree):
            for child in ast.iter_child_nodes(node):
                cls.edges[f"{type(node).__name__}->"
                          f"{type(child).__name__}"] += 1
        cls.total = sum(cls.edges.values())
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_edges_exact(self):
        self.assertEqual(self.edges, Counter({'Module->Expr': 1, 'Module->ImportFrom': 1, 'Module->Import': 8, 'Module->Assign': 1, 'Module->FunctionDef': 9, 'Module->If': 1, 'Expr->Constant': 2, 'ImportFrom->alias': 1, 'Import->alias': 8, 'Assign->Name': 26, 'Assign->Constant': 2, 'FunctionDef->arguments': 9, 'FunctionDef->Expr': 10, 'FunctionDef->If': 7, 'FunctionDef->Assign': 16, 'FunctionDef->Return': 8, 'FunctionDef->Name': 7, 'FunctionDef->With': 2, 'FunctionDef->Subscript': 2, 'FunctionDef->For': 3, 'FunctionDef->AnnAssign': 2, 'FunctionDef->Assert': 7, 'FunctionDef->Try': 1, 'If->Compare': 5, 'If->Expr': 5, 'Name->Store': 40, 'arguments->arg': 11, 'If->UnaryOp': 3, 'If->Raise': 3, 'Assign->Call': 17, 'If->Return': 5, 'Assign->BinOp': 1, 'Return->BinOp': 1, 'Name->Load': 227, 'Return->Dict': 1, 'Return->IfExp': 1, 'With->withitem': 2, 'With->Assign': 2, 'With->If': 1, 'With->For': 2, 'Return->Name': 1, 'Subscript->Name': 44, 'Subscript->Load': 29, 'Return->Call': 4, 'Expr->Call': 17, 'Assign->JoinedStr': 2, 'For->Name': 9, 'For->AugAssign': 2, 'AnnAssign->Name': 2, 'AnnAssign->Subscript': 2, 'AnnAssign->Dict': 2, 'For->Assign': 7, 'For->For': 1, 'For->Expr': 2, 'For->Tuple': 1, 'For->Call': 2, 'For->If': 2, 'Return->Constant': 5, 'Assign->List': 2, 'Assert->Compare': 7, 'Assert->Subscript': 1, 'arguments->Constant': 1, 'If->Attribute': 1, 'Assign->BoolOp': 1, 'Try->Return': 1, 'Try->ExceptHandler': 1, 'Compare->Name': 10, 'Compare->Eq': 7, 'Compare->Constant': 9, 'arg->Subscript': 4, 'arg->Name': 6, 'UnaryOp->Not': 3, 'UnaryOp->Name': 3, 'Raise->Call': 3, 'Call->Name': 81, 'Compare->Call': 6, 'Return->Subscript': 2, 'BinOp->BinOp': 7, 'BinOp->Mult': 3, 'Call->Attribute': 31, 'BinOp->Subscript': 8, 'BinOp->Add': 3, 'Dict->Constant': 9, 'Dict->Call': 3, 'Dict->BinOp': 1, 'Dict->DictComp': 1, 'Call->Constant': 20, 'Call->Call': 5, 'IfExp->Name': 1, 'IfExp->JoinedStr': 1, 'IfExp->Call': 1, 'withitem->Call': 2, 'withitem->Name': 2, 'If->BoolOp': 1, 'Call->Set': 1, 'Call->JoinedStr': 7, 'JoinedStr->FormattedValue': 31, 'JoinedStr->Constant': 53, 'AugAssign->Name': 2, 'AugAssign->Add': 2, 'AugAssign->JoinedStr': 2, 'Subscript->Tuple': 2, 'Assign->Subscript': 3, 'Tuple->Name': 8, 'Tuple->Store': 1, 'If->Assign': 1, 'Compare->Gt': 2, 'List->Constant': 7, 'List->Load': 3, 'Call->List': 1, 'Compare->Subscript': 2, 'Compare->Lt': 3, 'Subscript->Constant': 14, 'Compare->Dict': 1, 'arg->BinOp': 1, 'Call->keyword': 12, 'Attribute->Name': 37, 'Attribute->Load': 46, 'BoolOp->Or': 3, 'BoolOp->Attribute': 1, 'BoolOp->Call': 2, 'ExceptHandler->Tuple': 1, 'ExceptHandler->Expr': 1, 'ExceptHandler->Return': 1, 'BinOp->Name': 4, 'BinOp->Div': 3, 'BinOp->Constant': 9, 'BinOp->Call': 4, 'BinOp->Sub': 6, 'Subscript->Call': 1, 'DictComp->Name': 1, 'DictComp->Call': 1, 'DictComp->comprehension': 1, 'BoolOp->Compare': 2, 'If->Name': 1, 'Call->Lambda': 1, 'Set->Name': 2, 'FormattedValue->Constant': 6, 'FormattedValue->JoinedStr': 19, 'Tuple->Load': 3, 'Call->Subscript': 2, 'Subscript->Store': 2, 'Compare->In': 1, 'Call->BinOp': 3, 'Attribute->Attribute': 8, 'BinOp->BitOr': 1, 'keyword->Name': 3, 'keyword->Constant': 7, 'Call->GeneratorExp': 1, 'comprehension->Name': 4, 'FormattedValue->Call': 5, 'Compare->Attribute': 2, 'Compare->Is': 1, 'Compare->NotIn': 1, 'Lambda->arguments': 1, 'Lambda->Call': 1, 'FormattedValue->Name': 13, 'FormattedValue->BinOp': 2, 'FormattedValue->Subscript': 4, 'Subscript->Subscript': 1, 'keyword->Attribute': 2, 'GeneratorExp->Constant': 1, 'GeneratorExp->comprehension': 1, 'Attribute->BoolOp': 1, 'comprehension->Compare': 1, 'FormattedValue->Attribute': 1, 'BoolOp->Constant': 1}))
    def test_absent_from_doc(self):
        for name in ('closure_report',):
            self.assertNotIn(name, self.doc)
    def test_total(self):
        self.assertEqual(self.total, 1229)
if __name__ == "__main__":
    unittest.main()
