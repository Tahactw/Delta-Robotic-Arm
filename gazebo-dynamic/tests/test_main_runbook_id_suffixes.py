"""main.py identifier-suffix distribution vs RUNBOOK.md (#4222). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
class IdSuffixes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(i.split("_")[-1] or "_" for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'detect': 2, 'vision': 3, 'cb': 8, 'phase': 7, 'step': 6, 'q': 14, 'suction': 3, 'belt': 16, 'telemetry': 9, 'record': 5, 'move': 7, 'dwell': 4, 'result': 2, 'ap': 10, 'args': 32, 'env': 5, 'SC': 18, 'REALISM': 6, 'frame': 13, 'HSV': 5, 'tracker': 4, 'metrics': 3, 'cache': 4, 'frames': 10, 'node': 9, 'poses': 4, 's': 6, 'cfg': 3, 'server': 2, 'DT': 2, 'CHUNK': 2, 't': 32, 'actuator': 3, 'writer': 6, 'hud': 1, 'count': 3, 'HOME': 4, 'BOX': 2, 'counts': 26, 'events': 3, 'picked': 1, '_': 5, 'pos': 21, 'idx': 6, 'colors': 12, 'of': 3, 'error': 8, 'insert': 1, 'ArgumentParser': 1, 'argument': 8, 'dict': 4, 'environ': 3, 'seed': 6, 'cubes': 7, 'Scenario': 1, 'speed': 1, 'sim': 4, 'realism': 3, 'Tracker': 1, 'RunMetrics': 1, 'dets': 7, 'key': 2, 'Node': 1, 'subscribe': 4, 'Image': 3, 'msg': 6, 'p': 15, 'pose': 1, 'V': 1, 'advertise': 4, 'Vector3d': 2, 'StringMsg': 4, 'Double': 2, 'status': 11, 'ServerConfig': 1, 'file': 1, 'Server': 1, 'n': 3, 'm': 16, 'name': 3, 'data': 4, 'v': 4, 'f': 12, 'tau': 3, 'clo': 3, 'array': 3, 'c': 11, 'p0': 2, 'p1': 4, 'vmax': 7, 'seg': 4, 'T': 6, 't0': 6, 'drift': 3, 'set': 1, 'range': 2, 'copy': 4, 'final': 4, 'i': 6, 'res': 4, 'Exception': 2, 'flush': 1, 'exit': 1, 'path': 3, 'dirname': 2, 'argparse': 1, 'int': 6, 'float': 9, 'os': 8, 'str': 3, 'mod': 3, 'time': 1, 'd': 14, 'all': 2, 'ms': 2, 'timed': 1, 'update': 2, 'a': 2, 'run': 1, 'ActuatorModel': 1, 'ik': 1, 'dt': 2, 'x': 9, 'y': 7, 'z': 5, 'publish': 4, 'parts': 3, 'video': 3, 'inset': 6, 'rectangle': 3, 'putText': 6, 'SIMPLEX': 6, 'join': 1, 'np': 10, 'scale': 2, 'PathSegment': 1, 'duration': 2, 'length': 1, 'frac': 2, 'asarray': 5, 'nm': 4, 'makedirs': 2, 'fh': 7, 'print': 3, 'target': 14, 'est': 7, 'color': 14, 'ix': 3, 'iy': 5, 'stacked': 3, 'release': 1, 'stdout': 1, 'sys': 2, 'get': 4, 'list': 1, 'r': 2, 'id': 2, 'reshape': 1, 'height': 1, 'width': 1, 'lines': 2, 'split': 1, 'max': 4, 'resize': 2, 'cv2': 22, 'VideoWriter': 1, 'write': 1, 'Z': 1, 'items': 2, 'min': 2, 'vel': 1, 'acc': 1, 'at': 1, 'kg': 1, 'open': 2, 'dump': 1, 'dumps': 1, 'append': 1, 'pt': 4, 'points': 1, 'position': 3, 'seek': 2, 'splitlines': 1, 'circle': 1, 'fourcc': 1, 'bx': 2, 'by': 2, 'sum': 3, 'summary': 1, 'json': 2, 'len': 4, 'XY': 1, 'exc': 2, 'RANGES': 1, 'frombuffer': 1, 'uint8': 1, 'cvtColor': 1, 'RGB2BGR': 1, 'abs': 5, 'centers': 1, 'values': 3, 'round': 1, 'strip': 1, 'upper': 1, 'bool': 1, 'type': 1, 'tell': 1, 'decode': 1, 'read': 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
