"""main.py identifier-prefix distribution vs RUNBOOK.md (#4192). Static."""
import ast, unittest
from collections import Counter
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
SCRIPT = GD / "scripts/main.py"
DOC = GD / "RUNBOOK.md"
class IdPrefixes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        tree = ast.parse(SCRIPT.read_text(encoding="utf-8"))
        ids = []
        for x in ast.walk(tree):
            if isinstance(x, ast.Name): ids.append(x.id)
            elif isinstance(x, ast.arg): ids.append(x.arg)
            elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)): ids.append(x.name)
            elif isinstance(x, ast.Attribute): ids.append(x.attr)
        cls.counts = Counter(i.split("_")[0] or "_" for i in ids)
        cls.doc = DOC.read_text(encoding="utf-8")
    def test_counts_exact(self):
        self.assertEqual(self.counts, Counter({'detect': 2, 'update': 5, 'img': 4, 'pose': 3, 'set': 4, 'step': 6, 'send': 5, 'suction': 3, 'belt': 15, 'read': 3, 'record': 5, 'move': 8, 'dwell': 4, 'write': 3, 'ap': 10, 'args': 31, '_': 36, 'SC': 18, 'VISION': 3, 'tracker': 4, 'metrics': 3, 'frames': 10, 'cb': 2, 'node': 9, 'poses': 4, 'pub': 8, 'cfg': 3, 'server': 2, 'DT': 2, 'CHUNK': 2, 'sim': 25, 'CONTROL': 3, 'writer': 6, 'last': 3, 'hud': 3, 'frame': 12, 'telemetry': 7, 'HOME': 4, 'BOX': 2, 'counts': 24, 'events': 3, 'picked': 1, 'pos': 21, 'cube': 6, 'colors': 10, 'name': 6, 'run': 7, 'insert': 1, 'ArgumentParser': 1, 'add': 9, 'parse': 1, 'dict': 4, 'environ': 3, 'seed': 6, 'cubes': 7, 'Scenario': 1, 'max': 8, 'vision': 1, 'n': 5, 'Tracker': 1, 'RunMetrics': 1, 'dets': 9, 'key': 2, 'Node': 1, 'subscribe': 4, 'Image': 3, 'msg': 6, 'p': 15, 'Pose': 1, 'advertise': 4, 'Vector3d': 2, 'StringMsg': 4, 'Double': 2, 'status': 11, 'ServerConfig': 1, 'Server': 1, 'control': 1, 'm': 14, 'q': 7, 'data': 4, 'v': 4, 'f': 12, 'tau': 5, 'clo': 5, 'array': 3, 'c': 11, 'p0': 2, 'p1': 4, 'vmax': 7, 'seg': 4, 'T': 6, 't0': 6, 'drift': 3, 'range': 2, 'copy': 4, 'error': 2, 'final': 4, 'i': 6, 'res': 4, 'Exception': 2, 'flush': 1, 'path': 3, 'dirname': 2, 'argparse': 1, 'int': 6, 'float': 9, 'os': 8, 'str': 3, 'sc': 3, 'd': 14, 'latency': 2, 'a': 2, 'ActuatorModel': 1, 'ik': 1, 'dt': 2, 'x': 9, 'y': 7, 'z': 5, 'publish': 4, 'parts': 3, 'no': 1, 'inset': 6, 'rectangle': 3, 'putText': 6, 'FONT': 6, 'join': 1, 'np': 10, 'speed': 2, 'PathSegment': 1, 'length': 1, 'frac': 2, 'asarray': 5, 'nm': 4, 'makedirs': 2, 'fh': 7, 'print': 3, 'target': 13, 'vel': 7, 'color': 14, 'ix': 3, 'iy': 5, 'stacked': 3, 'release': 1, 'stdout': 1, 'sys': 2, 'get': 4, 'list': 1, 'r': 2, 'id': 2, 'apply': 1, 'reshape': 1, 'height': 1, 'width': 1, 'lines': 2, 'split': 1, 'resize': 2, 'cv2': 22, 'VideoWriter': 2, 'video': 2, 'PLACE': 1, 'items': 2, 'min': 2, 'at': 1, 'mass': 1, 'size': 2, 'open': 2, 'dump': 1, 'dumps': 1, 'append': 1, 'carry': 2, 'place': 2, 'slot': 1, 'position': 3, 'seek': 2, 'splitlines': 1, 'circle': 1, 'duration': 1, 'bx': 2, 'by': 2, 'sum': 3, 'summary': 1, 'json': 2, 'select': 1, 'len': 4, 'SLOT': 1, 'exc': 2, 'HSV': 1, 'frombuffer': 1, 'uint8': 1, 'cvtColor': 1, 'COLOR': 1, 'abs': 5, 'box': 1, 'values': 3, 'round': 1, 'strip': 1, 'upper': 1, 'bool': 1, 'type': 1, 'tell': 1, 'decode': 1, 'verified': 1}))
    def test_doc_anchor(self):
        self.assertIn("main.py", self.doc)
    def test_total(self):
        self.assertEqual(sum(self.counts.values()), 903)
if __name__ == "__main__":
    unittest.main()
