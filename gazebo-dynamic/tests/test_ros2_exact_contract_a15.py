"""Static exact-pin contract gazebo-dynamic/ROS2.md (#547)."""
import hashlib, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "gazebo-dynamic" / "ROS2.md"
EXPECTED_SIZE = 6643
EXPECTED_SHA256 = (
    "05296a527ff4088ff299ea00d252cbdc51c62364c168ee399c01950e10255127")
HEADINGS = ['# ROS 2 — وثائق التشغيل والتكامل (الحالة الفعلية)', '## 1. الحالة الحالية: هيكل ROS 2 موجود، والتكامل التشغيلي لم يُثبت بعد', '## 2. التشغيل الفعلي الحالي (متحقق منه من وثائق الريبو)', '## 3. ما الذي سيتغير مع تكامل ROS 2 (خطة، ليست واجهات مثبتة)', '## 4. قرارات مطلوبة قبل كتابة وثائق تشغيل ROS 2 نهائية', '## 5. تحديث هذه الوثيقة']


def errors(text):
    errs = []
    raw = text.encode()
    if len(raw) != EXPECTED_SIZE:
        errs.append("exact size differs")
    if hashlib.sha256(raw).hexdigest() != EXPECTED_SHA256:
        errs.append("exact whole-source pin differs")
    heads = [ln for ln in text.splitlines() if ln.startswith("#")]
    if heads != HEADINGS:
        errs.append(f"headings: {heads}")
    return errs


class Ros2Exact(unittest.TestCase):
    def setUp(self):
        self.text = SRC.read_text()

    def test_contract(self):
        self.assertEqual(errors(self.text), [])

    def test_mutations_fail(self):
        for app in ["Verified canonical.\n", "تم التحقق.\n",
                    "extra line\n"]:
            self.assertTrue(errors(self.text + app), app)
        self.assertTrue(errors(self.text.replace(HEADINGS[1] + "\n", "", 1)))
        self.assertTrue(errors(self.text.replace(
            HEADINGS[0], HEADINGS[0][:-1] + "X", 1)))
        lines = self.text.splitlines(keepends=True)
        self.assertTrue(errors("".join(lines[1:] + lines[:1])))
        self.assertTrue(errors(self.text + lines[0]))


if __name__ == "__main__":
    unittest.main()
