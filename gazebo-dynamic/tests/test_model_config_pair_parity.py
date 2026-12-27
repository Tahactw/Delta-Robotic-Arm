"""models Delta vs DeltaFixed model.config parity (#867). XML only."""
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CONFIGS = {"models/Delta/model.config": ("Delta", "Delta.sdf"),
           "models/DeltaFixed/model.config": ("DeltaFixed", "model.sdf")}


def errors(rel, text, exists):
    errs = []
    try:
        root = ET.fromstring(text)
    except ET.ParseError as e:
        return [f"{rel}: XML parse error: {e}"]
    if root.tag != "model":
        errs.append(f"{rel}: root != <model>")
    name, sdf_file = CONFIGS[rel]
    for tag, expected in (("name", name),):
        el = root.find(tag)
        if el is None or (el.text or "").strip() != expected:
            errs.append(f"{rel}: <{tag}> != {expected}")
    for tag in ("version", "description"):
        el = root.find(tag)
        if el is None or not (el.text or "").strip():
            errs.append(f"{rel}: <{tag}> missing/empty")
    sdf = root.find("sdf")
    if sdf is None or not sdf.get("version"):
        errs.append(f"{rel}: <sdf> or its version attribute missing")
    elif (sdf.text or "").strip() != sdf_file:
        errs.append(f"{rel}: <sdf> text != {sdf_file}")
    elif not exists(str(Path(rel).parent / sdf_file)):
        errs.append(f"{rel}: sdf target missing beside config: {sdf_file}")
    return errs


class ModelConfigParity(unittest.TestCase):
    def test_pair(self):
        for rel in CONFIGS:
            self.assertEqual(errors(rel, (ROOT / rel).read_text(),
                                    lambda p: (ROOT / p).exists()), [], rel)

    def test_mutations_fail(self):
        rel = "models/Delta/model.config"
        text = (ROOT / rel).read_text()
        self.assertTrue(errors(rel, text.replace("Delta.sdf", "missing.sdf"),
                               lambda p: (ROOT / p).exists()))
        self.assertTrue(errors(rel, text.replace("<version>1.0.0</version>", ""),
                               lambda p: (ROOT / p).exists()))


if __name__ == "__main__":
    unittest.main()
