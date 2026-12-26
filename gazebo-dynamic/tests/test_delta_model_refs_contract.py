"""Static contract: models/Delta model.config + Delta.sdf (#418).

Read-only XML/path parsing only; model files are not edited.
Note: this legacy SDF has duplicate link names (DummyLink, Forearm,
Shaft) — observed only, link-name uniqueness is NOT asserted.
Complements test_model_config_refs.py (#292) with Delta-specific
name agreement and in-memory mutation checks.
"""
import re
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MODEL_DIR = ROOT / "models" / "Delta"
MESH_URI = re.compile(r"model://Delta/meshes/([^<\"'\s]+)")


def errors(config_text, sdf_text, mesh_names):
    errs = []
    try:
        config = ET.fromstring(config_text)
    except ET.ParseError as exc:
        return [f"model.config not well-formed: {exc}"]
    try:
        sdf = ET.fromstring(sdf_text)
    except ET.ParseError as exc:
        return [f"Delta.sdf not well-formed: {exc}"]
    if (config.findtext("name") or "").strip() != "Delta":
        errs.append(f"config name {config.findtext('name')!r} != 'Delta'")
    sdf_entry = (config.findtext("sdf") or "").strip()
    if sdf_entry != "Delta.sdf":
        errs.append(f"config sdf entry {sdf_entry!r} != 'Delta.sdf'")
    model = sdf.find("model")
    model_name = model.get("name") if model is not None else None
    if model_name != "Delta":
        errs.append(f"SDF model name {model_name!r} != 'Delta'")
    uris = MESH_URI.findall(sdf_text)
    if not uris:
        errs.append("no model://Delta/meshes/*.stl URIs in Delta.sdf")
    for mesh in sorted(set(uris)):
        if not mesh.endswith(".stl"):
            errs.append(f"mesh URI not an .stl file: {mesh}")
        elif mesh not in mesh_names:
            errs.append(f"mesh URI does not resolve: meshes/{mesh}")
    return errs


class DeltaModelRefsContract(unittest.TestCase):
    def setUp(self):
        self.config = (MODEL_DIR / "model.config").read_text()
        self.sdf = (MODEL_DIR / "Delta.sdf").read_text()
        self.meshes = {p.name for p in (MODEL_DIR / "meshes").iterdir()}

    def test_contract(self):
        self.assertTrue((MODEL_DIR / "Delta.sdf").is_file())
        self.assertEqual(errors(self.config, self.sdf, self.meshes), [])

    def test_mutations_fail(self):
        # A mesh URI renamed to a file that is not tracked.
        self.assertTrue(errors(
            self.config,
            self.sdf.replace("meshes/Forearm.stl", "meshes/ForearmX.stl"),
            self.meshes))
        # Config sdf entry changed away from Delta.sdf.
        self.assertTrue(errors(
            self.config.replace(">Delta.sdf<", ">Other.sdf<"),
            self.sdf, self.meshes))
        # Config / SDF model names drift apart.
        self.assertTrue(errors(
            self.config.replace("<name>Delta</name>", "<name>DeltaX</name>"),
            self.sdf, self.meshes))
        self.assertTrue(errors(
            self.config,
            self.sdf.replace('<model name="Delta">', '<model name="D">', 1),
            self.meshes))


if __name__ == "__main__":
    unittest.main()
