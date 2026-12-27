"""LICENSE vs ros2 package.xml license-tag audit (#866).

Documents the current mismatch (root MIT vs packages Apache-2.0) so any
harmonisation is deliberate and reviewed. Neither file is edited here.
"""
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PACKAGES = ["ros2/delta_bridge/package.xml", "ros2/delta_description/package.xml"]


def license_of(xml_text):
    el = ET.fromstring(xml_text).find("license")
    return el.text.strip() if el is not None and el.text else None


def errors(license_text, package_texts):
    errs = []
    for pin in ("MIT License", "Copyright (c) 2026 Taha Mohammed Naser",
                'THE SOFTWARE IS PROVIDED "AS IS"'):
        if pin not in license_text:
            errs.append(f"LICENSE: pin missing: {pin}")
    for rel, text in package_texts.items():
        if license_of(text) != "Apache-2.0":
            errs.append(f"{rel}: license tag != Apache-2.0 (pinned mismatch state)")
    return errs


class LicenseAudit(unittest.TestCase):
    def setUp(self):
        self.lic = (ROOT / "LICENSE").read_text()
        self.pkgs = {rel: (ROOT / rel).read_text() for rel in PACKAGES}

    def test_current_state_pinned(self):
        self.assertEqual(errors(self.lic, self.pkgs), [])

    def test_mutations_fail(self):
        m = dict(self.pkgs)
        m[PACKAGES[0]] = m[PACKAGES[0]].replace("Apache-2.0", "MIT")
        self.assertTrue(errors(self.lic, m))
        self.assertTrue(errors(self.lic.replace('THE SOFTWARE IS PROVIDED "AS IS"', ""), self.pkgs))


if __name__ == "__main__":
    unittest.main()
