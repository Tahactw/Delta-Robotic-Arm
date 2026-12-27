"""Static contract: delta_bridge setup.cfg for ament_python console script."""
import configparser
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CFG = ROOT / "ros2" / "delta_bridge" / "setup.cfg"


def check(text):
    errors = []
    parser = configparser.ConfigParser()
    try:
        parser.read_string(text)
    except configparser.Error as exc:
        return [str(exc)]
    for section, key in (("develop", "script_dir"), ("install", "install_scripts")):
        value = parser.get(section, key, fallback="")
        if value != "$base/lib/delta_bridge":
            errors.append(f"{section}.{key}={value!r}")
    return errors


class TestSetupCfg(unittest.TestCase):
    def test_contract(self):
        self.assertEqual(check(CFG.read_text()), [])

    def test_mutation_fails(self):
        self.assertTrue(check(CFG.read_text().replace("delta_bridge", "other")))


if __name__ == "__main__":
    unittest.main()
