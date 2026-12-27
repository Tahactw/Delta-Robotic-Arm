"""pickplace/ENV.md variables vs pickplace/run.sh env usage (#988).

Static text parity/divergence pin; run.sh is never executed.
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
ENV = ROOT / "pickplace" / "ENV.md"
RUN = ROOT / "pickplace" / "run.sh"
EXPECTED_EXPORTS = {"GZ_SIM_RESOURCE_PATH", "SDF_PATH",
                    "LIBGL_ALWAYS_SOFTWARE", "GZ_SIM_PHYSICS_ENGINE_PATH",
                    "GZ_RENDERING_PLUGIN_PATH",
                    "GZ_SIM_SYSTEM_PLUGIN_PATH", "DISPLAY"}


def exports(text):
    return set(re.findall(r"export ([A-Z_]+)=", text))


class PickplaceEnvRunParity(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.env = ENV.read_text(encoding="utf-8")
        cls.run_text = RUN.read_text(encoding="utf-8")

    def test_export_sets_agree(self):
        self.assertEqual(exports(self.env), EXPECTED_EXPORTS)
        self.assertEqual(exports(self.run_text), EXPECTED_EXPORTS)
        for text in (self.env, self.run_text):
            self.assertIn("PLUG=/tmp/delta_gz_plugins", text)
            self.assertIn("LIBGL_ALWAYS_SOFTWARE=1", text)
            self.assertIn("Xvfb :99 -screen 0 1280x960x24", text)
            self.assertIn("export DISPLAY=:99", text)

    def test_resource_path_divergence_pinned(self):
        # Divergence: ENV lists two $HOME workspace model dirs, run.sh
        # uses only its own $PWD/models.
        self.assertIn('GZ_SIM_RESOURCE_PATH="$HOME/workspace/'
                      'delta-robotic-arm/models:$HOME/workspace/'
                      'delta-pickplace/models"', self.env)
        self.assertIn('export GZ_SIM_RESOURCE_PATH="$PWD/models"',
                      self.run_text)
        self.assertIn('export SDF_PATH="$PWD/models"', self.run_text)

    def test_runsh_only_and_display_divergence(self):
        # run.sh-only: dartsim symlink, PickPlace plugin symlink,
        # conditional DISPLAY; ENV starts Xvfb unconditionally.
        self.assertIn("libgz-physics*-dartsim-plugin.so", self.run_text)
        self.assertNotIn("dartsim", self.env)
        self.assertIn('ln -sf "$PWD/plugin/libPickPlace.so"', self.run_text)
        self.assertIn('if [ -z "${DISPLAY:-}" ]; then', self.run_text)
        self.assertNotIn('if [ -z "${DISPLAY:-}" ]', self.env)


if __name__ == "__main__":
    unittest.main()
