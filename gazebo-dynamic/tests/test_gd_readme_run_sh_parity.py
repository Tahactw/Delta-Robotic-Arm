"""gazebo-dynamic/README.md run command vs run.sh env parity (#940).

Pins agreement (SEED/CUBES/BELT + defaults) and exact divergence: README
also documents N_COLORS/CUBE_MASS_G/ARRIVAL_GAP_S on the run.sh command
line, which run.sh itself does not read (downstream consumers only).
"""
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GD = ROOT / "gazebo-dynamic"
DEFAULTS = {"SEED": "7", "CUBES": "6", "BELT": "0.10"}
README_EXTRA = {"N_COLORS", "CUBE_MASS_G", "ARRIVAL_GAP_S"}


def run_sh_env(text):
    return dict(re.findall(r"\b([A-Z_]+)=\$\{\1:-([^}]+)\}", text, re.M))


def readme_run_env(text):
    env = set()
    for ln in text.splitlines():
        if "./run.sh" in ln:
            env.update(re.findall(r"\b([A-Z][A-Z0-9_]*)=", ln))
    return env


def errors(readme, run_sh):
    errs = []
    if "./run.sh" not in readme:
        errs.append("README: documented ./run.sh command missing")
    got = run_sh_env(run_sh)
    for k, v in DEFAULTS.items():
        if got.get(k) != v:
            errs.append(f"run.sh default {k}={got.get(k)} != {v}")
    documented = readme_run_env(readme)
    if documented - set(DEFAULTS) != README_EXTRA:
        errs.append(f"README extra env divergence drifted: {sorted(documented - set(DEFAULTS))}")
    if not set(DEFAULTS) <= documented:
        errs.append("README does not document all run.sh env vars")
    return errs


class Parity(unittest.TestCase):
    def setUp(self):
        self.r = (GD / "README.md").read_text()
        self.s = (GD / "run.sh").read_text()

    def test_pinned(self):
        self.assertEqual(errors(self.r, self.s), [])

    def test_mutation_fails(self):
        self.assertTrue(errors(self.r, self.s.replace("SEED:-7", "SEED:-9")))
        self.assertTrue(errors(self.r.replace("N_COLORS=3 ", ""), self.s))


if __name__ == "__main__":
    unittest.main()
