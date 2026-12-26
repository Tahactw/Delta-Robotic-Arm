"""Static contract test for gazebo-dynamic/FOREARM_SPIN_AUDIT.md (#426).

Exact bound phrases + forbidden-upgrade assertions (append mutation
must fail). Read-only, no simulation, no invented numbers.
"""
import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
DOC = ROOT / "gazebo-dynamic" / "FOREARM_SPIN_AUDIT.md"


class TestForearmSpinAuditDocContract(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.txt = DOC.read_text(encoding="utf-8")

    def test_dated_audit_no_rerun(self):
        for token in ("Independent verification by Agent 17, Cairo 2026-12-26",
                      "Issue #71", "main `2cff88c3`",
                      "No simulation was rerun",
                      "seed evidence is from the existing seed 7/42 logs",
                      "No shared model or\nplugin files were edited"):
            self.assertIn(token, self.txt)

    def test_status_pre_fix_bound(self):
        for token in ("audit PR #79 and fix PR #88 merged",
                      "integration PR #108 merged",
                      "describe the pre-fix model at `2cff88c3` unless stated"):
            self.assertIn(token, self.txt)

    def test_diagnosis_bound(self):
        for token in ("axial spin is an unconstrained, undamped DOF",
                      "Spin alone\n  cannot push the platform or a held cube sideways",
                      "lateral cube\n  sliding is not explained by forearm spin"):
            self.assertIn(token, self.txt)

    def test_pre_fix_seed_baselines_exact(self):
        for token in ("seed7 closure\n0.2748/2.704 mm saturation 0.987%",
                      "seed42 0.2797/2.902 mm 0.984%"):
            self.assertIn(token, self.txt)

    def test_fix_bound(self):
        for token in ("4.702e-05 kg·m² (47.02×) before →",
                      "1.0e-06 kg·m² (1.00×) after",
                      "c = 1e-5", "`spin0..spin5` columns"):
            self.assertIn(token, self.txt)

    def test_retune_bound(self):
        for token in ("antispin `c=0.00019`", "`k=0.01`, cap `0.02` unchanged",
                      "`zeta=1.0`", "PID seed42 final", "PD seed42 final"):
            self.assertIn(token, self.txt)

    def test_honest_limits_proposed_not_gate(self):
        for token in ("Spin\nthresholds in #109 are PROPOSED pending Dash/Remy, not gates",
                      "residual ≤0.1 rad/s proposed is\nnot met (0.25–0.38) and remains proposed, not a gate",
                      "run-to-run\nvariance under CPU contention is the same order as the retune effect",
                      "tau_fit is an in-task envelope estimate (#109),\nnot a free-decay constant"):
            self.assertIn(token, self.txt)

    def test_6_of_6_rows_pinned(self):
        for token in ("| 7 | 6/6 | 0.2748 mm | 2.704 mm | 0.987% |",
                      "| 42 | 6/6 | 0.2797 mm | 2.902 mm | 0.984% |",
                      "| PID seed7 final default | 6/6 |",
                      "| PID seed42 final | 6/6 |",
                      "| PD seed7 final | 6/6 |",
                      "| PD seed42 final | 6/6 |"):
            self.assertIn(token, self.txt)

    def test_forbidden_upgrades(self):
        low = self.txt.lower()
        patterns = [
            r"thresholds?[^.\n]{0,40}(approved|passed|pass)[^.\n]{0,20}gate",
            r"(approved|passed)[^.\n]{0,20}gate[^.\n]{0,40}thresholds?",
            r"residual[^.\n]{0,30}\b(is|now|was)\b[^.\n]{0,10}\bmet\b",
            r"sections?[^.\n]{0,30}describe[^.\n]{0,20}current model",
            r"pre-fix sections?[^.\n]{0,30}current model",
            r"simulation was rerun",
            r"reran (a |the )?simulation",
            r"spin explains[^.\n]{0,40}sliding",
            r"sliding[^.\n]{0,40}explained by[^.\n]{0,20}spin",
        ]
        # The doc's own negated bounds are allowed; strip exact negations.
        scrubbed = low.replace("sliding is not explained by forearm spin", "")
        scrubbed = scrubbed.replace("no simulation was rerun", "")
        scrubbed = scrubbed.replace("residual ≤0.1 rad/s proposed is\nnot met", "")
        for pat in patterns:
            self.assertIsNone(re.search(pat, scrubbed), pat)
        # Sentence-level any-order co-occurrence (variant-insensitive).
        for sentence in re.split(r"[.\n]", scrubbed):
            words = set(re.findall(r"[a-z-]+", sentence))
            if any(w.startswith("threshold") for w in words) \
                    and words & {"gate", "gates", "passed", "approved"} \
                    and not words & {"not", "proposed", "pending"}:
                self.fail(f"threshold gate upgrade: {sentence!r}")
            if "residual" in words and words & {"met", "achieved", "satisfied"} \
                    and "not" not in words:
                self.fail(f"residual-met upgrade: {sentence!r}")
            if "simulation" in words and words & {"rerun", "reran"} \
                    and not words & {"no", "not", "never"}:
                self.fail(f"simulation-rerun upgrade: {sentence!r}")
            if "pre-fix" in words and "current" in words:
                self.fail(f"pre-fix=current upgrade: {sentence!r}")
            if "spin" in words and words & {"causes", "caused", "cause"} \
                    and words & {"sliding", "lateral"}:
                self.fail(f"spin-causes-sliding upgrade: {sentence!r}")

if __name__ == "__main__":
    unittest.main()
