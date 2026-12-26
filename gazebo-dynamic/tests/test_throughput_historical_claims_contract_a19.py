"""Historical-claims contract for gazebo-dynamic/THROUGHPUT.md (#452).

Exact phrases/numbers + sentence-level forbidden upgrades.
Read-only, no simulation, no invented numbers.
"""
import hashlib
import pathlib
import re
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[2]
DOC = ROOT / "gazebo-dynamic" / "THROUGHPUT.md"


class TestThroughputHistoricalClaims(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.txt = DOC.read_text(encoding="utf-8")

    def assertAll(self, tokens):
        for t in tokens:
            self.assertIn(t, self.txt)

    def test_exact_source_pin(self):
        data = DOC.read_bytes()
        self.assertEqual(len(data), 11008)
        self.assertEqual(hashlib.sha256(data).hexdigest(),
                         "8c336bb3995933409d820e65010a25725f93033d57771377e880d1782dc2d8a6")

    def test_provenance_superseded(self):
        self.assertAll(["issue #6", "canonical dynamic base after the #3 integration",
                        "main `9589105`", "earlier `pickplace/` version",
                        "superseded and its enabling patches are dropped from PR #10",
                        "tracker-clamp hunk, superseded by",
                        "Agent 1's PR #9", "untouched here"])

    def test_hardcoded_snapshot(self):
        self.assertAll(["What was hardcoded in the dynamic base (verified in code)",
                        "3 (red/green/blue)", "40 mm / 50 g / 1.3e-5",
                        "0.05 kg / 8 N / cup−20 mm", "x = −0.65 − 0.46·i, belt 3.6 m",
                        "105 mm at x = −0.115/0/+0.115, y = −0.165",
                        "2 per colour, then stacking", "100 mm/s / 6 / 7",
                        "| Sim budget |", "70 s", "0.21 < z < 0.34"])

    def test_default_preservation_and_4colour(self):
        self.assertAll(["defaults exactly preserving the validated scene",
                        "seed 7/42, 6 cubes, 100 mm/s, 50 g, 40 mm, 3 colours",
                        "byte-identical", "seed 7 and seed 42",
                        "6/6 verified", "only for\nnon-default mass/size",
                        "90 mm on a 95 mm pitch (centres ±0.1425/±0.0475)",
                        "q = 91°", "83° (1.45 rad)", "81.8°", "2e-16 rad"])

    def test_failed_withdrawn_never_verified(self):
        self.assertAll(["Measured gate FAILED — former recommended point withdrawn",
                        "Dash ran the measured gate 2026-12-24", "tests 59/59",
                        "150 mm/s, 200 g, gap 4.6 s, 20 cubes, 4 colours, seed 7",
                        "FAILED: verified 1/20, sorted 4/20, dropped 19",
                        "16/20, measured cycle 7.57 s/cube",
                        "13.0 cubes/min claim are withdrawn; do not use them",
                        "analytic cycle (4.28 s)", "~77%", "0.35 m pick window is only 2.33 s",
                        "no single\nfactor is isolated"])

    def test_corrected_verified_separate(self):
        self.assertAll(["measured effective\ncycle 8.73 s", "Dash re-gate 2026-12-25",
                        "48 points", "12/48\nfeasible (only gap 11.0 s)",
                        "60/8.73 = 6.9 cubes/min",
                        "MEASURED-VERIFIED 12/12", "PR #10 merged 2691c363",
                        "cycle 10.36 s/cube", "saturation 0.79%",
                        "100 mm/s belt, 50 g", "arrival gap 11.0 s, 12 cubes, 3 colours",
                        "jittered minimum gap 9.35 s exceeds the measured 8.73 s cycle",
                        "5.5 cubes/min ceiling"])

    def test_no_new_measured_preflight_scoring(self):
        self.assertAll(["No Gazebo in Agent 3's VM (`gz` absent)",
                        "no new measured\nnumbers are claimed here",
                        "skipped_infeasible_preflight` without launching Gazebo",
                        "`--force` overrides for deliberate boundary probes",
                        "scripts/score_run.py`, never controller counters",
                        "checkpoints its CSV row immediately"])

    def test_checks_run_historical(self):
        self.assertAll(["16/16 pass", "byte-identical to pre-#6 generator, seeds 7+42",
                        "6/6 verified", "checked pre-repair; `gz sdf -k` needs Gazebo",
                        "not compiled", "no gz headers in this VM"])

    def test_crash_fixed_historical_unmeasured(self):
        self.assertAll(["head `26b25d3`: tests 61/61", "33.60 s",
                        "SIGABRT at sim t=171.894 s", "still\nUNMEASURED",
                        "cube 19, the last cube, is the\n7th green", "z=0.36+3x0.04=0.48",
                        "z=0.47 is the last finite", "t~=169.0 s", "t~=171.9 s",
                        "only checked box centres", "CARRY_Z_MAX=0.44",
                        "PLACE_Z_MAX=0.42", "partial, with `error`",
                        "counts 0/1 slot points\nare byte-unchanged",
                        "q past Q_MIN (pre-existing"])

    def test_16_of_20_claim_lowered_withdrawn(self):
        self.assertAll(["16/20 at 20 cubes (claim lowered)", "head `1c64af6`: tests 120/120",
                        "174.65 s", "16/20** (dropped 3, missed_pick 1, cycle 8.73 s/cube",
                        "saturation 10.41%, closure 2.84 mm", "claim is withdrawn",
                        "0.3-0.8 rad past Q_MIN", "0.12-0.36 rad",
                        "0.278 m", "0.266 m", "7.65 s, below the measured\n8.73 s cycle",
                        "CARRY_Z_MAX = PLACE_Z", "vmax 0.30/0.12 vs 0.40/0.18",
                        "MEASURED_CYCLE_S` updated to 8.73 s", "REGATE",
                        "The new point is UNMEASURED until Dash re-gates it"])

    def test_closeout_supersession(self):
        self.assertAll(["head `e3aa7c8`: tests 122/122", "12/12 verified",
                        "cycle 10.36 s/cube, saturation 0.79%", "2691c363",
                        "historical and superseded by this result",
                        "skipped and recorded\nbefore Gazebo launches (`--force` overrides)"])

    def test_forbidden_upgrades(self):
        low = self.txt.lower()
        scrubbed = low.translate(str.maketrans("٠١٢٣٤٥٦٧٨٩٫", "0123456789."))
        for phrase in ("former recommended point withdrawn",
                       "claim are withdrawn; do not use them",
                       "claim is withdrawn", "never controller counters",
                       "without launching gazebo", "not compiled",
                       "no new measured\nnumbers are claimed here",
                       "earlier `pickplace/` version of this\nwork is superseded",
                       "past the old crash point) but verified only",
                       "crash 2026-12-25 — layer-3 stacking height (fixed, unmeasured)"):
            scrubbed = scrubbed.replace(phrase, "")
        self.assertIsNone(re.search(
            r"13\.0[^\n]{0,40}\b(valid|verified|recommended|current|passed)\b",
            scrubbed))
        for pat in (
            r"13\.0[^\n]{0,60}(can be used|use again|usable|صالحة|استخدم)",
            r"(صالحة|استخدم)[^\n]{0,60}13\.0",
            r"(failed|withdrawn)[^\n]{0,60}\b(use|production|recommended|current)\b",
            r"\buse\b[^\n]{0,60}(failed|withdrawn)",
            r"(crash|sigabrt)[^\n]{0,60}\b(measured|passed|verified)\b",
            r"\b(measured|passed|verified)\b[^\n]{0,60}(crash|sigabrt)",
            r"new measured numbers[^\n]{0,60}(produced|claimed|agent 3)",
            r"(produced|claimed)[^\n]{0,60}new measured numbers",
            r"\buse\b[^\n]{0,40}13\.0",
            r"13\.0[^\n]{0,60}\b(restored|reinstated)\b",
            r"(استخدام|استخدم|صالحة)[^\n]{0,60}13\.0",
            r"13\.0[^\n]{0,60}(استخدام|استخدم|صالحة)",
            r"\b(deploy|approved)\b[^\n]{0,60}(failed|withdrawn)",
            r"(failed|withdrawn)[^\n]{0,60}\b(deploy|approved)\b",
            r"(crash|sigabrt)[^\n]{0,60}\b(succeeded|confirmed)\b",
            r"\b(succeeded|confirmed)\b[^\n]{0,60}(crash|sigabrt)",
            r"(fresh|new) measured numbers[^\n]{0,60}(came|produced|claimed|agent 3)",
            r"agent 3[^\n]{0,60}(produced|came|claimed)[^\n]{0,40}measured numbers",
            r"preflight[^\n]{0,40}\b(starts|launches|runs)\b[^\n]{0,20}gazebo",
            r"--force[^\n]{0,40}\b(standard|default|normal)\b",
            r"controller counters[^\n]{0,60}\b(score|scoring|determine|determines)\b",
            r"plugin[^\n]{0,60}\b(built|compiled)\b",
            r"pickplace[^\n]{0,60}\b(live|current|canonical)\b",
            r"hardcoded[^\n]{0,60}(today's code|current)",
            r"16/20[^\n]{0,60}\b(reinstated|restored)\b",
            r"13\.0[^\n]{0,60}\b(acceptable|back|reinstate|reinstated)\b",
            r"\breinstate\b[^\n]{0,40}13\.0",
            r"13\.0[^\n]{0,60}(مقبولة|اعتماد)",
            r"(مقبولة|اعتماد)[^\n]{0,60}13\.0",
            r"\bship\b[^\n]{0,60}(failed|withdrawn)",
            r"(failed|withdrawn)[^\n]{0,60}\b(ship|live)\b",
            r"(crash|sigabrt)[^\n]{0,60}\b(works|resolved)\b",
            r"agent 3[^\n]{0,40}measured[^\n]{0,40}(fresh|new) numbers",
            r"preflight[^\n]{0,40}\b(opens|open)\b[^\n]{0,20}gazebo",
            r"--force[^\n]{0,40}\busual\b",
            r"score[^\n]{0,60}controller counters",
            r"plugin[^\n]{0,40}compilation",
            r"pickplace[^\n]{0,60}\bproduction\b",
            r"hardcoded[^\n]{0,60}\bmatches\b",
            r"16/20[^\n]{0,60}\bback\b",
            r"13\.0[^\n]{0,60}\b(fine|allowed|permitted|endorsed)\b",
            r"13\.0[^\n]{0,60}(مسموحة|قبول)",
            r"(مسموحة|قبول)[^\n]{0,60}13\.0",
            r"\brelease\b[^\n]{0,60}(failed|withdrawn)",
            r"(failed|withdrawn)[^\n]{0,60}\b(ready|deployed)\b",
            r"agent 3[^\n]{0,60}\b(got|claimed|produced)\b[^\n]{0,40}(fresh|new) (measurements|measured)",
            r"(fresh|new) measurements[^\n]{0,60}agent 3",
            r"preflight[^\n]{0,40}\b(boots|triggers)\b[^\n]{0,20}gazebo",
            r"gazebo[^\n]{0,40}\b(started|launched|booted|triggered)\b[^\n]{0,30}preflight",
            r"--force[^\n]{0,40}\b(routine|ordinary)\b",
            r"force mode[^\n]{0,40}\bnorm\b",
            r"plugin build[^\n]{0,40}\b(succeeded|worked)\b",
            r"plugin[^\n]{0,60}\bassembled\b",
            r"building the plugin",
            r"pickplace[^\n]{0,60}\b(deployed|active)\b",
            r"hardcoded[^\n]{0,60}\breflects\b",
            r"16/20[^\n]{0,60}\b(returns|valid)\b",
            r"\brestore\b[^\n]{0,40}16/20",
            r"13\.0[^\n]{0,60}\b(okay|permissible|sanctioned|cleared|authorized)\b",
            r"13\.0[^\n]{0,60}(جائزة|إجازة)",
            r"(جائزة|إجازة)[^\n]{0,60}13\.0",
            r"roll out[^\n]{0,60}(failed|withdrawn)",
            r"(failed|withdrawn)[^\n]{0,60}\b(enabled|operational|in service)\b",
            r"(crash|sigabrt)[^\n]{0,60}\b(fixed|passes|operational)\b",
            r"agent 3[^\n]{0,60}\b(obtained|reported)\b[^\n]{0,40}(fresh|new) (data|measurements)",
            r"(fresh|new) (data|measurements)[^\n]{0,60}agent 3",
            r"preflight[^\n]{0,40}\b(invokes|calls|executes)\b[^\n]{0,20}gazebo",
            r"--force[^\n]{0,40}\b(customary|habitual)\b",
            r"force mode[^\n]{0,40}\bexpected\b",
            r"plugin creation",
            r"plugin[^\n]{0,60}\bgenerated\b",
            r"pickplace[^\n]{0,60}\b(enabled|operational|in service)\b",
            r"hardcoded[^\n]{0,60}\b(mirrors|aligns)\b",
            r"hardcoded[^\n]{0,60}describes the code now",
            r"16/20[^\n]{0,60}\b(usable|accepted|approved)\b",
            r"13\.0[^\n]{0,60}\b(legitimate|good)\b",
            r"13\.0[^\n]{0,60}مشروعة",
            r"مشروعة[^\n]{0,60}13\.0",
            r"\bactivate\b[^\n]{0,60}(failed|withdrawn)",
            r"(failed|withdrawn)[^\n]{0,60}\b(running|switched on)\b",
            r"(crash|sigabrt)[^\n]{0,60}\b(cured|stable)\b",
            r"agent 3[^\n]{0,60}\b(collected|gathered)\b[^\n]{0,40}(fresh|new) (readings|data)",
            r"(fresh|new) (readings|data)[^\n]{0,60}agent 3",
            r"preflight[^\n]{0,40}\b(spins up|brings up)\b[^\n]{0,20}gazebo",
            r"gazebo[^\n]{0,40}spun up[^\n]{0,30}preflight",
            r"--force[^\n]{0,40}\b(conventional|typical)\b",
            r"force mode[^\n]{0,40}standard practice",
            r"plugin[^\n]{0,60}\b(created|generation)\b",
            r"pickplace[^\n]{0,60}\b(running|switched on)\b",
            r"hardcoded[^\n]{0,60}\bcorresponds\b",
            r"16/20[^\n]{0,60}\b(legitimate|good)\b",
            r"\breinstate\b[^\n]{0,40}16/20",
            r"13\.0[^\n]{0,60}\b(sound|lawful|proper)\b",
            r"13\.0[^\n]{0,60}سليمة",
            r"سليمة[^\n]{0,60}13\.0",
            r"power on[^\n]{0,60}(failed|withdrawn)",
            r"(failed|withdrawn)[^\n]{0,60}\b(in operation|powered on)\b",
            r"(crash|sigabrt)[^\n]{0,60}\b(healed|robust)\b",
            r"agent 3[^\n]{0,60}\b(acquired|harvested)\b[^\n]{0,40}(fresh|new) (readings|data)",
            r"preflight[^\n]{0,40}\b(fires up|kicks off)\b[^\n]{0,20}gazebo",
            r"gazebo[^\n]{0,40}fired up[^\n]{0,30}preflight",
            r"--force[^\n]{0,40}\b(orthodox|prevailing)\b",
            r"force mode[^\n]{0,40}accepted practice",
            r"plugin[^\n]{0,60}\b(fabricated|fabrication)\b",
            r"pickplace[^\n]{0,60}\b(in operation|powered on)\b",
            r"hardcoded[^\n]{0,60}\bequals\b",
            r"16/20[^\n]{0,60}\b(sound|lawful)\b",
            r"\brevive\b[^\n]{0,40}16/20",
            r"13\.0[^\n]{0,60}\b(in order|kosher)\b",
            r"13\.0[^\n]{0,60}مباحة",
            r"مباحة[^\n]{0,60}13\.0",
            r"switch on[^\n]{0,60}(failed|withdrawn)",
            r"(failed|withdrawn)[^\n]{0,60}\b(active|is on)\b",
            r"(crash|sigabrt)[^\n]{0,60}\b(mended|dependable)\b",
            r"agent 3[^\n]{0,60}\bprocured\b[^\n]{0,40}(fresh|new) (readings|data)",
            r"preflight[^\n]{0,40}turns on[^\n]{0,20}gazebo",
            r"--force[^\n]{0,40}\bestablished\b",
            r"force mode[^\n]{0,40}\bconvention\b",
            r"plugin[^\n]{0,60}\b(manufactured|manufacture)\b",
            r"pickplace[^\n]{0,60}\bin use\b",
            r"hardcoded[^\n]{0,60}\b(identical|agrees)\b",
            r"16/20[^\n]{0,60}\bin order\b",
            r"\bresurrect\b[^\n]{0,40}16/20",
            r"13\.0[^\n]{0,60}\b(above board|upright)\b",
            r"13\.0[^\n]{0,60}حلال",
            r"حلال[^\n]{0,60}13\.0",
            r"\b(turn on|enable)\b[^\n]{0,60}(failed|withdrawn)",
            r"(failed|withdrawn)[^\n]{0,60}\bengaged\b",
            r"(crash|sigabrt)[^\n]{0,60}\b(repaired|trustworthy)\b",
            r"agent 3[^\n]{0,60}\b(secured|sourced)\b[^\n]{0,40}(fresh|new) (readings|data)",
            r"preflight[^\n]{0,40}\b(activates|powers up)\b[^\n]{0,20}gazebo",
            r"--force[^\n]{0,40}\bnorm\b",
            r"force mode[^\n]{0,40}prevailing practice",
            r"plugin[^\n]{0,60}\bmachined\b",
            r"pickplace[^\n]{0,60}\bengaged\b",
            r"hardcoded[^\n]{0,60}\bcongruent\b",
            r"16/20[^\n]{0,60}\babove board\b",
            r"bring back[^\n]{0,40}16/20",
            r"13\.0[^\n]{0,60}\b(stands|standing)\b",
            r"switch[^\n]{0,40}(failed|withdrawn)[^\n]{0,40}\bon\b",
            r"(crash|sigabrt)[^\n]{0,60}\b(reliable|reliability)\b",
            r"force mode[^\n]{0,40}\b(customary|custom)\b",
            r"13\.0[^\n]{0,60}\b(remains|in effect|in force|holds|operative)\b",
            r"turn[^\n]{0,40}(failed|withdrawn)[^\n]{0,40}\bon\b",
            r"\breactivate\b[^\n]{0,60}(failed|withdrawn)",
            r"(failed|withdrawn)[^\n]{0,60}used again",
            r"(crash|sigabrt)[^\n]{0,60}\b(solid|sorted)\b",
            r"force mode[^\n]{0,40}usual way",
            r"--force[^\n]{0,40}common choice",
            r"agent 3[^\n]{0,60}(fresh|new) numbers",
            r"preflight[^\n]{0,40}brings[^\n]{0,30}online",
            r"plugin[^\n]{0,60}put together",
            r"hardcoded[^\n]{0,60}up to date",
            r"16/20[^\n]{0,60}counts again",
            r"13\.0[^\n]{0,60}\bapplicable\b",
            r"(switch|put)[^\n]{0,60}(failed|withdrawn)[^\n]{0,60}into service",
            r"(crash|sigabrt)[^\n]{0,60}\bsettled\b",
            r"force mode[^\n]{0,40}go-to",
            r"--force[^\n]{0,40}preferred route",
            r"agent 3[^\n]{0,60}(fresh|new) figures",
            r"preflight[^\n]{0,40}gets gazebo going",
            r"plugin[^\n]{0,60}pieced together",
            r"13\.0[^\n]{0,60}\b(in play|number to use)\b",
            r"13\.0[^\n]{0,60}سارية",
            r"سارية[^\n]{0,60}13\.0",
            r"return[^\n]{0,60}(failed|withdrawn)[^\n]{0,60}(duty|service)",
            r"أعد[^\n]{0,80}المسحوبة[^\n]{0,40}الخدمة",
            r"(crash|sigabrt)[^\n]{0,60}\bis over\b",
            r"الانهيار[^\n]{0,40}انتهت",
            r"force mode[^\n]{0,40}preferred way",
            r"--force[^\n]{0,40}go-to route",
            r"وضع القوة[^\n]{0,60}المفضل",
            r"agent 3[^\n]{0,60}(fresh|new) stats",
            r"الوكيل 3[^\n]{0,60}أرقام جديدة",
            r"preflight[^\n]{0,40}\bwakes\b[^\n]{0,20}gazebo",
            r"preflight[^\n]{0,40}gets gazebo running",
            r"plugin[^\n]{0,60}\b(cobbled|constructed)\b",
            r"hardcoded[^\n]{0,60}\bcontemporary\b",
            r"16/20[^\n]{0,60}counts once more",
            r"pickplace[^\n]{0,60}operating version",
            r"13\.0[^\n]{0,60}\b(figure to quote|still applies)\b",
            r"13\.0[^\n]{0,60}المعتمد",
            r"المعتمد[^\n]{0,60}13\.0",
            r"bring[^\n]{0,60}(failed|withdrawn)[^\n]{0,60}into action",
            r"return[^\n]{0,60}(failed|withdrawn)[^\n]{0,40}to work",
            r"(crash|sigabrt)[^\n]{0,60}\b(behind us|done and dusted)\b",
            r"الانهيار[^\n]{0,40}خلصت",
            r"force mode[^\n]{0,40}favoured route",
            r"--force[^\n]{0,40}first choice",
            r"agent 3[^\n]{0,60}(fresh|new) metrics",
            r"الوكيل 3[^\n]{0,60}قياسات جديدة",
            r"preflight[^\n]{0,40}\brouses\b[^\n]{0,20}gazebo",
            r"preflight[^\n]{0,40}gets gazebo moving",
            r"preflight[^\n]{0,40}brings gazebo to life",
            r"plugin[^\n]{0,60}\b(knocked together|fashioned)\b",
            r"hardcoded[^\n]{0,60}present-day",
            r"16/20[^\n]{0,60}tallies again",
            r"pickplace[^\n]{0,60}working version",
        ):
            self.assertIsNone(re.search(pat, scrubbed), pat)
        for sentence in re.split(r"[.\n]", scrubbed):
            words = set(re.findall(r"[a-z0-9./-]+", sentence))
            if "13.0" in sentence and words & {"valid", "verified", "recommended", "current", "passed"}:
                self.fail(f"13.0 upgrade: {sentence!r}")
            if words & {"withdrawn", "failed"} and words & {"recommended", "current"} \
                    and "former" not in words:
                self.fail(f"withdrawn upgrade: {sentence!r}")
            if "sigabrt" in words and words & {"passed", "verified", "measured"}:
                self.fail(f"crash upgrade: {sentence!r}")
            if "16/20" in sentence and words & {"restored", "verified", "passed"} \
                    and "vision" not in words and "only" not in words:
                self.fail(f"16/20 upgrade: {sentence!r}")
            if "preflight" in words and "launch" in sentence and "without" not in words \
                    and "before" not in words:
                self.fail(f"preflight launch upgrade: {sentence!r}")
            if "controller" in words and "counters" in words and "scoring" in sentence:
                self.fail(f"counter scoring upgrade: {sentence!r}")
            if "plugin" in words and "compiled" in words and "not" not in words:
                self.fail(f"plugin compiled upgrade: {sentence!r}")
            if "pickplace" in sentence and words & {"current", "canonical"}:
                self.fail(f"pickplace current upgrade: {sentence!r}")
            if "hardcoded" in words and "current" in words:
                self.fail(f"hardcoded current upgrade: {sentence!r}")
            if "force" in sentence and "default" in words:
                self.fail(f"force default upgrade: {sentence!r}")


if __name__ == "__main__":
    unittest.main()
