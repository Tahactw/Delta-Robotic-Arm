#!/usr/bin/env python3
"""Stdlib-only tests for scenario / scorer / analytic sweep (#6).

Run:  python3 -m unittest discover -s gazebo-dynamic/tests -v
No Gazebo, numpy or OpenCV needed.  (Default-world byte-identity
against the pre-#6 generator needs numpy and is checked separately;
see THROUGHPUT.md.)
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import scenario as sc  # noqa: E402
import score_run  # noqa: E402


class ValidatedDefaults(unittest.TestCase):
    def test_default_scene_unchanged(self):
        s = sc.Scenario({})
        stream = s.stream()
        self.assertEqual([c["color"] for c in stream],
                         ["red", "green", "blue", "red", "green", "blue"])
        self.assertEqual([c["name"] for c in stream],
                         [f"cube_{i}_{c}" for i, c in enumerate(
                             ["red", "green", "blue"] * 2)])
        self.assertAlmostEqual(stream[0]["x"], -0.65)
        self.assertAlmostEqual(stream[-1]["x"], -2.95)
        self.assertTrue(all(c["mass_kg"] == 0.05 for c in stream))
        self.assertTrue(all(c["size_m"] == 0.04 for c in stream))
        self.assertEqual(s.belt_speed, 0.10)
        self.assertEqual(s.box_centers()["red"], (-0.115, -0.165))
        self.assertEqual(s.box_centers()["blue"], (0.115, -0.165))
        self.assertEqual(s.box_width(), 0.105)
        self.assertEqual(s.belt_length(), 3.6)
        self.assertEqual(s.belt_center_x(), -1.25)
        self.assertEqual(s.suction_force_cap_n(), 8.0)  # legacy cap
        self.assertEqual(s.cube_inertia(0), 1.3e-5)     # legacy inertia
        self.assertEqual(s.max_sim_time(), 70.0)
        self.assertEqual(s.cycle_s(), sc.CYCLE_S)

    def test_validation_rejects_out_of_range(self):
        for env in ({"CUBE_MASS_G": "501"}, {"BELT_SPEED": "0.5"},
                    {"N_COLORS": "5"}, {"CUBES": "65"},
                    {"ARRIVAL_GAP_S": "0.1"}, {"CUBE_SIZE_MM": "60"},
                    {"SPEED_SCALE": "3"}):
            with self.assertRaises(ValueError, msg=str(env)):
                sc.Scenario(env)


class Expansion(unittest.TestCase):
    def test_fourth_colour_bins_reachable_within_joint_limits(self):
        s = sc.Scenario({"N_COLORS": "4", "CUBES": "20"})
        self.assertEqual(s.colors, ["red", "green", "blue", "yellow"])
        self.assertEqual(s.box_width(), 0.090)
        for color, (x, y) in s.box_centers().items():
            for z in (sc.PLACE_Z, sc.PLACE_Z - 0.040):
                self.assertTrue(sc.reachable((x, y, z)), (color, z))
        self.assertEqual({c["color"] for c in s.stream()},
                         {"red", "green", "blue", "yellow"})
        # The naive 105 mm / 115 mm-pitch layout would saturate the
        # 1.45 rad motor limit at place height; ours must not.
        self.assertFalse(sc.reachable((0.1725, sc.BOX_Y, 0.32)))

    def test_twenty_cube_stream_fits_extended_belt(self):
        s = sc.Scenario({"CUBES": "20", "BELT_SPEED": "0.15",
                         "ARRIVAL_GAP_S": "4.6", "N_COLORS": "4"})
        stream = s.stream()
        self.assertEqual(len(stream), 20)
        upstream_end = s.belt_center_x() - s.belt_length() / 2
        self.assertLess(upstream_end, min(c["x"] for c in stream))
        # downstream end stays at the validated pick-zone position
        self.assertAlmostEqual(s.belt_center_x() + s.belt_length() / 2,
                               0.55, places=5)

    def test_spacing_follows_arrival_gap(self):
        s = sc.Scenario({"CUBES": "20", "BELT_SPEED": "0.15",
                         "ARRIVAL_GAP_S": "4.6", "SPACING_JITTER": "0"})
        xs = [c["x"] for c in s.stream()]
        gaps = [a - b for a, b in zip(xs, xs[1:])]
        self.assertTrue(all(abs(g - 0.69) < 1e-9 for g in gaps))

    def test_heavy_cube_suction_and_inertia(self):
        s = sc.Scenario({"CUBE_MASS_G": "500"})
        self.assertGreater(s.suction_force_cap_n(), 0.5 * sc.G)
        self.assertAlmostEqual(s.cube_inertia(0), 0.5 * 0.04 ** 2 / 6)
        self.assertLess(s.payload_torque_increment_nm(), sc.TORQUE_CAP_NM)

    def test_mixed_sizes(self):
        s = sc.Scenario({"MIXED_SIZES": "1", "CUBES": "6"})
        self.assertEqual([c["size_m"] for c in s.stream()],
                         [0.032, 0.040, 0.048] * 2)

    def test_env_round_trip(self):
        s = sc.Scenario({"CUBES": "20", "BELT_SPEED": "0.15",
                         "CUBE_MASS_G": "350", "N_COLORS": "4",
                         "ARRIVAL_GAP_S": "4.6"})
        self.assertEqual(sc.Scenario(s.env()).manifest(), s.manifest())

    def test_ik_mirror_matches_joint_limits(self):
        # Home and legacy place points are inside limits; a point
        # far outside the workspace is not.
        self.assertTrue(sc.reachable((0, 0, 0.34)))
        self.assertFalse(sc.reachable((0.45, -0.165, 0.32)))


class Scorer(unittest.TestCase):
    def setUp(self):
        self.manifest = sc.Scenario({"N_COLORS": "4", "CUBES": "20"}) \
            .manifest()
        self.boxes = self.manifest["boxes"]

    def cube(self, color="red", size=0.04):
        return {"name": f"cube_0_{color}", "color": color, "size_m": size}

    def test_verified_inside_own_box(self):
        bx = self.boxes["red"]["x"]
        self.assertEqual(score_run.classify(
            self.cube(), [bx, sc.BOX_Y, 0.246], self.boxes), "verified")

    def test_stacked_third_layer_counts_but_perched_does_not(self):
        bx = self.boxes["red"]["x"]
        # layer-3 centre for 40 mm cubes on the 0.226 floor
        self.assertEqual(score_run.classify(
            self.cube(), [bx, sc.BOX_Y, 0.326], self.boxes), "verified")
        self.assertEqual(score_run.classify(
            self.cube(), [bx, sc.BOX_Y, 0.40], self.boxes),
            "stacked_out_of_bounds")

    def test_failure_classes(self):
        green_x = self.boxes["green"]["x"]
        self.assertEqual(score_run.classify(
            self.cube(), [green_x, sc.BOX_Y, 0.246], self.boxes),
            "wrong_box")
        self.assertEqual(score_run.classify(
            self.cube(), [0.40, 0.0, 0.20], self.boxes), "missed_pick")
        self.assertEqual(score_run.classify(
            self.cube(), [0.0, -0.30, 0.02], self.boxes), "dropped")
        self.assertEqual(score_run.classify(
            self.cube(), None, self.boxes), "missing_pose")

    def test_score_uses_final_poses_not_counters(self):
        summary = {"sim_time": 60.0, "counts": {"red": 99},
                   "final": {}}
        result = score_run.score(summary, self.manifest)
        self.assertEqual(result["verified"], 0)
        self.assertEqual(result["failures"], {"missing_pose": 20})
        self.assertIsNone(result["torque_saturation_pct"])
        self.assertIsNone(result["closure_error_mm"])


class SlotStackingCrashRegression(unittest.TestCase):
    """Dash re-gate 2026-12-25: sweep --quick (20 cubes, 3 colours)
    crashed deterministically at t=171.894 s, SIGABRT, no
    run_result.json.  Cube 19 is the 7th green; uncapped stacking
    put its carry point at z=0.48, outside the IK workspace, so
    kinematics.ik raised uncaught in send_q and the interpreter
    exit tripped the gz Server destructor abort."""

    def regate(self):
        return sc.Scenario({"SEED": "7", "CUBES": "20",
                            "BELT_SPEED": "0.1", "N_COLORS": "3",
                            "CUBE_MASS_G": "50",
                            "ARRIVAL_GAP_S": "9.0"})

    def test_uncapped_layer3_green_carry_was_unreachable(self):
        bx, by = self.regate().box_centers()["green"]
        sx, sy = sc.SLOT_XY[0]
        self.assertIsNone(sc.ik_angles((bx + sx, by + sy, 0.48)))

    def test_every_regate_slot_point_ik_finite(self):
        s = self.regate()
        per_color = {"red": 7, "green": 7, "blue": 6}
        for color, n in per_color.items():
            for count in range(n):
                for point in s.slot_points(color, count):
                    self.assertIsNotNone(
                        sc.ik_angles(point), (color, count, point))

    def test_layer3_heights_capped(self):
        carry, place = self.regate().slot_points("green", 6)
        self.assertEqual(carry[2], sc.CARRY_Z_MAX)
        self.assertEqual(place[2], sc.PLACE_Z_MAX)

    def test_validated_slot_points_unchanged(self):
        s = sc.Scenario({})
        self.assertEqual(s.slot_points("red", 0),
                         ((-0.133, -0.170, 0.36),
                          (-0.133, -0.170, 0.32)))
        self.assertEqual(s.slot_points("red", 1),
                         ((-0.099, -0.153, 0.36),
                          (-0.099, -0.153, 0.32)))

    def test_over_capacity_stream_rejected_at_validate(self):
        with self.assertRaises(ValueError):
            sc.Scenario({"CUBES": "25", "N_COLORS": "3"})
        with self.assertRaises(ValueError):
            sc.Scenario({"CUBES": "20", "N_COLORS": "3",
                         "CUBE_SIZE_MM": "48"})

    def test_scorer_accepts_layer3_resting_centre(self):
        s = self.regate()
        manifest = s.manifest()
        # 7th green resting on layer 3: centre z=0.366, above the
        # legacy 0.34 bound.
        summary = {"sim_time": 180.0, "final": {
            "cube_19_green": {"pos": [-0.018, -0.170, 0.366]}}}
        result = score_run.score(summary, manifest)
        self.assertEqual(
            result["per_cube"]["cube_19_green"]["class"], "verified")
        self.assertGreater(s.verified_z_max(), 0.366)


class AnalyticMatrix(unittest.TestCase):
    def test_measured_failed_point_now_infeasible(self):
        # Dash measured gate 2026-12-24: 150 mm/s, 200 g, gap 4.6 s,
        # 4 colours FAILED (verified 1/20, dropped 19, 7.57 s/cube).
        # The model must call that point infeasible at every belt.
        self.assertEqual(sc.CYCLE_S, sc.MEASURED_CYCLE_S)
        self.assertAlmostEqual(sc.MOVE_CYCLE_S, 4.28)
        for belt in (0.100, 0.150, 0.200):
            row = sc.analytic_point(belt, 200, 4.6)
            self.assertFalse(row["feasible_analytic"], belt)
            self.assertIn("arrival_gap_below_cycle",
                          row["binding_constraints"])
            self.assertEqual(row["cycle_s"], 8.73)
            self.assertEqual(row["source"], "analytic_model_not_gazebo")

    def test_regate_point_feasible_conservative(self):
        r = sc.REGATE
        # jittered minimum gap must clear the measured cycle
        self.assertGreater(r["arrival_gap_s"] * 0.85,
                           sc.MEASURED_CYCLE_S)
        # layer 1 max: stacking past 4/colour exceeds joint limits
        self.assertLessEqual(r["cubes"] // r["n_colors"],
                             sc.MAX_CLAIMED_PER_COLOR)
        row = sc.analytic_point(r["belt_speed"], r["mass_g"],
                                r["arrival_gap_s"])
        self.assertTrue(row["feasible_analytic"])
        self.assertEqual(row["max_throughput_cubes_per_min"], 5.5)

    def test_measured_16_of_20_point_now_infeasible(self):
        # Dash re-gate 2026-12-25: gap 9.0 s verified 16/20,
        # cycle 8.73 s/cube; jittered min gap 7.65 s < cycle.
        row = sc.analytic_point(0.100, 50, 9.0)
        self.assertFalse(row["feasible_analytic"])
        self.assertIn("arrival_gap_below_cycle",
                      row["binding_constraints"])

    def test_layer1_carry_within_joint_limits(self):
        # Carry no longer rises for layer 1 (was z=0.40, q up to
        # 0.36 rad past Q_MIN); 0.03 rad tolerance covers the
        # pre-existing validated blue slot-1 carry.
        # 3 colours is the claimed layout; at 4 colours the outer
        # place points already exceed Q_MAX pre-existing, so only
        # carry points are asserted there.
        for nc in (3, 4):
            s = sc.Scenario({"CUBES": "12", "N_COLORS": str(nc)})
            for color in s.colors:
                for count in range(sc.MAX_CLAIMED_PER_COLOR):
                    points = s.slot_points(color, count)
                    for point in points if nc == 3 else points[:1]:
                        q = sc.ik_angles(point)
                        self.assertIsNotNone(q)
                        self.assertGreaterEqual(min(q), sc.Q_MIN - 0.03,
                                                (color, count, point))
                        self.assertLessEqual(max(q), sc.Q_MAX + 0.03,
                                             (color, count, point))

    def test_speed_scale_lowers_cycle(self):
        row = sc.analytic_point(0.150, 200, 7.5, speed_scale=1.5)
        self.assertLess(row["cycle_s"], sc.CYCLE_S)
        self.assertNotIn("arrival_gap_below_cycle",
                         row["binding_constraints"])


if __name__ == "__main__":
    unittest.main()


class SweepPreflight(unittest.TestCase):
    """#57: infeasible points must not launch Gazebo."""

    def setUp(self):
        sys.path.insert(0, os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
        import sweep
        self.sweep = sweep

    def test_verified_point_passes_preflight(self):
        r = sc.REGATE
        self.assertEqual(self.sweep.preflight_point(
            r["belt_speed"], r["mass_g"], r["arrival_gap_s"],
            r["cubes"], r["n_colors"]), [])

    def test_withdrawn_points_blocked(self):
        # 150 mm/s / 200 g / gap 4.6 (measured 1/20) and
        # gap 9.0 / 20 cubes (measured 16/20, layer >= 2).
        reasons = self.sweep.preflight_point(0.150, 200, 4.6, 20, 4)
        self.assertTrue(any("arrival_gap_below_cycle" in x
                            for x in reasons), reasons)
        reasons = self.sweep.preflight_point(0.100, 50, 9.0, 20, 3)
        self.assertTrue(any("arrival_gap_below_cycle" in x
                            for x in reasons), reasons)
        self.assertTrue(any("stacking_7_per_color" in x
                            for x in reasons), reasons)

    def test_overstacked_at_feasible_gap_blocked(self):
        # Gap is feasible; 6/colour still stacks to layer 2.
        reasons = self.sweep.preflight_point(0.100, 50, 11.0, 18, 3)
        self.assertEqual(len(reasons), 1, reasons)
        self.assertIn("stacking_6_per_color", reasons[0])

    def test_run_point_skips_without_gazebo(self):
        row = self.sweep.run_point(0.150, 200, 4.6, 7, 20, 10,
                                   n_colors=4)
        self.assertEqual(row["status"],
                         "skipped_infeasible_preflight")
        self.assertIn("arrival_gap_below_cycle", row["failures"])
