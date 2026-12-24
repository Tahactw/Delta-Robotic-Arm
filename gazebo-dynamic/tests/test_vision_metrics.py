"""Synthetic metrics/tracker edge-case tests for scripts/vision.py.

Issue #42 (P-sim-B audit gap): partial, merged, and occlusion edge
cases for the *pure* logic -- ``evaluate_detections``,
``count_id_switches``, ``RunMetrics``, ``Tracker``, ``select_target``,
geometry and HSV-range building -- without Gazebo and without needing
OpenCV. ``vision.py`` imports ``cv2`` at module level, so when cv2 is
not installed a minimal stub is installed in ``sys.modules`` purely to
satisfy that import; no test here calls a cv2-backed function
(``detect``/``sample_hsv`` pixel paths stay covered by
``test_vision.py`` where opencv is available). When cv2 is installed
the real module is used and nothing is stubbed.

All expectations are derived from the documented contracts in
vision.py (gate inclusive, merged excluded from TP/FP, occlusion
coast/expiry, global assignment), not copied from observed output.

Run: python3 -m unittest discover -s gazebo-dynamic/tests \
         -p 'test_vision_metrics.py' -v
Requires numpy (vision.py dependency); opencv NOT required.
"""
import math
import os
import sys
import types
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

try:
    import cv2  # noqa: F401  (real opencv when available)
    CV2_STUBBED = False
except ImportError:
    # vision.py only needs the name to exist at import time; the pure
    # functions tested here never call into cv2. Any accidental call
    # fails loudly instead of silently passing on a fake.
    _stub = types.ModuleType("cv2")

    def _missing(name):
        raise RuntimeError(
            "cv2.%s called from a pure-logic test; pixel paths belong "
            "in test_vision.py with real opencv" % name)

    _stub.__getattr__ = _missing
    sys.modules["cv2"] = _stub
    CV2_STUBBED = True

import vision


def det(color, x, y, merged=False, partial=False):
    return {"color": color, "x": x, "y": y, "u": 0, "v": 0,
            "bbox": (0, 0, 10, 10), "merged": merged, "partial": partial}


def truth(color, x, y, gid=None):
    item = {"color": color, "x": x, "y": y}
    if gid is not None:
        item["id"] = gid
    return item


class TestEvaluatePartialMerged(unittest.TestCase):
    def test_partial_detection_still_counts_as_true_positive(self):
        # Edge-of-frame partial blobs are kept by detect() with lower
        # confidence; metrics must not silently drop them.
        ev = vision.evaluate_detections(
            [det("red", -0.50, 0.0, partial=True)],
            [truth("red", -0.50, 0.0)])
        self.assertEqual((ev["tp"], ev["fp"], ev["fn"]), (1, 0, 0))
        self.assertEqual(ev["precision"], 1.0)
        self.assertEqual(ev["recall"], 1.0)

    def test_merged_blob_is_neither_tp_nor_fp_but_truths_are_fn(self):
        # Two same-colour cubes merged into one blob: the blob must not
        # inflate precision as a TP nor count as FP; both truths are
        # unmatched, so recall honestly shows 0.
        ev = vision.evaluate_detections(
            [det("red", -0.50, 0.0, merged=True)],
            [truth("red", -0.52, 0.0), truth("red", -0.48, 0.0)])
        self.assertEqual((ev["tp"], ev["fp"], ev["fn"]), (0, 0, 2))
        self.assertIsNone(ev["precision"])  # no usable detections
        self.assertEqual(ev["recall"], 0.0)
        self.assertEqual(ev["merged"], 1)
        self.assertEqual(len(ev["missed"]), 2)

    def test_merged_plus_clean_detection_of_other_cube(self):
        ev = vision.evaluate_detections(
            [det("red", -0.50, 0.0, merged=True),
             det("green", -0.40, 0.05)],
            [truth("red", -0.52, 0.0), truth("red", -0.48, 0.0),
             truth("green", -0.40, 0.05)])
        self.assertEqual((ev["tp"], ev["fp"], ev["fn"]), (1, 0, 2))
        self.assertEqual(ev["precision"], 1.0)
        self.assertAlmostEqual(ev["recall"], 1.0 / 3.0)

    def test_gate_is_inclusive_and_beyond_gate_is_fp_and_fn(self):
        at_gate = vision.evaluate_detections(
            [det("blue", 0.03, 0.0)], [truth("blue", 0.0, 0.0)],
            max_dist_m=0.03)
        self.assertEqual((at_gate["tp"], at_gate["fp"], at_gate["fn"]),
                         (1, 0, 0))
        beyond = vision.evaluate_detections(
            [det("blue", 0.0301, 0.0)], [truth("blue", 0.0, 0.0)],
            max_dist_m=0.03)
        self.assertEqual((beyond["tp"], beyond["fp"], beyond["fn"]),
                         (0, 1, 1))

    def test_wrong_colour_never_matches(self):
        ev = vision.evaluate_detections(
            [det("green", -0.50, 0.0)], [truth("red", -0.50, 0.0)])
        self.assertEqual((ev["tp"], ev["fp"], ev["fn"]), (0, 1, 1))
        self.assertEqual(ev["precision"], 0.0)
        self.assertEqual(ev["recall"], 0.0)

    def test_duplicate_detections_one_tp_one_fp_closest_wins(self):
        # Global nearest assignment: the closer duplicate takes the
        # truth regardless of list order; the other is a false positive.
        for dets in ([det("red", 0.020, 0.0), det("red", 0.005, 0.0)],
                     [det("red", 0.005, 0.0), det("red", 0.020, 0.0)]):
            ev = vision.evaluate_detections(dets, [truth("red", 0.0, 0.0)])
            self.assertEqual((ev["tp"], ev["fp"], ev["fn"]), (1, 1, 0))
            self.assertAlmostEqual(ev["pos_error_mm_mean"], 5.0)
            self.assertAlmostEqual(ev["pos_error_mm_max"], 5.0)

    def test_position_error_mean_and_max_in_mm(self):
        ev = vision.evaluate_detections(
            [det("red", 0.003, 0.004), det("green", 0.10, 0.012)],
            [truth("red", 0.0, 0.0), truth("green", 0.10, 0.0)])
        # 3-4-5 triangle = 5 mm; green offset = 12 mm.
        self.assertAlmostEqual(ev["pos_error_mm_mean"], 8.5)
        self.assertAlmostEqual(ev["pos_error_mm_max"], 12.0)

    def test_empty_inputs_give_none_not_zero_division(self):
        ev = vision.evaluate_detections([], [])
        self.assertEqual((ev["tp"], ev["fp"], ev["fn"]), (0, 0, 0))
        self.assertIsNone(ev["precision"])
        self.assertIsNone(ev["recall"])
        self.assertIsNone(ev["pos_error_mm_mean"])
        only_truth = vision.evaluate_detections([], [truth("red", 0, 0)])
        self.assertIsNone(only_truth["precision"])
        self.assertEqual(only_truth["recall"], 0.0)
        only_det = vision.evaluate_detections([det("red", 0, 0)], [])
        self.assertEqual(only_det["precision"], 0.0)
        self.assertIsNone(only_det["recall"])


class TestIdSwitchesOcclusion(unittest.TestCase):
    def test_occlusion_gap_same_id_is_not_a_switch(self):
        frames = [
            ([truth("red", 0.0, 0.0, gid=1)],
             [{"id": 7, "color": "red", "x": 0.0, "y": 0.0}]),
            ([truth("red", 0.05, 0.0, gid=1)], []),  # occluded frame
            ([truth("red", 0.10, 0.0, gid=1)],
             [{"id": 7, "color": "red", "x": 0.10, "y": 0.0}]),
        ]
        self.assertEqual(vision.count_id_switches(frames), 0)

    def test_new_id_after_occlusion_is_one_switch(self):
        frames = [
            ([truth("red", 0.0, 0.0, gid=1)],
             [{"id": 7, "color": "red", "x": 0.0, "y": 0.0}]),
            ([truth("red", 0.05, 0.0, gid=1)], []),
            ([truth("red", 0.10, 0.0, gid=1)],
             [{"id": 9, "color": "red", "x": 0.10, "y": 0.0}]),
            ([truth("red", 0.15, 0.0, gid=1)],
             [{"id": 9, "color": "red", "x": 0.15, "y": 0.0}]),
        ]
        self.assertEqual(vision.count_id_switches(frames), 1)

    def test_identity_swap_between_two_cubes_counts_two(self):
        frame1 = ([truth("red", 0.0, 0.0, gid=1),
                   truth("red", 0.10, 0.0, gid=2)],
                  [{"id": 7, "color": "red", "x": 0.0, "y": 0.0},
                   {"id": 8, "color": "red", "x": 0.10, "y": 0.0}])
        frame2 = ([truth("red", 0.0, 0.0, gid=1),
                   truth("red", 0.10, 0.0, gid=2)],
                  [{"id": 8, "color": "red", "x": 0.0, "y": 0.0},
                   {"id": 7, "color": "red", "x": 0.10, "y": 0.0}])
        self.assertEqual(vision.count_id_switches([frame1, frame2]), 2)

    def test_out_of_gate_and_wrong_colour_do_not_match(self):
        frames = [
            ([truth("red", 0.0, 0.0, gid=1)],
             [{"id": 7, "color": "red", "x": 0.0, "y": 0.0}]),
            # Far track and wrong-colour track at the cube: no match,
            # so no switch is recorded for either.
            ([truth("red", 0.0, 0.0, gid=1)],
             [{"id": 8, "color": "red", "x": 0.20, "y": 0.0},
              {"id": 9, "color": "green", "x": 0.0, "y": 0.0}]),
            ([truth("red", 0.0, 0.0, gid=1)],
             [{"id": 7, "color": "red", "x": 0.0, "y": 0.0}]),
        ]
        self.assertEqual(vision.count_id_switches(frames), 0)


class TestTrackerMergedPartialOcclusion(unittest.TestCase):
    def test_merged_detection_coasts_tracks_and_creates_none(self):
        tracker = vision.Tracker()
        tracker.update([det("red", -0.52, 0.0), det("red", -0.48, 0.0)], 0.0)
        tracker.update([det("red", -0.515, 0.0), det("red", -0.475, 0.0)], 0.1)
        ids_before = sorted(tr["id"] for tr in tracker.tracks)
        # Cubes touch: one merged blob at the midpoint. Neither track
        # may be assigned to it and no third track may appear.
        tracker.update([det("red", -0.495, 0.0, merged=True)], 0.2)
        self.assertEqual(sorted(tr["id"] for tr in tracker.tracks), ids_before)
        self.assertEqual(tracker.stats["merged_skipped"], 1)
        self.assertTrue(all(tr["missed"] == 1 for tr in tracker.tracks))
        self.assertTrue(all(tr["last_t"] == 0.1 for tr in tracker.tracks))

    def test_partial_detection_updates_existing_track(self):
        tracker = vision.Tracker()
        tracker.update([det("green", -0.80, 0.0)], 0.0)
        # Partial (edge-of-frame) detections are usable, unlike merged.
        tracker.update([det("green", -0.795, 0.0, partial=True)], 0.1)
        self.assertEqual(len(tracker.tracks), 1)
        self.assertEqual(tracker.tracks[0]["hits"], 2)
        self.assertEqual(len(tracker.confirmed()), 1)

    def test_occlusion_coast_reacquires_same_id_at_predicted_place(self):
        tracker = vision.Tracker(max_coast_s=0.8)
        # 0.10 m/s in +x: 10 mm per 0.1 s frame.
        for i in range(4):
            tracker.update([det("blue", -0.70 + 0.01 * i, 0.02)], i * 0.1)
        track_id = tracker.tracks[0]["id"]
        # Occluded for 0.5 s (inside coast), reappears where constant
        # velocity predicts: x = -0.67 + 0.10*0.5 = -0.62 at t=0.8.
        tracker.update([], 0.5)
        tracker.update([det("blue", -0.62, 0.02)], 0.8)
        self.assertEqual(len(tracker.tracks), 1)
        self.assertEqual(tracker.tracks[0]["id"], track_id)
        self.assertEqual(tracker.stats["dropped"], 0)

    def test_expiry_boundary_and_dropped_vs_tentative(self):
        tracker = vision.Tracker(max_coast_s=0.8)
        tracker.update([det("red", -0.60, 0.0)], 0.0)
        tracker.update([det("red", -0.595, 0.0)], 0.1)  # confirmed
        tracker.update([det("green", -0.60, 0.05)], 0.1)  # tentative
        # Exactly max_coast_s after last sighting: still alive
        # (expiry is strictly greater-than).
        tracker.update([], 0.9)
        self.assertEqual(len(tracker.tracks), 2)
        tracker.update([], 0.91)
        self.assertEqual(len(tracker.tracks), 0)
        self.assertEqual(tracker.stats["dropped"], 1)
        self.assertEqual(tracker.stats["dropped_tentative"], 1)
        # IDs are never reused after expiry.
        tracker.update([det("red", -0.40, 0.0)], 1.0)
        self.assertEqual(tracker.tracks[0]["id"], 2)

    def test_gate_grows_while_coasting_but_is_capped(self):
        tracker = vision.Tracker(max_coast_s=5.0, gate_m=0.045,
                                 max_speed=0.40, initial_vx=0.0)
        tracker.update([det("red", 0.0, 0.0)], 0.0)
        tracker.update([det("red", 0.0, 0.0)], 0.1)
        # After 0.4 s unseen gate = 0.045 + 0.40*0.4*0.5 = 0.125 m, so
        # a reappearance 0.10 m away (beyond the base gate) reacquires.
        tracker.update([det("red", 0.10, 0.0)], 0.5)
        self.assertEqual(len(tracker.tracks), 1)
        self.assertEqual(tracker.tracks[0]["hits"], 3)

        far = vision.Tracker(max_coast_s=5.0, gate_m=0.045,
                             max_speed=0.40, initial_vx=0.0)
        far.update([det("red", 0.0, 0.0)], 0.0)
        far.update([det("red", 0.0, 0.0)], 0.1)
        # Gate caps at 0.14 m: 0.20 m away after a long coast is a new
        # track, not a swallow of a different cube.
        far.update([det("red", 0.20, 0.0)], 2.0)
        self.assertEqual(len(far.tracks), 2)

    def test_wrong_colour_detection_does_not_steal_track(self):
        tracker = vision.Tracker()
        tracker.update([det("red", -0.60, 0.0)], 0.0)
        tracker.update([det("green", -0.595, 0.0)], 0.1)
        self.assertEqual(len(tracker.tracks), 2)
        red = [tr for tr in tracker.tracks if tr["color"] == "red"][0]
        self.assertEqual(red["hits"], 1)
        self.assertEqual(red["missed"], 1)

    def test_global_assignment_independent_of_detection_order(self):
        # Two same-colour tracks 30 mm apart; detections listed in
        # reverse order must still pair each track with its own cube.
        for order in (0, 1):
            tracker = vision.Tracker(initial_vx=0.0)
            tracker.update([det("red", 0.0, 0.0), det("red", 0.03, 0.0)], 0.0)
            dets = [det("red", 0.002, 0.0), det("red", 0.032, 0.0)]
            if order:
                dets.reverse()
            tracker.update(dets, 0.1)
            by_id = {tr["id"]: tr for tr in tracker.tracks}
            self.assertAlmostEqual(by_id[0]["x"], 0.002)
            self.assertAlmostEqual(by_id[1]["x"], 0.032)

    def test_velocity_fit_lateral_and_speed_cap(self):
        tracker = vision.Tracker(max_speed=0.40, initial_vx=0.0)
        # Pure lateral motion: vy = +0.20 m/s, vx stays ~0 (no belt
        # direction clamp in the fit).
        for i in range(5):
            tracker.update([det("green", -0.60, -0.04 + 0.02 * i)], i * 0.1)
        tr = tracker.tracks[0]
        self.assertAlmostEqual(tr["vx"], 0.0, places=6)
        self.assertAlmostEqual(tr["vy"], 0.20, places=6)

        fast = vision.Tracker(max_speed=0.40, initial_vx=0.0, gate_m=0.20)
        for i in range(4):
            fast.update([det("green", -0.80 + 0.08 * i, 0.0)], i * 0.1)
        # True speed 0.80 m/s is sanity-capped to max_speed, direction
        # preserved.
        self.assertAlmostEqual(fast.tracks[0]["vx"], 0.40, places=6)
        self.assertAlmostEqual(fast.tracks[0]["vy"], 0.0, places=6)


class TestSelectTargetEdges(unittest.TestCase):
    def _confirmed_tracker(self, x=-0.10, y=0.0, color="red"):
        tracker = vision.Tracker(initial_vx=0.05)
        tracker.update([det(color, x - 0.005, y)], 0.0)
        tracker.update([det(color, x, y)], 0.1)
        return tracker

    def test_confirmed_track_preferred_over_raw_detection(self):
        tracker = self._confirmed_tracker()
        target = vision.select_target(
            tracker, [det("red", -0.05, 0.03)], "red", 0.1)
        self.assertEqual(target["source"], "track")
        self.assertEqual(target["track_id"], 0)
        # hits=2 (<3): velocity not yet trusted, vx reported as None.
        self.assertIsNone(target["vx"])

    def test_stale_track_falls_back_to_largest_x_raw_detection(self):
        tracker = self._confirmed_tracker()
        # t=1.0: track last seen 0.1, age 0.9 > max_age_s=0.6.
        target = vision.select_target(
            tracker,
            [det("red", -0.15, 0.0), det("red", -0.02, 0.01),
             det("green", 0.10, 0.0)],
            "red", 1.0)
        self.assertEqual(target["source"], "detection")
        self.assertAlmostEqual(target["x"], -0.02)
        self.assertIsNone(target["track_id"])

    def test_window_bounds_are_exclusive(self):
        tracker = vision.Tracker()
        for x in (-0.19, 0.16):
            self.assertIsNone(vision.select_target(
                tracker, [det("red", x, 0.0)], "red", 0.0))
        self.assertIsNotNone(vision.select_target(
            tracker, [det("red", -0.189, 0.0)], "red", 0.0))

    def test_merged_raw_detection_is_not_a_track_substitute(self):
        # A confirmed coasting track must win over a merged blob in the
        # window; selection uses prediction, not the merged centroid.
        tracker = self._confirmed_tracker()
        target = vision.select_target(
            tracker, [det("red", -0.01, 0.0, merged=True)], "red", 0.3)
        self.assertEqual(target["source"], "track")
        self.assertAlmostEqual(target["x"], -0.10 + 0.05 * 0.2)


class TestRunMetricsEdges(unittest.TestCase):
    def test_merged_and_misses_accumulate_across_frames(self):
        metrics = vision.RunMetrics()
        metrics.add_frame(
            [det("red", 0.0, 0.0, merged=True)],
            latency_ms=10.0,
            ground_truth=[truth("red", -0.02, 0.0),
                          truth("red", 0.02, 0.0)], t=1.0)
        metrics.add_frame(
            [det("green", 0.10, 0.0)], latency_ms=30.0,
            ground_truth=[truth("green", 0.10, 0.0)], t=2.0)
        summary = metrics.summary()
        self.assertEqual(summary["frames"], 2)
        self.assertEqual((summary["tp"], summary["fp"], summary["fn"]),
                         (1, 0, 2))
        self.assertEqual(summary["merged_blobs"], 1)
        self.assertEqual(summary["misses_logged"], 2)
        self.assertEqual([m["t"] for m in metrics.miss_log], [1.0, 1.0])
        self.assertAlmostEqual(summary["recall"], 1.0 / 3.0)
        self.assertAlmostEqual(summary["latency_ms_mean"], 20.0)

    def test_empty_run_summary_is_none_not_crash(self):
        summary = vision.RunMetrics().summary()
        self.assertEqual(summary["frames"], 0)
        self.assertIsNone(summary["precision"])
        self.assertIsNone(summary["recall"])
        self.assertIsNone(summary["latency_ms_mean"])
        self.assertIsNone(summary["latency_ms_p95"])
        self.assertIsNone(summary["pos_error_mm_mean"])

    def test_latency_p95_and_tracker_stats_passthrough(self):
        metrics = vision.RunMetrics()
        for i in range(20):
            metrics.add_frame([], latency_ms=float(i + 1))
        tracker = vision.Tracker()
        tracker.update([det("red", 0.0, 0.0, merged=True)], 0.0)
        summary = metrics.summary(tracker=tracker)
        # p95 index int(0.95*20)=19 -> the 20 ms sample.
        self.assertEqual(summary["latency_ms_p95"], 20.0)
        self.assertEqual(summary["tracks"]["merged_skipped"], 1)
        self.assertEqual(summary["tracks"]["created"], 0)


class TestGeometryAndCalibrationEdges(unittest.TestCase):
    def test_expected_blob_area_grows_away_from_camera_axis(self):
        at_axis = vision.expected_blob_area(vision.CAM_POS[0])
        side_px = vision.CUBE_SIZE_M / vision.M_PER_PX
        # On-axis there is no camera-facing side: top face only.
        self.assertAlmostEqual(at_axis, side_px * side_px, places=6)
        self.assertGreater(vision.expected_blob_area(-0.19), at_axis)
        self.assertGreater(vision.expected_blob_area(-0.85), at_axis)
        # Merged threshold must stay above a single cube at the window.
        self.assertGreater(
            vision.MERGED_AREA_FACTOR * vision.expected_blob_area(-0.19),
            vision.expected_blob_area(-0.19))

    def test_pixel_world_roundtrip_frame_corners(self):
        for u, v in ((0, 0), (639, 0), (0, 479), (639, 479), (320, 240)):
            x, y = vision.pixel_to_world(u, v)
            u2, v2 = vision.world_to_pixel(x, y)
            self.assertAlmostEqual(u, u2, places=6)
            self.assertAlmostEqual(v, v2, places=6)

    def test_build_hsv_ranges_no_samples_keeps_defaults(self):
        ranges = vision.build_hsv_ranges({})
        self.assertEqual(ranges, vision.HSV_RANGES)
        ranges = vision.build_hsv_ranges({"red": []})
        self.assertEqual(ranges["red"], vision.HSV_RANGES["red"])

    def test_build_hsv_ranges_red_wrap_and_floors_clamped(self):
        # Samples straddling the 0/179 hue wrap, dim: floors clamp at
        # s>=30, v>=20 and the band splits into two ranges.
        ranges = vision.build_hsv_ranges(
            {"red": [(178, 50, 40), (2, 60, 50), (0, 55, 45)]})
        self.assertEqual(len(ranges["red"]), 2)
        for lo, _hi in ranges["red"]:
            self.assertEqual(lo[1], 30)  # max(30, 50-60)
            self.assertEqual(lo[2], 20)  # max(20, 40-60)

    def test_circular_hue_centre_across_wrap(self):
        centre, spread = vision._circular_hue_stats([178, 2])
        # Circular centre of 178 and 2 is 0 (not the naive mean 90).
        self.assertTrue(min(centre, 180.0 - centre) < 1.0)
        self.assertAlmostEqual(spread, 2.0, places=6)


if __name__ == "__main__":
    unittest.main()
