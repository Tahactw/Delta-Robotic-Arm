"""Headless tests for gazebo-dynamic/scripts/vision.py (issue #4).

Synthetic frames only -- no Gazebo, no recorded data. Run from repo
root:  python3 -m unittest discover -s gazebo-dynamic/tests -v
Requires numpy + opencv (headless build is fine).
"""
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))

import numpy as np

import vision

# BGR colours for saturated sim cubes.
BGR = {"red": (0, 0, 220), "green": (0, 200, 0), "blue": (220, 60, 0)}
SIDE_PX = round(vision.CUBE_SIZE_M / vision.M_PER_PX)  # ~24 px


def frame_with(cubes, brightness=1.0, background=(40, 40, 40)):
    """cubes: [(color, x_m, y_m)] or [(color, x_m, y_m, side_px, angle_deg)]"""
    frame = np.full((vision.H, vision.W, 3), background, dtype=np.uint8)
    for spec in cubes:
        color, x, y = spec[0], spec[1], spec[2]
        side = spec[3] if len(spec) > 3 else SIDE_PX
        angle = spec[4] if len(spec) > 4 else 0.0
        u, v = vision.world_to_pixel(x, y)
        half = side / 2.0
        pts = []
        for du, dv in ((-half, -half), (half, -half), (half, half),
                       (-half, half)):
            ca, sa = math.cos(math.radians(angle)), math.sin(math.radians(angle))
            pts.append([u + du * ca - dv * sa, v + du * sa + dv * ca])
        import cv2
        cv2.fillPoly(frame, [np.array(pts, dtype=np.int32)], BGR[color])
    if brightness != 1.0:
        frame = np.clip(frame.astype(float) * brightness, 0, 255).astype(np.uint8)
    return frame


def det(color, x, y, merged=False):
    return {"color": color, "x": x, "y": y, "u": 0, "v": 0,
            "bbox": (0, 0, 10, 10), "merged": merged}


class TestGeometry(unittest.TestCase):
    def test_pixel_world_roundtrip(self):
        for x, y in ((-0.85, 0.0), (-0.55, 0.05), (-0.25, -0.08)):
            u, v = vision.world_to_pixel(x, y)
            xr, yr = vision.pixel_to_world(u, v)
            self.assertAlmostEqual(x, xr, places=6)
            self.assertAlmostEqual(y, yr, places=6)


class TestDetect(unittest.TestCase):
    def test_each_colour_position_and_size(self):
        cubes = [("red", -0.75, -0.05), ("green", -0.60, 0.04),
                 ("blue", -0.45, -0.02)]
        dets = vision.detect(frame_with(cubes))
        self.assertEqual(sorted(d["color"] for d in dets),
                         ["blue", "green", "red"])
        ev = vision.evaluate_detections(
            dets, [{"color": c, "x": x, "y": y} for c, x, y in cubes])
        self.assertEqual((ev["tp"], ev["fp"], ev["fn"]), (3, 0, 0))
        self.assertLess(ev["pos_error_mm_max"], 3.0)
        for d in dets:
            self.assertAlmostEqual(d["side_m"], vision.CUBE_SIZE_M, delta=0.006)
            self.assertFalse(d["merged"])

    def test_white_balance_shift_guard(self):
        # A1 measured (#55 follow-up): BGR gains (1.3,1.0,0.7) tint grey
        # background into the blue band; guard must recover all cubes,
        # flag blue adapted, and yield nothing on tinted background alone.
        cubes = [("red", -0.75, -0.05), ("green", -0.60, 0.04),
                 ("blue", -0.45, -0.02)]
        frame = frame_with(cubes, background=(140, 140, 140))
        clean = vision.detect(frame)
        self.assertEqual(sorted(d["color"] for d in clean),
                         ["blue", "green", "red"])
        self.assertFalse(any(d["adapted"] for d in clean))
        gains = np.array([1.3, 1.0, 0.7])
        shifted = np.clip(frame.astype(float) * gains, 0, 255).astype(np.uint8)
        dets = vision.detect(shifted)
        self.assertEqual(sorted(d["color"] for d in dets),
                         ["blue", "green", "red"])
        self.assertTrue([d for d in dets if d["color"] == "blue"][0]["adapted"])
        bg = np.clip(np.full((vision.H, vision.W, 3), (140, 140, 140),
                             dtype=float) * gains, 0, 255).astype(np.uint8)
        self.assertEqual(vision.detect(bg), [])

    def test_rotated_cube(self):
        dets = vision.detect(frame_with([("red", -0.55, 0.0, SIDE_PX, 30.0)]))
        self.assertEqual(len(dets), 1)
        self.assertEqual(dets[0]["color"], "red")

    def test_lighting_shift_dim_and_bright(self):
        cubes = [("red", -0.75, 0.0), ("green", -0.60, 0.0),
                 ("blue", -0.45, 0.0)]
        for brightness in (0.35, 0.6, 1.4):
            dets = vision.detect(frame_with(cubes, brightness=brightness))
            self.assertEqual(sorted(d["color"] for d in dets),
                             ["blue", "green", "red"],
                             f"brightness {brightness}")

    def test_edge_of_frame_partial(self):
        # Cube centre near the left edge of the view: kept, flagged.
        x, y = vision.pixel_to_world(6, vision.H / 2)
        dets = vision.detect(frame_with([("green", x, y)]))
        self.assertEqual(len(dets), 1)
        self.assertTrue(dets[0]["partial"])

    def test_wrong_size_and_non_cube_rejected(self):
        import cv2
        frame = frame_with([("red", -0.75, 0.0, SIDE_PX // 3),      # too small
                            ("blue", -0.45, 0.06, SIDE_PX * 2)])    # too big
        # Green disc of cube-like area: extent pi/4 < MIN_EXTENT.
        u, v = vision.world_to_pixel(-0.60, -0.06)
        cv2.circle(frame, (int(u), int(v)), SIDE_PX // 2, BGR["green"], -1)
        dets = vision.detect(frame)
        self.assertEqual([d for d in dets if not d["merged"]], [])

    def test_overlapping_same_colour_is_merged_not_assigned(self):
        # Two red cubes overlapping: one merged blob, tracker must coast
        # existing tracks instead of assigning the blob to one of them.
        cubes = [("red", -0.60, 0.0), ("red", -0.575, 0.0)]
        dets = vision.detect(frame_with(cubes))
        self.assertEqual(len(dets), 1)
        self.assertTrue(dets[0]["merged"])
        tracker = vision.Tracker()
        tracker.update([det("red", -0.65, 0.0), det("red", -0.50, 0.0)], 0.0)
        tracker.update(dets, 0.1)
        self.assertEqual(tracker.stats["merged_skipped"], 1)
        self.assertEqual(len(tracker.tracks), 2)  # no new/merged track


def projected_cube_frame(color, cx, cy=0.0, yaw=0.2):
    """Frame with one cube drawn as its projected top+side hull, the
    blob the real camera sees (not a flat top square)."""
    import cv2
    def pix(x, y, z):
        t = vision.CAM_POS[2] - z
        return (vision.W / 2 - (y - vision.CAM_POS[1]) / t * vision.FX,
                vision.H / 2 - (x - vision.CAM_POS[0]) / t * vision.FY)
    pts = []
    for dx in (-0.02, 0.02):
        for dy in (-0.02, 0.02):
            rx = dx * math.cos(yaw) - dy * math.sin(yaw)
            ry = dx * math.sin(yaw) + dy * math.cos(yaw)
            for z in (vision.CUBE_TOP_Z - vision.CUBE_SIZE_M,
                      vision.CUBE_TOP_Z):
                pts.append(pix(cx + rx, cy + ry, z))
    frame = np.full((vision.H, vision.W, 3), (40, 40, 40), dtype=np.uint8)
    hull = cv2.convexHull(np.array(pts, dtype=np.int32))
    cv2.fillPoly(frame, [hull], BGR[color])
    return frame


class TestPickWindowStarvation(unittest.TestCase):
    """Regression for the seed-7 Gazebo gate failure (PR #9 review):
    cubes 1-3 crossed the pick window unpicked after a blind pick
    move; cubes 4-5, tracked during the long wait, picked normally."""

    def test_projected_cube_at_window_is_not_merged(self):
        for cx in (-0.65, -0.40, -0.25, -0.19):
            for yaw in (0.0, 0.2, 0.4):
                dets = vision.detect(projected_cube_frame("green", cx,
                                                          yaw=yaw))
                self.assertEqual(len(dets), 1, (cx, yaw, dets))
                self.assertFalse(dets[0]["merged"], (cx, yaw, dets[0]))

    def test_select_after_blind_pick_move(self):
        # Tracker blind during the pick: cube first seen at the
        # window with no confirmed track. Raw fallback must select
        # it at base-detector strictness instead of starving.
        tracker = vision.Tracker(initial_vx=0.10)
        dets = vision.detect(projected_cube_frame("green", -0.17))
        target = vision.select_target(tracker, dets, "green", t=9.4)
        self.assertIsNotNone(target)
        self.assertEqual(target["source"], "detection")
        self.assertGreater(target["x"], -0.19)

    def test_select_coasting_confirmed_track(self):
        # Confirmed during approach, then blob merged/rejected at the
        # window (missed > 0): predicted position still selects.
        tracker = vision.Tracker(initial_vx=0.10)
        for i in range(6):
            t = i * 0.05
            tracker.update([det("green", -0.22 + 0.10 * t, 0.01)], t)
        tracker.update([], 0.30)   # window frames lost
        tracker.update([], 0.35)
        self.assertGreater(tracker.tracks[0]["missed"], 0)
        target = vision.select_target(tracker, [], "green", t=0.35)
        self.assertIsNotNone(target)
        self.assertEqual(target["source"], "track")
        self.assertGreater(target["x"], -0.19)

    def test_select_waits_when_nothing_in_window(self):
        tracker = vision.Tracker(initial_vx=0.10)
        tracker.update([det("green", -0.40, 0.0)], 0.0)
        tracker.update([det("green", -0.395, 0.0)], 0.05)
        self.assertIsNone(vision.select_target(tracker, [], "green", 0.05))
        # Wrong colour in window does not select either.
        dets = vision.detect(projected_cube_frame("blue", -0.17))
        self.assertIsNone(vision.select_target(tracker, dets, "green", 0.05))

    def test_metrics_null_without_ground_truth(self):
        summary = vision.RunMetrics().summary()
        self.assertIsNone(summary["precision"])
        self.assertIsNone(summary["recall"])
        ev = vision.evaluate_detections([], [])
        self.assertIsNone(ev["precision"])
        self.assertIsNone(ev["recall"])


class TestCalibration(unittest.TestCase):
    def test_build_ranges_from_samples_including_red_wrap(self):
        samples = {"red": [(178, 200, 180), (2, 190, 170), (0, 210, 190)],
                   "green": [(58, 180, 160), (63, 170, 150)]}
        ranges = vision.build_hsv_ranges(samples)
        self.assertEqual(len(ranges["red"]), 2)       # wraps 0/179
        self.assertEqual(len(ranges["green"]), 1)
        self.assertEqual(ranges["blue"], vision.HSV_RANGES["blue"])  # fallback
        # Calibrated ranges still detect the synthetic cubes.
        cubes = [("red", -0.65, 0.0), ("green", -0.50, 0.0)]
        dets = vision.detect(frame_with(cubes), hsv_ranges=ranges)
        self.assertEqual(sorted(d["color"] for d in dets), ["green", "red"])

    def test_sample_hsv_reads_points(self):
        frame = frame_with([("blue", -0.50, 0.0)])
        u, v = vision.world_to_pixel(-0.50, 0.0)
        (h, s, val), = vision.sample_hsv(frame, [(u, v)])
        self.assertTrue(90 <= h <= 135 and s > 60 and val > 30)


class TestTracker(unittest.TestCase):
    def test_persistent_ids_and_velocity_at_higher_belt_speed(self):
        tracker = vision.Tracker()
        # Two cubes, belt 0.12 m/s (above the old 0.06 clamp), slight
        # lateral drift on one.
        for i in range(12):
            t = i * 0.1
            tracker.update([det("red", -0.45 + 0.12 * t, 0.02 + 0.01 * t),
                            det("blue", -0.45 + 0.12 * t, -0.05)], t)
        self.assertEqual(len(tracker.tracks), 2)
        red = [tr for tr in tracker.tracks if tr["color"] == "red"][0]
        self.assertAlmostEqual(red["vx"], 0.12, delta=0.01)
        self.assertAlmostEqual(red["vy"], 0.01, delta=0.005)
        self.assertEqual(tracker.stats["created"], 2)

    def test_occlusion_coast_then_reacquire_same_id(self):
        tracker = vision.Tracker(max_coast_s=0.8)
        for i in range(5):
            tracker.update([det("green", -0.4 + 0.05 * i * 0.1, 0.0)], i * 0.1)
        track_id = tracker.tracks[0]["id"]
        for i in range(5, 9):  # 0.4 s unseen (occlusion)
            tracker.update([], i * 0.1)
        self.assertEqual(len(tracker.tracks), 1)
        tracker.update([det("green", -0.4 + 0.05 * 0.9, 0.0)], 0.9)
        self.assertEqual(tracker.tracks[0]["id"], track_id)
        self.assertEqual(tracker.stats["dropped"], 0)

    def test_expiry_counts_dropped_and_ids_not_reused(self):
        tracker = vision.Tracker(max_coast_s=0.5)
        tracker.update([det("red", -0.4, 0.0)], 0.0)
        tracker.update([det("red", -0.395, 0.0)], 0.1)
        first_id = tracker.tracks[0]["id"]
        tracker.update([], 1.0)  # gone > max_coast
        self.assertEqual(tracker.tracks, [])
        self.assertEqual(tracker.stats["dropped"], 1)
        tracker.update([det("red", -0.4, 0.0)], 1.1)
        self.assertNotEqual(tracker.tracks[0]["id"], first_id)

    def test_global_assignment_no_steal_when_close(self):
        # Two same-colour cubes 50 mm apart; detections listed in the
        # order that would steal under greedy per-detection matching.
        tracker = vision.Tracker()
        for i in range(6):
            t = i * 0.1
            a = det("red", -0.40 + 0.05 * t, -0.025)
            b = det("red", -0.40 + 0.05 * t, 0.025)
            tracker.update([b, a] if i % 2 else [a, b], t)
        self.assertEqual(len(tracker.tracks), 2)
        ys = sorted(tr["y"] for tr in tracker.tracks)
        self.assertAlmostEqual(ys[0], -0.025, places=3)
        self.assertAlmostEqual(ys[1], 0.025, places=3)
        self.assertEqual(tracker.stats["created"], 2)

    def test_entering_and_leaving_view(self):
        tracker = vision.Tracker(max_coast_s=0.4)
        tracker.update([det("blue", -0.5, 0.0)], 0.0)
        tracker.update([det("blue", -0.49, 0.0),
                        det("red", -0.52, 0.03)], 0.2)  # red enters
        self.assertEqual(len(tracker.tracks), 2)
        tracker.update([det("red", -0.50, 0.03)], 0.8)  # blue left
        self.assertEqual([tr["color"] for tr in tracker.tracks], ["red"])


class TestMetrics(unittest.TestCase):
    def test_precision_recall_and_error(self):
        dets = [det("red", -0.30, 0.0), det("green", -0.20, 0.01),
                det("blue", -0.10, 0.09)]  # blue = false positive
        gt = [{"color": "red", "x": -0.302, "y": 0.0},
              {"color": "green", "x": -0.20, "y": 0.0},
              {"color": "blue", "x": -0.10, "y": -0.05}]  # missed
        ev = vision.evaluate_detections(dets, gt)
        self.assertEqual((ev["tp"], ev["fp"], ev["fn"]), (2, 1, 1))
        self.assertAlmostEqual(ev["precision"], 2 / 3)
        self.assertAlmostEqual(ev["recall"], 2 / 3)
        self.assertAlmostEqual(ev["pos_error_mm_max"], 10.0, delta=0.1)
        self.assertEqual(len(ev["missed"]), 1)

    def test_id_switch_counting(self):
        gt = [{"id": "cube_0", "color": "red", "x": -0.3, "y": 0.0}]
        stable = [(gt, [{"id": 1, "color": "red", "x": -0.3, "y": 0.0}])] * 3
        self.assertEqual(vision.count_id_switches(stable), 0)
        switched = stable + [(gt, [{"id": 7, "color": "red",
                                     "x": -0.3, "y": 0.0}])]
        self.assertEqual(vision.count_id_switches(switched), 1)

    def test_run_metrics_summary_and_miss_log(self):
        metrics = vision.RunMetrics()
        tracker = vision.Tracker()
        gt = [{"color": "red", "x": -0.3, "y": 0.0}]
        metrics.add_frame([det("red", -0.3, 0.0)], latency_ms=4.0,
                          ground_truth=gt, t=0.0)
        metrics.add_frame([], latency_ms=6.0, ground_truth=gt, t=0.1)
        summary = metrics.summary(tracker)
        self.assertEqual(summary["frames"], 2)
        self.assertEqual(summary["misses_logged"], 1)
        self.assertAlmostEqual(summary["latency_ms_mean"], 5.0)
        self.assertIn("tracks", summary)

    def test_detect_timed_reports_latency(self):
        dets, latency_ms = vision.detect_timed(
            frame_with([("red", -0.55, 0.0)]))
        self.assertEqual(len(dets), 1)
        self.assertGreaterEqual(latency_ms, 0.0)



class TestCameraRealism(unittest.TestCase):
    """Issue #55: deterministic camera degradation, detector survives it."""

    def test_deterministic_per_seed(self):
        frame = frame_with([("red", -0.55, 0.0)])
        a = vision.apply_camera_realism(frame, seed=7)
        b = vision.apply_camera_realism(frame, seed=7)
        c = vision.apply_camera_realism(frame, seed=8)
        self.assertTrue(np.array_equal(a, b))
        self.assertFalse(np.array_equal(a, c))
        self.assertEqual(a.shape, frame.shape)
        self.assertEqual(a.dtype, np.uint8)

    def test_vignette_darkens_corners_not_centre(self):
        frame = np.full((vision.H, vision.W, 3), 200, dtype=np.uint8)
        out = vision.apply_camera_realism(
            frame, seed=1, noise_sigma=0, blur_ksize=0,
            exposure=1.0, gamma=1.0)
        self.assertLess(int(out[0, 0, 0]), int(out[vision.H // 2, vision.W // 2, 0]))
        self.assertEqual(int(out[vision.H // 2, vision.W // 2, 0]), 200)

    def test_detector_survives_mild_realism(self):
        cubes = [("red", -0.75, -0.05), ("green", -0.60, 0.04),
                 ("blue", -0.45, -0.02)]
        frame = vision.apply_camera_realism(frame_with(cubes), seed=42)
        dets = vision.detect(frame)
        self.assertEqual(sorted(d["color"] for d in dets),
                         ["blue", "green", "red"])
        ev = vision.evaluate_detections(
            dets, [{"color": c, "x": x, "y": y} for c, x, y in cubes])
        self.assertEqual((ev["tp"], ev["fp"], ev["fn"]), (3, 0, 0))
        self.assertLess(ev["pos_error_mm_max"], 6.0)

if __name__ == "__main__":
    unittest.main()


class TestSyntheticSeeds(unittest.TestCase):
    """End-to-end detect+track on synthetic belt scenes, seeds 7/42 + 3.

    This is a synthetic-frame measurement only -- it does not replace a
    Gazebo run on those seeds, which still has to be reported from the
    simulator itself.
    """

    def run_seed(self, seed, belt_speed=0.10):
        import random
        rng = random.Random(seed)
        colors = ["red", "green", "blue", "red", "green", "blue"]
        cubes = [{"id": f"cube_{i}", "color": colors[i],
                  "x0": -0.85 + i * 0.09 + rng.uniform(-0.008, 0.008),
                  "y": rng.uniform(-0.045, 0.045),
                  "angle": rng.uniform(0, 45)} for i in range(6)]
        tracker = vision.Tracker(initial_vx=belt_speed)
        metrics = vision.RunMetrics()
        frames = []
        wrong_colour = 0
        for step in range(30):
            t = step * 0.05
            gt = [{"id": c["id"], "color": c["color"],
                   "x": c["x0"] + belt_speed * t, "y": c["y"]}
                  for c in cubes if c["x0"] + belt_speed * t < -0.20]
            frame = frame_with([(g["color"], g["x"], g["y"], SIDE_PX,
                                 cubes[int(g["id"].split("_")[1])]["angle"])
                                for g in gt])
            dets, latency = vision.detect_timed(frame)
            tracker.update(dets, t)
            metrics.add_frame(dets, latency_ms=latency, ground_truth=gt, t=t)
            frames.append((gt, [dict(tr) for tr in tracker.tracks]))
            for tr in tracker.tracks:
                if tr["missed"] or tr["hits"] < 2:
                    continue  # coasting/exited track: not a sort decision
                nearest = min(gt, key=lambda g: (g["x"] - tr["x"]) ** 2
                              + (g["y"] - tr["y"]) ** 2, default=None)
                if nearest and nearest["color"] != tr["color"] and \
                        math.hypot(nearest["x"] - tr["x"],
                                   nearest["y"] - tr["y"]) < 0.02:
                    wrong_colour += 1
        return {"seed": seed, "id_switches": vision.count_id_switches(frames),
                "wrong_colour": wrong_colour,
                "summary": metrics.summary(tracker)}

    def test_seeds_no_id_switch_no_wrong_colour(self):
        for seed in (7, 42, 1, 2, 3):
            result = self.run_seed(seed)
            self.assertEqual(result["id_switches"], 0, result)
            self.assertEqual(result["wrong_colour"], 0, result)
            self.assertGreaterEqual(result["summary"]["recall"], 0.95, result)
            self.assertLess(result["summary"]["pos_error_mm_mean"], 3.0, result)
