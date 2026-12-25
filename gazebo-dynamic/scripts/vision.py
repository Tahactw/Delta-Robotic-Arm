"""Overhead-camera vision: robust colour detection, multi-object tracking,
and measured detection quality.

Camera (gazebo-dynamic base, #3): pose (-0.55, 0, 1.05), pitch 90 deg
(looking straight down), 640x480, hfov 1.15 rad, 40 mm cubes with
cube-top z=0.22. Calibration is analytic (intrinsics from FOV,
extrinsics from pose) and matches the inline detector it replaces in
main.py exactly: x = CAMX - (v-240)*SCALE, y = -(u-320)*SCALE with
SCALE = (1.05-0.22)/F. Verified against ground truth only for scoring.

Pipeline (issue #4 upgrade):
  1. ``detect`` -- HSV colour blobs with lighting-tolerant floors (or
     ranges built from labelled samples by ``build_hsv_ranges``), plus a
     shape/size gate per blob: equivalent side in mm, rotated-rectangle
     aspect and extent, solidity. Non-cube / wrong-size blobs are
     rejected; two same-colour cubes merged into one blob are reported
     once with ``merged=True`` instead of being silently dropped or
     assigned to a single track. Edge-of-frame blobs are kept with
     ``partial=True`` and lower confidence.
  2. ``Tracker`` -- persistent IDs with constant-velocity prediction and
     *global* nearest-neighbour assignment (all track/detection pairs
     sorted by predicted distance, so detection order cannot steal a
     track). Tracks coast through brief occlusion (``max_coast_s``),
     then expire and are counted as dropped; velocity comes from a
     least-squares fit over the recent history with no hard-coded belt
     direction clamp, so higher belt speeds and lateral motion work.
  3. Metrics -- ``evaluate_detections`` (precision/recall, position
     error in mm vs ground truth), ``count_id_switches``, and
     ``RunMetrics`` (latency, dropped tracks, per-run summary dict) so a
     run logs measured numbers, never invented ones.

Camera realism (issue #55): ``apply_camera_realism`` models the
degradations a real overhead camera adds -- exposure/gamma shift,
vignetting, optical blur and sensor noise -- deterministically from
a seed, so robustness runs are repeatable in CI and seed gates can
be re-run under realistic imaging without touching the detector.
It is opt-in (``--vision-realism`` / ``VISION_REALISM=1`` in main.py);
the validated seed 7/42 path is byte-identical when off.

The public API used by ``main.py`` is unchanged: ``detect(frame_bgr)``
returns dicts with color/u/v/x/y/area/bbox (plus the new fields),
``Tracker.update(dets, t)`` returns track dicts with
id/color/x/y/vx/vy/hits, and ``Tracker.predict(track, t)`` extrapolates.
"""
import math
import time

import cv2
import numpy as np

CAM_POS = np.array([-0.55, 0.0, 1.05])
W, H, HFOV = 640, 480, 1.15
FX = (W / 2) / math.tan(HFOV / 2)
FY = FX
CUBE_TOP_Z = 0.22
CUBE_SIZE_M = 0.040

# Metres per pixel on the cube-top plane (analytic, from the geometry
# above): (1.05 - 0.22) / FX ~= 1.68 mm/px, so a 40 mm cube top is
# ~24 px across. Used only for the size gate / size estimate.
M_PER_PX = (CAM_POS[2] - CUBE_TOP_Z) / FX

# HSV ranges (OpenCV H 0-179): the exact ranges the gazebo-dynamic
# inline detector was verified with on seeds 7/42, kept unchanged so
# the port does not alter detection on the proven base.
# ``build_hsv_ranges`` replaces these with ranges measured from labelled
# samples when a calibration capture is available.
HSV_RANGES = {
    "red":   [((0, 90, 60), (8, 255, 255)), ((168, 90, 60), (180, 255, 255))],
    "green": [((38, 70, 50), (88, 255, 255))],
    "blue":  [((95, 90, 50), (130, 255, 255))],
}

# Shape/size gate for a single cube top (see M_PER_PX). Generous bounds:
# the gate exists to reject non-cubes and wrong-size objects, not to
# shave real cubes under rotation or partial occlusion.
MIN_SIDE_M = 0.022        # ~13 px; below this it is not a 40 mm cube
MAX_SIDE_M = 0.058        # ~35 px equiv. side; allows the side face
                          # projected at the pick window (aspect gate
                          # still rejects non-cubes)
MAX_ASPECT = 1.7          # rotated-rect long/short side
MIN_EXTENT = 0.86         # contour area / rotated-rect area (disc~=0.835 measured, top+side cube>=0.90 projected)
MIN_SOLIDITY = 0.80       # contour area / convex-hull area
# A real blob is cube top PLUS the side face facing the camera, and
# the side grows as the cube moves away from the camera axis toward
# the pick window (projected area ~600 px at x=-0.65, ~830 px at the
# window entry x=-0.19, vs 567 px for the top alone). A merged
# threshold fixed at 1.55x the top area (879 px) therefore sits
# within render variation of a single cube at the window and flagged
# real cubes merged there; Tracker then skipped them and selection
# starved after a pick move (seed 7 gate failure, PR #9 review).
# Merged is judged against the position-dependent single-cube area
# from expected_blob_area() instead.
MERGED_AREA_FACTOR = 1.30  # blob area vs expected single cube at that x


def expected_blob_area(x):
    """Projected pixel area of one cube (top + camera-facing side)
    whose centroid is at world x. Side-face image length is the
    vertical 40 mm edge projected at the top/bottom planes."""
    side_px = (CUBE_SIZE_M / M_PER_PX)
    dx = abs(x - CAM_POS[0])
    side_face_px = FX * dx * (1.0 / (CAM_POS[2] - CUBE_TOP_Z)
                              - 1.0 / (CAM_POS[2] - CUBE_TOP_Z
                                       + CUBE_SIZE_M))
    return side_px * (side_px + side_face_px)


def pixel_to_world(u, v, z=CUBE_TOP_Z):
    """Ray through pixel (u, v) intersected with plane z. Camera looks
    -Z; signs verified in the calibration check (see README)."""
    xn = (u - W / 2) / FX
    yn = (v - H / 2) / FY
    d = np.array([-yn, -xn, -1.0])
    d = d / np.linalg.norm(d)
    t = (z - CAM_POS[2]) / d[2]
    p = CAM_POS + t * d
    return float(p[0]), float(p[1])


def world_to_pixel(x, y, z=CUBE_TOP_Z):
    """Inverse of pixel_to_world (for synthetic frames / overlays)."""
    # d proportional to (-yn, -xn, -1); p = CAM_POS + t*d, t = CAM_POS[2]-z
    t = CAM_POS[2] - z
    yn = -(x - CAM_POS[0]) / t
    xn = -(y - CAM_POS[1]) / t
    return W / 2 + xn * FX, H / 2 + yn * FY


# ----------------------------------------------------------------------
# Colour calibration
# ----------------------------------------------------------------------

def _circular_hue_stats(hues):
    """Median hue and spread on the OpenCV 0-179 hue circle."""
    ang = np.asarray(hues, dtype=float) * (2.0 * math.pi / 180.0)
    mean = math.atan2(float(np.sin(ang).mean()), float(np.cos(ang).mean()))
    centre = (mean * 180.0 / (2.0 * math.pi)) % 180.0
    diffs = np.abs((np.asarray(hues, dtype=float) - centre + 90.0) % 180.0 - 90.0)
    return centre, float(np.percentile(diffs, 90)) if len(diffs) else 0.0


def build_hsv_ranges(samples, hue_margin=10, sat_margin=60, val_margin=60):
    """Build HSV ranges from labelled samples.

    ``samples``: {color: [(h, s, v), ...]} measured on known cubes (see
    the calibration procedure in pickplace/README.md). Hue band is the
    circular centre +/- (90th-percentile spread + margin); saturation
    and value floors sit below the dimmest sample so lighting falloff
    does not lose the blob. Red-style wrap across 0/179 is handled.
    Colors with no samples keep the built-in default ranges.
    """
    ranges = {c: list(r) for c, r in HSV_RANGES.items()}
    for color, pts in (samples or {}).items():
        if not pts:
            continue
        arr = np.asarray(pts, dtype=float)
        centre, spread = _circular_hue_stats(arr[:, 0])
        half = min(spread + hue_margin, 40.0)
        s_floor = max(30, int(arr[:, 1].min()) - sat_margin)
        v_floor = max(20, int(arr[:, 2].min()) - val_margin)
        lo, hi = centre - half, centre + half
        if lo < 0:
            ranges[color] = [((0, s_floor, v_floor), (int(hi), 255, 255)),
                             ((int(lo) % 180, s_floor, v_floor), (179, 255, 255))]
        elif hi > 179:
            ranges[color] = [((int(lo), s_floor, v_floor), (179, 255, 255)),
                             ((0, s_floor, v_floor), (int(hi) % 180, 255, 255))]
        else:
            ranges[color] = [((int(lo), s_floor, v_floor),
                              (int(hi), 255, 255))]
    return ranges


def sample_hsv(frame_bgr, points):
    """Read HSV triples at [(u, v), ...] pixel points of a BGR frame."""
    hsv = cv2.cvtColor(frame_bgr, cv2.COLOR_BGR2HSV)
    out = []
    for u, v in points:
        u = min(max(int(round(u)), 0), hsv.shape[1] - 1)
        v = min(max(int(round(v)), 0), hsv.shape[0] - 1)
        out.append(tuple(int(c) for c in hsv[v, u]))
    return out


# ----------------------------------------------------------------------
# Camera realism (issue #55)
# ----------------------------------------------------------------------

def apply_camera_realism(frame_bgr, seed=0, noise_sigma=6.0, blur_ksize=3,
                         vignette=0.35, exposure=0.92, gamma=1.08):
    """Return a deterministically degraded copy of a BGR frame.

    Models, in optical order: exposure/gamma (lighting + sensor
    response), vignetting (lens falloff toward the corners), blur
    (optics / motion), and additive Gaussian sensor noise. Same seed
    + same frame -> identical output, so a realism run is exactly
    repeatable; different seeds give independent noise realisations
    for robustness sweeps. Defaults are mild: a real cube must still
    be detectable (covered by tests), the point is measuring how
    detection quality degrades, not breaking it.
    """
    if frame_bgr is None:
        raise ValueError("frame_bgr is None")
    img = frame_bgr.astype(np.float64) / 255.0
    # Exposure + gamma.
    img = np.clip(img * float(exposure), 0.0, 1.0) ** float(gamma)
    # Vignetting: radial falloff, 1 at centre to (1-vignette) at corners.
    if vignette:
        h, w = img.shape[:2]
        yy, xx = np.mgrid[0:h, 0:w]
        r2 = ((xx - w / 2.0) / (w / 2.0)) ** 2 + ((yy - h / 2.0) / (h / 2.0)) ** 2
        img *= (1.0 - float(vignette) * np.clip(r2 / 2.0, 0.0, 1.0))[..., None]
    out = np.clip(img * 255.0, 0, 255).astype(np.uint8)
    # Optical blur (odd kernel; 0/1 disables).
    k = int(blur_ksize)
    if k > 1:
        if k % 2 == 0:
            k += 1
        out = cv2.GaussianBlur(out, (k, k), 0)
    # Sensor noise, seeded for repeatability.
    if noise_sigma:
        rng = np.random.default_rng(int(seed))
        noise = rng.normal(0.0, float(noise_sigma), out.shape)
        out = np.clip(out.astype(np.float64) + noise, 0, 255).astype(np.uint8)
    return out


# ----------------------------------------------------------------------
# Detection
# ----------------------------------------------------------------------

def _shape_metrics(contour, area):
    """Size/shape estimates for one contour (cube-top plane)."""
    (_, _), (rw, rh), _ = cv2.minAreaRect(contour)
    long_side, short_side = max(rw, rh), min(rw, rh)
    aspect = long_side / short_side if short_side > 0 else float("inf")
    extent = area / (rw * rh) if rw * rh > 0 else 0.0
    hull_area = cv2.contourArea(cv2.convexHull(contour))
    solidity = area / hull_area if hull_area > 0 else 0.0
    side_m = math.sqrt(area) * M_PER_PX
    return {"side_m": side_m, "aspect": aspect, "extent": extent,
            "solidity": solidity}


def detect(frame_bgr, hsv_ranges=None):
    """Return cube detections from a BGR frame.

    Each detection: {color, u, v, x, y, area, bbox, side_m, aspect,
    extent, solidity, confidence, partial, merged}. ``merged`` blobs
    (two same-colour cubes touching) are returned for logging/metrics
    but must not be assigned to a single track -- ``Tracker`` skips
    them and coasts the existing tracks instead.
    """
    hsv = cv2.cvtColor(frame_bgr, cv2.COLOR_BGR2HSV)
    frame_h, frame_w = frame_bgr.shape[:2]
    out = []
    for color, ranges in (hsv_ranges or HSV_RANGES).items():
        # White-balance guard (#55 follow-up, A1 measured): a channel-gain
        # shift can tint the grey background into a colour band, giving a
        # frame-filling mask that swallows the real cube. A genuine cube
        # covers ~0.3% of the frame, so if a mask covers >15% escalate
        # its saturation/value floors in steps of 25 until plausible.
        # No-op on clean frames.
        adapted = False
        esc = 0
        while True:
            mask = None
            for lo, hi in ranges:
                lo_e = (lo[0], min(255, lo[1] + esc), min(255, lo[2] + esc))
                m = cv2.inRange(hsv, np.array(lo_e), np.array(hi))
                mask = m if mask is None else cv2.bitwise_or(mask, m)
            cover = cv2.countNonZero(mask) / float(frame_h * frame_w)
            if cover <= 0.15 or esc >= 200:
                break
            esc += 25
            adapted = True
        mask = cv2.morphologyEx(mask, cv2.MORPH_OPEN, np.ones((3, 3), np.uint8))
        cnts, _ = cv2.findContours(mask, cv2.RETR_EXTERNAL,
                                   cv2.CHAIN_APPROX_SIMPLE)
        for c in cnts:
            area = cv2.contourArea(c)
            if area < 80:
                continue
            bx, by, bw, bh = cv2.boundingRect(c)
            partial = (bx <= 0 or by <= 0 or bx + bw >= frame_w
                       or by + bh >= frame_h)
            shape = _shape_metrics(c, area)
            moments = cv2.moments(c)
            if moments["m00"] == 0:
                continue
            u = moments["m10"] / moments["m00"]
            v = moments["m01"] / moments["m00"]
            x, y = pixel_to_world(u, v)
            if area > 6.0 * expected_blob_area(x):
                continue  # background flood, not cubes (white-balance guard)
            merged = area > MERGED_AREA_FACTOR * expected_blob_area(x)
            if merged:
                # Keep for logging; tracker coasts instead of assigning.
                pass
            elif shape["side_m"] < MIN_SIDE_M or shape["side_m"] > MAX_SIDE_M:
                continue  # wrong-size object
            elif not partial and (shape["aspect"] > MAX_ASPECT
                                  or shape["extent"] < MIN_EXTENT
                                  or shape["solidity"] < MIN_SOLIDITY):
                continue  # non-cube shape (disc, bar, L, ...)
            # Confidence: shape closeness to an ideal square top,
            # discounted for partial/merged blobs. Diagnostic only.
            conf = max(0.0, 1.0 - abs(shape["extent"] - 1.0)) \
                * max(0.0, 1.0 - (shape["aspect"] - 1.0) / MAX_ASPECT)
            if partial:
                conf *= 0.6
            if merged:
                conf *= 0.4
            out.append({"color": color, "u": u, "v": v, "x": x, "y": y,
                        "area": area, "bbox": (bx, by, bw, bh),
                        "partial": bool(partial), "merged": bool(merged),
                        "adapted": bool(adapted),
                        "confidence": round(float(conf), 3), **shape})
    return out


def detect_timed(frame_bgr, hsv_ranges=None):
    """detect() plus measured latency in milliseconds."""
    t0 = time.perf_counter()
    dets = detect(frame_bgr, hsv_ranges=hsv_ranges)
    return dets, (time.perf_counter() - t0) * 1000.0


# ----------------------------------------------------------------------
# Tracking
# ----------------------------------------------------------------------

class Tracker:
    """Persistent-ID multi-cube tracker.

    Constant-velocity prediction, global assignment by predicted
    distance (same colour only), occlusion coasting up to
    ``max_coast_s``, then expiry counted in ``stats['dropped']``.
    IDs are never reused. ``initial_vx`` is the known belt-direction
    prior used until the velocity fit has enough history; the fit
    itself is unclamped by direction (only a sanity speed cap), so
    faster belts and lateral drift are tracked as measured.
    """

    def __init__(self, max_coast_s=0.8, gate_m=0.045, max_speed=0.40,
                 initial_vx=0.05, history_s=0.9):
        self.tracks = []   # {id,color,x,y,vx,vy,last_t,hits,missed,hist,...}
        self.next_id = 0
        self.max_coast_s = max_coast_s
        self.gate_m = gate_m
        self.max_speed = max_speed
        self.initial_vx = initial_vx
        self.history_s = history_s
        self.stats = {"created": 0, "confirmed": 0, "dropped": 0,
                      "dropped_tentative": 0, "merged_skipped": 0,
                      "assignments": 0}

    def _gate(self, track, t):
        # Gate grows while a track coasts unseen (occlusion), capped so
        # a long-lost track cannot swallow a different cube.
        unseen = max(0.0, t - track["last_t"])
        return min(self.gate_m + self.max_speed * unseen * 0.5, 0.14)

    def _expire(self, t):
        alive = []
        for tr in self.tracks:
            if t - tr["last_t"] > self.max_coast_s:
                if tr["hits"] >= 2:
                    self.stats["dropped"] += 1
                else:
                    self.stats["dropped_tentative"] += 1
            else:
                alive.append(tr)
        self.tracks = alive

    def _fit_velocity(self, tr):
        hist = tr["hist"]
        if len(hist) < 3:
            return
        mt = sum(h[0] for h in hist) / len(hist)
        den = sum((h[0] - mt) ** 2 for h in hist)
        if den <= 1e-9:
            return
        vx = sum((h[0] - mt) * h[1] for h in hist) / den
        vy = sum((h[0] - mt) * h[2] for h in hist) / den
        speed = math.hypot(vx, vy)
        if speed > self.max_speed:  # sanity cap, direction preserved
            vx *= self.max_speed / speed
            vy *= self.max_speed / speed
        tr["vx"], tr["vy"] = vx, vy

    def update(self, dets, t):
        self._expire(t)
        usable = [d for d in dets if not d.get("merged")]
        self.stats["merged_skipped"] += len(dets) - len(usable)

        # Global assignment: every (track, detection) pair inside its
        # gate, cheapest predicted distance first. Detection order can
        # no longer steal a track from a closer cube.
        pairs = []
        for ti, tr in enumerate(self.tracks):
            px, py = self.predict(tr, t)
            gate = self._gate(tr, t)
            for di, d in enumerate(usable):
                if d["color"] != tr["color"]:
                    continue
                dist = math.hypot(px - d["x"], py - d["y"])
                if dist <= gate:
                    pairs.append((dist, ti, di))
        pairs.sort()
        matched_tracks, matched_dets = {}, set()
        for dist, ti, di in pairs:
            if ti in matched_tracks or di in matched_dets:
                continue
            matched_tracks[ti] = di
            matched_dets.add(di)

        for ti, tr in enumerate(self.tracks):
            if ti in matched_tracks:
                d = usable[matched_tracks[ti]]
                tr["hist"].append((t, d["x"], d["y"]))
                tr["hist"] = [h for h in tr["hist"]
                              if t - h[0] <= self.history_s]
                self._fit_velocity(tr)
                was_confirmed = tr["hits"] >= 2
                tr.update(x=d["x"], y=d["y"], last_t=t,
                          hits=tr["hits"] + 1, missed=0,
                          u=d.get("u"), v=d.get("v"), bbox=d.get("bbox"))
                if not was_confirmed and tr["hits"] >= 2:
                    self.stats["confirmed"] += 1
                self.stats["assignments"] += 1
            else:
                tr["missed"] = tr.get("missed", 0) + 1

        for di, d in enumerate(usable):
            if di in matched_dets:
                continue
            self.tracks.append({
                "id": self.next_id, "color": d["color"],
                "x": d["x"], "y": d["y"],
                "vx": self.initial_vx, "vy": 0.0,
                "hist": [(t, d["x"], d["y"])],
                "last_t": t, "hits": 1, "missed": 0,
                "u": d.get("u"), "v": d.get("v"), "bbox": d.get("bbox")})
            self.next_id += 1
            self.stats["created"] += 1
        return self.tracks

    def predict(self, tr, t):
        dt = t - tr["last_t"]
        return tr["x"] + tr["vx"] * dt, tr["y"] + tr["vy"] * dt

    def confirmed(self):
        return [tr for tr in self.tracks if tr["hits"] >= 2]


def select_target(tracker, dets, color, t, window=(-0.19, 0.16),
                  max_age_s=0.6):
    """Pick target for the expected colour, or None to keep waiting.

    Primary path: a confirmed track whose *predicted* position at
    ``t`` is in the pick window and which was seen within
    ``max_age_s``. Prediction + age replace the old ``missed == 0``
    requirement: a cube first seen at the window after a blind pick
    move, or whose blob is briefly merged/rejected at the window,
    must not starve selection while it crosses the camera edge
    (the view ends at x~-0.15, so the usable window is ~0.4 s of
    belt travel). Fallback, only when no confirmed track qualifies:
    the largest-x raw detection of the colour in the window -- the
    pre-tracker base behaviour that sorted 6/6 -- so selection is
    never stricter than the proven detector. Same-colour cubes are
    spaced far wider than the view, so largest-x is unambiguous.
    Returns {color, x, y, vx, track_id, source} with source
    'track' or 'detection'; vx is None when unmeasured.
    """
    lo, hi = window
    cands = []
    for tr in tracker.confirmed():
        if tr["color"] != color or t - tr["last_t"] > max_age_s:
            continue
        px, py = tracker.predict(tr, t)
        if lo < px < hi:
            cands.append((px, py, tr))
    if cands:
        px, py, tr = max(cands, key=lambda c: c[0])
        vx = tr["vx"] if tr["hits"] >= 3 and 0.02 < tr["vx"] < 0.3 \
            else None
        return {"color": color, "x": px, "y": py, "vx": vx,
                "track_id": tr["id"], "source": "track"}
    raw = [d for d in dets if d["color"] == color and lo < d["x"] < hi]
    if raw:
        d = max(raw, key=lambda d: d["x"])
        return {"color": color, "x": d["x"], "y": d["y"], "vx": None,
                "track_id": None, "source": "detection"}
    return None


# ----------------------------------------------------------------------
# Measured quality metrics
# ----------------------------------------------------------------------

def evaluate_detections(dets, ground_truth, max_dist_m=0.03):
    """Precision/recall and position error vs ground-truth cube poses.

    ``ground_truth``: [{color, x, y}, ...]. A detection matches the
    nearest unmatched same-colour truth within ``max_dist_m``; merged
    blobs count as neither true nor false positives (they are logged
    separately) so overlap cannot inflate or hide errors.
    """
    usable = [d for d in dets if not d.get("merged")]
    pairs = []
    for di, d in enumerate(usable):
        for gi, g in enumerate(ground_truth):
            if d["color"] != g["color"]:
                continue
            dist = math.hypot(d["x"] - g["x"], d["y"] - g["y"])
            if dist <= max_dist_m:
                pairs.append((dist, di, gi))
    pairs.sort()
    used_d, used_g, errors = set(), set(), []
    for dist, di, gi in pairs:
        if di in used_d or gi in used_g:
            continue
        used_d.add(di)
        used_g.add(gi)
        errors.append(dist * 1000.0)  # mm
    tp = len(errors)
    fp = len(usable) - tp
    fn = len(ground_truth) - tp
    return {
        "tp": tp, "fp": fp, "fn": fn,
        "precision": tp / (tp + fp) if tp + fp else None,
        "recall": tp / (tp + fn) if tp + fn else None,
        "pos_error_mm_mean": sum(errors) / len(errors) if errors else None,
        "pos_error_mm_max": max(errors) if errors else None,
        "merged": len(dets) - len(usable),
        "missed": [ground_truth[gi] for gi in range(len(ground_truth))
                   if gi not in used_g],
    }


def count_id_switches(frames, max_dist_m=0.03):
    """Count ID switches over a sequence of matched frames.

    ``frames``: list of (ground_truth, tracks) where ground_truth items
    carry {id, color, x, y} and tracks are Tracker track dicts (or
    {id, color, x, y}). A switch is a ground-truth cube whose matched
    track ID changes between consecutive frames where it was matched.
    """
    last_track_for = {}
    switches = 0
    for ground_truth, tracks in frames:
        pairs = []
        for g in ground_truth:
            for tr in tracks:
                if g["color"] != tr["color"]:
                    continue
                dist = math.hypot(g["x"] - tr["x"], g["y"] - tr["y"])
                if dist <= max_dist_m:
                    pairs.append((dist, g["id"], tr["id"]))
        pairs.sort()
        used_g, used_t = set(), set()
        for dist, gid, tid in pairs:
            if gid in used_g or tid in used_t:
                continue
            used_g.add(gid)
            used_t.add(tid)
            if gid in last_track_for and last_track_for[gid] != tid:
                switches += 1
            last_track_for[gid] = tid
    return switches


class RunMetrics:
    """Per-run measured summary: latency, detection quality, tracking.

    Feed every frame's detections (+ ground truth when scoring) and the
    tracker; ``summary()`` returns plain numbers for the run log. Misses
    are counted with their ground-truth identity, never hidden.
    """

    def __init__(self):
        self.frames = 0
        self.latency_ms = []
        self.tp = self.fp = self.fn = self.merged = 0
        self.pos_errors_mm = []
        self.miss_log = []

    def add_frame(self, dets, latency_ms=None, ground_truth=None, t=None):
        self.frames += 1
        if latency_ms is not None:
            self.latency_ms.append(float(latency_ms))
        if ground_truth is not None:
            ev = evaluate_detections(dets, ground_truth)
            self.tp += ev["tp"]
            self.fp += ev["fp"]
            self.fn += ev["fn"]
            self.merged += ev["merged"]
            if ev["pos_error_mm_mean"] is not None:
                self.pos_errors_mm.append(ev["pos_error_mm_mean"])
            for g in ev["missed"]:
                self.miss_log.append({"t": t, "color": g["color"],
                                      "x": g["x"], "y": g["y"],
                                      "cause": "no_detection_within_gate"})

    def summary(self, tracker=None):
        lat = sorted(self.latency_ms)
        out = {
            "frames": self.frames,
            "precision": self.tp / (self.tp + self.fp) if self.tp + self.fp else None,
            "recall": self.tp / (self.tp + self.fn) if self.tp + self.fn else None,
            "tp": self.tp, "fp": self.fp, "fn": self.fn,
            "merged_blobs": self.merged,
            "pos_error_mm_mean": (sum(self.pos_errors_mm)
                                  / len(self.pos_errors_mm)
                                  if self.pos_errors_mm else None),
            "latency_ms_mean": sum(lat) / len(lat) if lat else None,
            "latency_ms_p95": (lat[min(len(lat) - 1,
                                       int(0.95 * len(lat)))]
                               if lat else None),
            "misses_logged": len(self.miss_log),
        }
        if tracker is not None:
            out["tracks"] = dict(tracker.stats)
        return out
