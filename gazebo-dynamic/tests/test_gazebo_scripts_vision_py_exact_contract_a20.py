"""Exact static contract for gazebo-dynamic/scripts/vision.py (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never imports/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = pathlib.Path(__file__).resolve().parents[1] / "scripts" / "vision.py"


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 27374
    assert hashlib.sha256(data).hexdigest() == (
        "c5ecefbb107503de712e672032ada902662c464af5da5e18e8fa3fd0c974a496"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 626
    assert lines[0] == (
        '"""Overhead-camera vision: robust colour detection, '
        "multi-object tracking,"
    )
    assert lines[-1] == "        return out"
    assert 'if __name__ == "__main__":' not in text
    imports = [line for line in lines if line.startswith("import ")]
    assert imports == [
        "import math",
        "import time",
        "import cv2",
        "import numpy as np",
    ]
    for anchor in (
        "CAM_POS = np.array([-0.55, 0.0, 1.05])",
        "W, H, HFOV = 640, 480, 1.15",
        "FX = (W / 2) / math.tan(HFOV / 2)",
        "FY = FX",
        "CUBE_TOP_Z = 0.22",
        "CUBE_SIZE_M = 0.040",
        "M_PER_PX = (CAM_POS[2] - CUBE_TOP_Z) / FX",
        "HSV_RANGES = {",
        "MIN_SIDE_M = 0.022        # ~13 px; below this it is not a 40 mm cube",
        "MAX_SIDE_M = 0.058        # ~35 px equiv. side; allows the side face",
        "MAX_ASPECT = 1.7          # rotated-rect long/short side",
        "MIN_SOLIDITY = 0.80       # contour area / convex-hull area",
        "MERGED_AREA_FACTOR = 1.30  # blob area vs expected single cube at that x",
    ):
        assert anchor in lines
    assert "MIN_EXTENT = 0.86" in text
    definitions = re.findall(
        r"^(?:def|class) (\w+)", text, flags=re.MULTILINE
    )
    assert definitions == [
        "expected_blob_area", "pixel_to_world", "world_to_pixel",
        "_circular_hue_stats", "build_hsv_ranges", "sample_hsv",
        "apply_camera_realism", "_shape_metrics", "detect", "detect_timed",
        "Tracker", "select_target", "evaluate_detections",
        "count_id_switches", "RunMetrics",
    ]
