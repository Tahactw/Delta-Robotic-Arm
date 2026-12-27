"""Exact contract for octave-pid-a/graphs-A3/pid_pd_metrics.csv (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static bytes/text only; never executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib

SRC = (
    pathlib.Path(__file__).resolve().parents[2]
    / "octave-pid-a" / "graphs-A3" / "pid_pd_metrics.csv"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 472
    assert hashlib.sha256(data).hexdigest() == (
        "a7b63bda7a9b961b45580d17d5a5d40c64f165d512d01d880740c7fdd4cb927d"
    )


def test_structured_pins():
    lines = SRC.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 11
    assert lines[0] == "metric,pid_ki1.2,pd_ki0"
    assert lines[1] == (
        "error_rms_rad,0.025005909015299425,0.02658156040152737"
    )
    assert lines[-1] == "overshoot_percent,0.0,0.0"
    assert [line.split(",")[0] for line in lines] == [
        "metric", "error_rms_rad", "error_mean_abs_rad",
        "error_max_abs_rad", "error_final_rad", "torque_rms_nm",
        "torque_peak_nm", "torque_integral_abs_nm_s",
        "saturation_percent", "settling_time_s", "overshoot_percent",
    ]
    assert all(len(line.split(",")) == 3 for line in lines)
