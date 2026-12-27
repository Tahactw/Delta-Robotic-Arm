"""Exact static contract for ros2/delta_bridge/setup.py (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static text only; never imports/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import re

SRC = (
    pathlib.Path(__file__).resolve().parents[2]
    / "ros2" / "delta_bridge" / "setup.py"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 624
    assert hashlib.sha256(data).hexdigest() == (
        "11dcdce6e3ae7e164c81832fcc17372de47fa68bd45e8b29a13972caaf980b5a"
    )


def test_structured_pins():
    text = SRC.read_text(encoding="utf-8")
    lines = text.splitlines()
    assert len(lines) == 18
    assert lines[0] == "from setuptools import find_packages, setup"
    assert lines[-1] == ")"
    keywords = re.findall(r"^    (\w+)=", text, flags=re.MULTILINE)
    assert keywords == [
        "name", "version", "packages", "data_files", "install_requires",
        "zip_safe", "maintainer", "maintainer_email", "description",
        "license", "entry_points",
    ]
    assert '    name="delta_bridge",' in lines
    assert '    version="0.1.0",' in lines
    assert "    packages=find_packages()," in lines
    assert '    install_requires=["setuptools"],' in lines
    assert "    zip_safe=True," in lines
    assert '    maintainer="Agent 4, Squad 1",' in lines
    assert '    maintainer_email="agent4@squad1",' in lines
    assert (
        '    description="ROS2 to Gazebo transport bridge for the '
        'Delta robot (#85).",' in lines
    )
    assert '    license="Apache-2.0",' in lines
    assert '        "bridge_node = delta_bridge.bridge_node:main"]},' in lines
