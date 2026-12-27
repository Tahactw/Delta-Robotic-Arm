"""Exact static contract for models/DeltaFixed/meshes/rod_1_2.stl (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static bytes only; never loads/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import struct

SRC = (
    pathlib.Path(__file__).resolve().parents[2]
    / "models" / "DeltaFixed" / "meshes" / "rod_1_2.stl"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 155684
    assert hashlib.sha256(data).hexdigest() == (
        "17e6951ec9dd7a650613697cb1b43ebf1417d862bac02444d41eb3dbb5f320a4"
    )


def test_structured_pins():
    data = SRC.read_bytes()
    assert data[:80] == b"\x00" * 80
    triangles = struct.unpack("<I", data[80:84])[0]
    assert triangles == 3112
    assert len(data) == 84 + 50 * triangles
    assert data[84:134].hex() == (
        "050e403fb583263f282af33d12a454c0d66b0b4177ee45c1ec8f29c0aab000"
        "4125314fc11ee79dc2ba330c4375d57ec30000"
    )
    assert data[-50:].hex() == (
        "ee82d83e41813bbfb69808bf4f9e68c180f51e41435468c1870c68c124301"
        "54122775ac114986dc1e1ca1e413f0b6cc10000"
    )
