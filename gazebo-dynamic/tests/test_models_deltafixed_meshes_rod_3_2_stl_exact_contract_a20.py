"""Exact static contract for models/DeltaFixed/meshes/rod_3_2.stl (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static bytes only; never loads/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import struct

SRC = (
    pathlib.Path(__file__).resolve().parents[2]
    / "models" / "DeltaFixed" / "meshes" / "rod_3_2.stl"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 155684
    assert hashlib.sha256(data).hexdigest() == (
        "aafe6ba55963b9608505a77fd66a4ce51c6243f5f8c89dcec1486a08f78bf8bc"
    )


def test_structured_pins():
    data = SRC.read_bytes()
    assert data[:80] == b"\x00" * 80
    triangles = struct.unpack("<I", data[80:84])[0]
    assert triangles == 3112
    assert len(data) == 84 + 50 * triangles
    assert data[84:134].hex() == (
        "b4b6403ee09479bf322af33d72970d418d2bcfbf77ee45c19cd3fd402fdce"
        "ebf25314fc13c89204342dceebf75d57ec30000"
    )
    assert data[-50:].hex() == (
        "088358bf00000000b89808bfa93d78411880ef40435468c1877e6f41f448f"
        "84022775ac1a2957a41f448f8403f0b6cc10000"
    )
