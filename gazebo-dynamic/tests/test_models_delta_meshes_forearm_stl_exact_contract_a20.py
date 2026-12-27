"""Exact static contract for models/Delta/meshes/Forearm.stl (A20).

Whole-source size+SHA256 pin: any append/removal/reordering/duplicate/
alteration fails. Static bytes only; never loads/executes the source,
never runs Gazebo/Octave/ROS2/run.sh.
"""
import hashlib
import pathlib
import struct

SRC = (
    pathlib.Path(__file__).resolve().parents[2]
    / "models" / "Delta" / "meshes" / "Forearm.stl"
)


def test_exact_whole_source_pin():
    data = SRC.read_bytes()
    assert len(data) == 137284
    assert hashlib.sha256(data).hexdigest() == (
        "94eb9bcacaadce18ecc080e566047e6e0436eb26162d6161b33d96f0538b0aaf"
    )


def test_structured_pins():
    data = SRC.read_bytes()
    assert data[:19] == b"STLB ATF 15.17.0.0 "
    assert hashlib.sha256(data[:80]).hexdigest() == (
        "0efb76ee306942892b38db50c996be9761b62b7eeed56ffcb2765522a4d91212"
    )
    triangles = struct.unpack("<I", data[80:84])[0]
    assert triangles == 2744
    assert len(data) == 84 + 50 * triangles
    assert data[84:134].hex() == (
        "b95bb6be465f6b3f03c12abe6b3743c3033c90428768104451f63dc3d22a8a"
        "42ca6b0944358544c313288f42965c1044630c"
    )
    assert data[-50:].hex() == (
        "54203c3ec43ad9bd612c7abf01693dc310fe8142dbdf10448dc23dc352208"
        "2422edb1044084a3dc353cf844286d71044630c"
    )
