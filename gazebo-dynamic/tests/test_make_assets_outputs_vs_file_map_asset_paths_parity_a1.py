"""Static parity contract (#1122): make_assets.py output filenames vs
FILE_MAP.md asset paths.

make_assets.py writes five assets under results/assets/ from
results/delta_gazebo.mp4.  FILE_MAP.md documents the input video but
none of the output filenames, the results/assets/ directory, or the
script itself.  This pins that divergence exactly so either side
changing fails here first.  Stdlib only; parsed as AST/text, the
target script is never imported or executed.
"""
import ast
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MAKE_ASSETS = ROOT / "scripts" / "make_assets.py"
FILE_MAP = ROOT / "FILE_MAP.md"

EXPECTED_OUTPUTS = {
    "still_pick.png", "still_carry.png", "still_place.png",
    "contact_sheet_1fps.png", "pick_clip.gif",
}
EXPECTED_MOMENTS = {"pick", "carry", "place"}


def string_constants():
    tree = ast.parse(MAKE_ASSETS.read_text())
    return {
        node.value
        for node in ast.walk(tree)
        if isinstance(node, ast.Constant) and isinstance(node.value, str)
    }


def moment_names():
    tree = ast.parse(MAKE_ASSETS.read_text())
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and any(
            isinstance(t, ast.Name) and t.id == "moments"
            for t in node.targets
        ) and isinstance(node.value, ast.Dict):
            return {k.value for k in node.value.keys}
    raise AssertionError("moments dict not found")


def test_make_assets_output_filenames_exact():
    constants = string_constants()
    # Fixed-name outputs appear as literal constants.
    assert {"contact_sheet_1fps.png", "pick_clip.gif"} <= constants
    # Stills are still_<moment>.png for each pinned moment.
    assert moment_names() == EXPECTED_MOMENTS
    stills = {f"still_{name}.png" for name in EXPECTED_MOMENTS}
    assert stills | {"contact_sheet_1fps.png", "pick_clip.gif"} == EXPECTED_OUTPUTS
    # Output directory is results/assets; input is the run video.
    assert {"results", "assets", "delta_gazebo.mp4"} <= constants


def test_file_map_documents_input_but_no_outputs():
    text = FILE_MAP.read_text()
    assert "results/delta_gazebo.mp4" in text
    # Pinned divergence: no output filename, asset dir, or script name.
    for name in EXPECTED_OUTPUTS:
        assert name not in text
    assert "results/assets" not in text
    assert "make_assets" not in text
