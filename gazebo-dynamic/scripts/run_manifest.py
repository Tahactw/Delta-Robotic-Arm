#!/usr/bin/env python3
"""Deterministic run manifest for gazebo-dynamic simulation inputs.

Emits a JSON manifest describing exactly what a simulation run was
built from, so two runs can be compared byte-for-byte:

- SHA-256 and size of every sim input file (world, plugin source and
  build script, run script, and every scripts/*.py), with any expected
  input that is missing listed explicitly instead of silently skipped;
- versions that are actually declared in those files (SDF version and
  world/plugin names from the world file, gz-* package versions named
  in plugin/build.sh, and __version__/VERSION constants in scripts --
  null when a script declares none, never invented);
- run parameters (seed, belt speed, cubes, ...) taken from
  scripts/scenario.py's Scenario.manifest() when available, otherwise
  from the same environment variables scenario.py documents, with the
  source recorded either way.

Output is deterministic: sorted keys, stable file ordering, relative
paths, and no timestamps.  Running it twice on unchanged inputs
produces byte-identical JSON, and the manifest carries a
``manifest_sha256`` digest of its own canonical content.

Usage:
  run_manifest.py [--root DIR] [--out FILE] [--include-results]
                  [--seed N] [--belt MPS] [--cubes N]
                  [--no-import-scenario]
  run_manifest.py --check MANIFEST.json   # exit 1 if inputs changed
  run_manifest.py --self-test

Exit codes: 0 ok / inputs unchanged, 1 check mismatch,
2 no usable inputs (root missing or every input missing).
"""
import argparse
import hashlib
import json
import os
import re
import sys
import tempfile
from pathlib import Path

# Expected sim inputs, relative to the gazebo-dynamic root.  Scripts
# are discovered (scripts/*.py) so new scripts are hashed too; the
# fixed entries below must exist or be reported missing.
FIXED_INPUTS = [
    "run.sh",
    "worlds/pickplace.sdf",
    "plugin/DeltaControl.cc",
    "plugin/build.sh",
]
RESULT_INPUTS = [
    "results/run_result_seed7.json",
    "results/run_result_seed42.json",
    "results/control_log_seed7.csv",
    "results/control_log_seed42.csv",
]
# Environment variables documented by scripts/scenario.py, with the
# defaults it documents.  Used only when scenario.py cannot be
# imported; values are recorded as strings exactly as supplied.
PARAM_ENV = [
    ("SEED", "7"), ("CUBES", "6"), ("BELT_SPEED", None), ("BELT", "0.10"),
    ("N_COLORS", "3"), ("CUBE_MASS_G", "50"), ("CUBE_SIZE_MM", "40"),
    ("MIXED_SIZES", "0"), ("ARRIVAL_GAP_S", None),
    ("SPACING_JITTER", None), ("SPEED_SCALE", "1.0"),
]


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def file_entry(root, rel):
    path = root / rel
    if not path.is_file():
        return None
    return {"path": rel, "size": path.stat().st_size,
            "sha256": sha256_file(path)}


def discover_inputs(root, include_results):
    rels = list(FIXED_INPUTS)
    scripts = root / "scripts"
    if scripts.is_dir():
        rels += [f"scripts/{p.name}" for p in sorted(scripts.glob("*.py"))]
    worlds = root / "worlds"
    if worlds.is_dir():
        rels += [f"worlds/{p.name}" for p in sorted(worlds.glob("*.sdf"))
                 if f"worlds/{p.name}" not in rels]
    if include_results:
        rels += RESULT_INPUTS
    return sorted(set(rels))


def world_versions(root):
    """SDF/world/plugin declarations parsed from the world file."""
    info = {"sdf_version": None, "world_name": None, "plugins": []}
    path = root / "worlds" / "pickplace.sdf"
    if not path.is_file():
        return info
    text = path.read_text(errors="replace")
    m = re.search(r'<sdf\s+version="([^"]+)"', text)
    if m:
        info["sdf_version"] = m.group(1)
    m = re.search(r'<world\s+name="([^"]+)"', text)
    if m:
        info["world_name"] = m.group(1)
    plugins = re.findall(
        r'<plugin\s+filename="([^"]+)"\s+name="([^"]+)"', text)
    info["plugins"] = [{"filename": f, "name": n}
                       for f, n in sorted(set(plugins))]
    # The DeltaControl system plugin is loaded from plugin/ via
    # GZ_SIM_SYSTEM_PLUGIN_PATH (run.sh); record it if referenced.
    if "DeltaControl" in text:
        info["delta_control_plugin_referenced"] = True
    return info


def plugin_versions(root):
    """gz-* package versions named in plugin/build.sh, if present."""
    path = root / "plugin" / "build.sh"
    if not path.is_file():
        return {"build_packages": []}
    text = path.read_text(errors="replace")
    pkgs = sorted(set(re.findall(r"\bgz-[a-z]+[0-9]+\b", text)))
    std = re.search(r"-std=(c\+\+[0-9]+)", text)
    return {"build_packages": pkgs,
            "cxx_standard": std.group(1) if std else None}


def script_versions(root):
    """Declared __version__/VERSION per script; null when undeclared."""
    versions = {}
    scripts = root / "scripts"
    if not scripts.is_dir():
        return versions
    for p in sorted(scripts.glob("*.py")):
        text = p.read_text(errors="replace")
        m = re.search(r'^(?:__version__|VERSION)\s*=\s*["\']([^"\']+)["\']',
                      text, re.M)
        versions[f"scripts/{p.name}"] = m.group(1) if m else None
    return versions


def run_parameters(root, env, import_scenario=True):
    """Seed/belt/etc. from scenario.py if importable, else from env."""
    if import_scenario and (root / "scripts" / "scenario.py").is_file():
        try:
            sys.path.insert(0, str(root / "scripts"))
            try:
                import scenario  # noqa: PLC0415 - sibling sim module
                params = scenario.Scenario(dict(env)).manifest()
            finally:
                sys.path.pop(0)
            return {"source": "scripts/scenario.py:Scenario.manifest",
                    "values": params}
        except Exception as exc:  # recorded, never hidden
            return {"source": "environment (scenario.py import failed)",
                    "import_error": f"{type(exc).__name__}: {exc}",
                    "values": env_parameters(env)}
    return {"source": "environment (scenario.py not imported)",
            "values": env_parameters(env)}


def env_parameters(env):
    values = {}
    for name, default in PARAM_ENV:
        values[name] = env.get(name, default)
    # scenario.py: BELT_SPEED falls back to BELT, then 0.10 m/s.
    if values["BELT_SPEED"] is None:
        values["BELT_SPEED"] = values["BELT"]
    return values


def build_manifest(root, env, include_results=False,
                   import_scenario=True):
    root = Path(root)
    rels = discover_inputs(root, include_results)
    files, missing = [], []
    for rel in rels:
        entry = file_entry(root, rel)
        if entry is None:
            missing.append(rel)
        else:
            files.append(entry)
    manifest = {
        "manifest_version": 1,
        "root": root.name,
        "files": files,
        "missing_inputs": missing,
        "versions": {
            "world": world_versions(root),
            "plugin": plugin_versions(root),
            "scripts": script_versions(root),
        },
        "parameters": run_parameters(root, env, import_scenario),
    }
    canonical = json.dumps(manifest, sort_keys=True,
                           separators=(",", ":")).encode()
    manifest["manifest_sha256"] = hashlib.sha256(canonical).hexdigest()
    return manifest


def render(manifest):
    return json.dumps(manifest, indent=2, sort_keys=True) + "\n"


def self_test():
    with tempfile.TemporaryDirectory() as td:
        root = Path(td) / "gazebo-dynamic"
        (root / "worlds").mkdir(parents=True)
        (root / "plugin").mkdir()
        (root / "scripts").mkdir()
        (root / "run.sh").write_text("SEED=${SEED:-7}\n")
        (root / "worlds" / "pickplace.sdf").write_text(
            '<sdf version="1.9"><world name="delta_world">'
            '<plugin filename="gz-sim-physics-system" '
            'name="gz::sim::systems::Physics"/></world></sdf>\n')
        (root / "plugin" / "DeltaControl.cc").write_text("// plugin\n")
        (root / "plugin" / "build.sh").write_text(
            "g++ -std=c++17 $(pkg-config gz-sim8 gz-transport13)\n")
        (root / "scripts" / "main.py").write_text('__version__ = "1.2"\n')
        (root / "scripts" / "helper.py").write_text("# no version\n")
        env = {"SEED": "42", "BELT": "0.08"}
        m1 = build_manifest(root, env, import_scenario=False)
        m2 = build_manifest(root, env, import_scenario=False)
        assert render(m1) == render(m2), "output not deterministic"
        by_path = {f["path"]: f for f in m1["files"]}
        expect = hashlib.sha256(b"SEED=${SEED:-7}\n").hexdigest()
        assert by_path["run.sh"]["sha256"] == expect
        assert m1["missing_inputs"] == [], m1["missing_inputs"]
        assert m1["versions"]["world"]["sdf_version"] == "1.9"
        assert m1["versions"]["plugin"]["build_packages"] == [
            "gz-sim8", "gz-transport13"]
        assert m1["versions"]["scripts"]["scripts/main.py"] == "1.2"
        assert m1["versions"]["scripts"]["scripts/helper.py"] is None
        assert m1["parameters"]["values"]["SEED"] == "42"
        assert m1["parameters"]["values"]["BELT_SPEED"] == "0.08"
        # A changed input must change the digest; a removed input
        # must be reported missing, not dropped.
        (root / "run.sh").write_text("SEED=${SEED:-9}\n")
        m3 = build_manifest(root, env, import_scenario=False)
        assert m3["manifest_sha256"] != m1["manifest_sha256"]
        (root / "plugin" / "build.sh").unlink()
        m4 = build_manifest(root, env, import_scenario=False)
        assert m4["missing_inputs"] == ["plugin/build.sh"]
    print("self-test: PASS")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", default=str(Path(__file__).resolve().parent.parent),
                    help="gazebo-dynamic root (default: parent of scripts/)")
    ap.add_argument("--out", help="write manifest JSON to this file")
    ap.add_argument("--include-results", action="store_true",
                    help="also hash seed 7/42 result files")
    ap.add_argument("--seed", type=int)
    ap.add_argument("--belt", type=float, help="belt speed, m/s")
    ap.add_argument("--cubes", type=int)
    ap.add_argument("--no-import-scenario", action="store_true",
                    help="read parameters from the environment only")
    ap.add_argument("--check", metavar="MANIFEST.json",
                    help="compare current inputs against a saved manifest")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args(argv)
    if args.self_test:
        return self_test()
    root = Path(args.root)
    if not root.is_dir():
        print(f"error: root not found: {root}", file=sys.stderr)
        return 2
    env = dict(os.environ)
    if args.seed is not None:
        env["SEED"] = str(args.seed)
    if args.belt is not None:
        env["BELT_SPEED"] = str(args.belt)
    if args.cubes is not None:
        env["CUBES"] = str(args.cubes)
    manifest = build_manifest(root, env, args.include_results,
                              import_scenario=not args.no_import_scenario)
    if not manifest["files"]:
        print("error: no sim inputs found under root", file=sys.stderr)
        return 2
    if args.check:
        saved = json.loads(Path(args.check).read_text())
        if saved.get("manifest_sha256") == manifest["manifest_sha256"]:
            print(f"check: PASS inputs unchanged "
                  f"({manifest['manifest_sha256'][:16]}...)")
            return 0
        old = {f["path"]: f["sha256"] for f in saved.get("files", [])}
        new = {f["path"]: f["sha256"] for f in manifest["files"]}
        for rel in sorted(set(old) | set(new)):
            if old.get(rel) != new.get(rel):
                print(f"check: CHANGED {rel}")
        if saved.get("parameters") != manifest["parameters"]:
            print("check: CHANGED parameters")
        return 1
    text = render(manifest)
    if args.out:
        Path(args.out).write_text(text)
        print(f"wrote {args.out}: {len(manifest['files'])} files, "
              f"{len(manifest['missing_inputs'])} missing, "
              f"manifest_sha256={manifest['manifest_sha256']}")
    else:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
