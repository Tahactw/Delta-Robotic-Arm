#!/usr/bin/env python3
"""Validate a Gazebo SDF world before running it.

Checks, without modifying the world file:

* the file is well-formed XML with an ``<sdf>`` root;
* entity names are present and unique within their SDF scope (for
  example links/joints within their parent model, collisions/visuals/
  sensors within their parent link). The same name in different models
  is normal SDF scoping and is not flagged;
* joint ``parent``/``child`` references resolve to links in scope;
* known numeric elements contain the right number of finite values
  (no ``nan``/``inf`` or non-numeric tokens), with basic physical range
  checks such as positive radius/length/mass and colour components in
  [0, 1];
* file references resolve: ``<uri>`` mesh/model references, ``file://``
  and relative paths are checked against the world directory and model
  search paths. Bare Gazebo system-plugin names are reported as
  externally resolved; a bare plugin library that is not found in the
  plugin search paths is a warning (it may be built or installed at run
  time), and an error with ``--strict-references``.

Exit codes:
    0  valid (warnings allowed unless a strict flag is used)
    1  validation errors, unreadable file, or invalid XML
    2  no input files found, or invalid command line

Examples:
    python3 gazebo-dynamic/scripts/validate_world.py
    python3 gazebo-dynamic/scripts/validate_world.py gazebo-dynamic/worlds/pickplace.sdf
    python3 gazebo-dynamic/scripts/validate_world.py --json
    python3 gazebo-dynamic/scripts/validate_world.py --model-path models --strict-references
"""

from __future__ import annotations

import argparse
import glob as glob_module
import json
import math
import os
import re
import sys
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Iterable, Optional, Sequence
from urllib.parse import unquote, urlparse

# Tags whose name must be unique among siblings (same parent element).
SCOPED_NAME_TAGS = {
    "world", "model", "link", "joint", "sensor", "frame",
    "collision", "visual", "light", "actor",
}
# Tags that must carry a non-empty name attribute.
REQUIRED_NAME_TAGS = {"world", "model", "link", "joint", "sensor"}
BOOLEAN_TAGS = {
    "static", "cast_shadows", "always_on", "enable", "enabled",
    "kinematic", "allow_auto_disable", "must_be_base_link",
}
# Numeric element -> allowed token counts. None means any positive count.
NUMERIC_ARITY: dict[str, Optional[set[int]]] = {
    "pose": {6},
    "size": {2, 3},
    "ambient": {3, 4},
    "diffuse": {3, 4},
    "specular": {3, 4},
    "background": {3, 4},
    "emissive": {3, 4},
    "normal": {3},
    "xyz": {3},
    "scale": {1, 3},
    "gravity": {3},  # world gravity vector; link gravity is boolean, handled below
    "radius": {1},
    "length": {1},
    "mass": {1},
    "ixx": {1}, "iyy": {1}, "izz": {1},
    "ixy": {1}, "ixz": {1}, "iyz": {1},
    "mu": {1}, "mu2": {1},
    "lower": {1}, "upper": {1}, "effort": {1}, "velocity": {1},
    "width": {1}, "height": {1},
    "horizontal_fov": {1}, "near": {1}, "far": {1},
    "update_rate": {1},
    "max_step_size": {1}, "real_time_factor": {1}, "real_time_update_rate": {1},
    "iters": {1}, "sor": {1}, "cfm": {1}, "erp": {1},
    "contact_surface_layer": {1},
    "split_impulse_penetration_threshold": {1},
    "restitution_coefficient": {1},
    "threshold": {1}, "min_depth": {1}, "max_depth": {1},
    "mean": {1}, "stddev": {1},
    "spring_stiffness": {1}, "spring_reference": {1},
    "damping": {1}, "friction": {1},
}
POSITIVE_TAGS = {
    "radius", "length", "mass", "width", "height", "near", "far",
    "update_rate", "max_step_size", "horizontal_fov",
}
NON_NEGATIVE_TAGS = {
    "mu", "mu2", "ixx", "iyy", "izz", "effort", "velocity",
    "restitution_coefficient", "min_depth", "max_depth", "stddev",
}
COLOR_TAGS = {"ambient", "diffuse", "specular", "background", "emissive"}
NONFINITE_RE = re.compile(r"(?<![\w.])(?:[+-]?(?:nan|inf|infinity))(?![\w.])", re.IGNORECASE)
SYSTEM_PLUGIN_RE = re.compile(r"^(?:lib)?gz[-_].*", re.IGNORECASE)


@dataclass
class Reference:
    kind: str
    value: str
    status: str  # resolved, missing, external, unresolved-plugin
    resolved_path: Optional[str] = None
    context: str = ""


@dataclass
class FileReport:
    path: str
    valid_xml: bool = False
    sdf_version: Optional[str] = None
    elements: int = 0
    models: int = 0
    links: int = 0
    joints: int = 0
    sensors: int = 0
    plugins: int = 0
    named_elements: int = 0
    numeric_tokens_checked: int = 0
    references: list[Reference] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def valid(self) -> bool:
        return self.valid_xml and not self.errors


def discover_inputs(inputs: Sequence[str]) -> list[Path]:
    found: list[Path] = []

    def add(path: Path) -> None:
        try:
            resolved = path.resolve()
        except OSError:
            resolved = path.absolute()
        if resolved not in found:
            found.append(resolved)

    if inputs:
        for item in inputs:
            path = Path(item).expanduser()
            if path.is_dir():
                for match in sorted(path.glob("*.sdf")):
                    add(match)
            elif path.is_file():
                add(path)
            else:
                try:
                    matches = sorted(Path(p) for p in glob_module.glob(item))
                except (OSError, ValueError):
                    matches = []
                if matches:
                    for match in matches:
                        if match.is_file():
                            add(match)
                else:
                    add(path)
        return found

    script_dir = Path(__file__).resolve().parent
    candidates = [
        script_dir.parent / "worlds" / "pickplace.sdf",
        Path.cwd() / "worlds" / "pickplace.sdf",
        Path.cwd() / "gazebo-dynamic" / "worlds" / "pickplace.sdf",
    ]
    for candidate in candidates:
        if candidate.is_file():
            add(candidate)
            break
    return found


def element_path(element: ET.Element, parents: dict[int, ET.Element]) -> str:
    parts: list[str] = []
    current: Optional[ET.Element] = element
    while current is not None:
        label = current.tag
        name = current.attrib.get("name")
        if name:
            label += f"[{name}]"
        parts.append(label)
        current = parents.get(id(current))
    return "/".join(reversed(parts))


def env_paths(*names: str) -> list[Path]:
    paths: list[Path] = []
    for name in names:
        for item in os.environ.get(name, "").split(os.pathsep):
            if item.strip():
                paths.append(Path(item.strip()).expanduser())
    return paths


class ReferenceResolver:
    def __init__(
        self,
        world_path: Path,
        model_paths: Sequence[Path],
        plugin_paths: Sequence[Path],
    ) -> None:
        self.world_dir = world_path.parent
        # Search roots that may contain models/ or a model directory itself.
        roots: list[Path] = []
        for root in [
            self.world_dir,
            self.world_dir.parent,
            self.world_dir.parent.parent,
            Path.cwd(),
            Path(__file__).resolve().parent.parent,
            Path(__file__).resolve().parent.parent.parent,
            *model_paths,
            *env_paths("GZ_SIM_RESOURCE_PATH", "SDF_PATH", "GAZEBO_MODEL_PATH"),
        ]:
            try:
                resolved = root.resolve()
            except OSError:
                resolved = root.absolute()
            if resolved not in roots:
                roots.append(resolved)
        self.roots = roots
        self.plugin_roots = [
            self.world_dir,
            self.world_dir.parent / "plugin",
            Path.cwd(),
            *plugin_paths,
            *env_paths("GZ_SIM_SYSTEM_PLUGIN_PATH", "GAZEBO_PLUGIN_PATH"),
        ]

    def _first_existing(self, candidates: Iterable[Path]) -> Optional[Path]:
        for candidate in candidates:
            if candidate.exists():
                return candidate
        return None

    def resolve_model_uri(self, value: str) -> Optional[Path]:
        # model://ModelName[/relative/path]
        rest = value[len("model://"):]
        parts = [unquote(p) for p in rest.split("/") if p not in ("", ".")]
        if not parts:
            return None
        model_name, tail = parts[0], parts[1:]
        candidates: list[Path] = []
        for root in self.roots:
            candidates.extend([
                root / "models" / model_name / Path(*tail),
                root / model_name / Path(*tail),
                root / "gazebo-dynamic" / "models" / model_name / Path(*tail),
                root / "pickplace" / "models" / model_name / Path(*tail),
            ])
            if root.name == model_name:
                candidates.append(root / Path(*tail))
        found = self._first_existing(candidates)
        if found is not None:
            return found
        if not tail:
            # A bare model reference resolves if a model directory exists.
            for root in self.roots:
                for candidate in (
                    root / "models" / model_name,
                    root / model_name,
                ):
                    if (candidate / "model.config").exists() or (
                        candidate / "model.sdf"
                    ).exists():
                        return candidate
        return None

    def resolve_path(self, value: str) -> Optional[Path]:
        raw = unquote(value)
        if raw.startswith("file://"):
            parsed = urlparse(raw)
            raw = unquote(parsed.path)
        path = Path(raw).expanduser()
        if path.is_absolute():
            return path if path.exists() else None
        candidates = [self.world_dir / path, Path.cwd() / path]
        candidates.extend(root / path for root in self.roots)
        return self._first_existing(candidates)

    def resolve_plugin(self, value: str) -> Optional[Path]:
        path = Path(value)
        candidates: list[Path] = []
        names = [value]
        if not value.endswith((".so", ".dylib", ".dll")):
            names.extend([f"lib{value}.so", f"{value}.so"])
        for root in self.plugin_roots:
            for name in names:
                candidates.append(root / name)
        if "/" in value or value.startswith("."):
            found = self.resolve_path(value)
            if found is not None:
                return found
        return self._first_existing(candidates)


def validate_file(
    path: Path,
    model_paths: Sequence[Path],
    plugin_paths: Sequence[Path],
    strict_references: bool,
) -> FileReport:
    report = FileReport(path=str(path))
    error = report.errors.append
    warn = report.warnings.append

    if not path.is_file():
        error("file not found")
        return report

    try:
        raw = path.read_bytes()
    except OSError as exc:
        error(f"could not read file: {exc}")
        return report

    if b"<!ENTITY" in raw.upper():
        error("DOCTYPE ENTITY declarations are not allowed in a validated world file")
        return report

    try:
        root = ET.fromstring(raw)
    except ET.ParseError as exc:
        line, column = getattr(exc, "position", (None, None))
        where = f" at line {line} column {column}" if line is not None else ""
        error(f"invalid XML{where}: {exc}")
        return report

    report.valid_xml = True
    if root.tag != "sdf":
        error(f"root element must be <sdf>, got <{root.tag}>")
    report.sdf_version = root.attrib.get("version")
    if not report.sdf_version:
        warn("missing sdf version attribute")
    if root.find("world") is None and root.find("model") is None:
        error("sdf contains neither a <world> nor a <model>")

    elements = list(root.iter())
    report.elements = len(elements)
    report.named_elements = sum(1 for e in elements if e.attrib.get("name"))

    parents: dict[int, ET.Element] = {}
    for parent in elements:
        for child in list(parent):
            parents[id(child)] = parent

    def is_entity_definition(element: ET.Element) -> bool:
        """True for an entity definition, not a same-named config element.

        For example ``<plugin><link>belt</link></plugin>`` is a link
        reference in plugin configuration, not a ``<link>`` definition.
        """
        parent = parents.get(id(element))
        parent_tag = parent.tag if parent is not None else None
        return {
            "world": parent_tag == "sdf",
            "model": parent_tag in {"sdf", "world", "model"},
            "link": parent_tag == "model",
            "joint": parent_tag == "model",
            "sensor": parent_tag in {"link", "model"},
            "frame": parent_tag in {"world", "model", "link"},
            "collision": parent_tag == "link",
            "visual": parent_tag == "link",
            "light": parent_tag in {"world", "model", "link"},
            "actor": parent_tag == "world",
        }.get(element.tag, False)

    report.models = sum(
        1 for e in elements if e.tag == "model" and is_entity_definition(e)
    )
    report.links = sum(
        1 for e in elements if e.tag == "link" and is_entity_definition(e)
    )
    report.joints = sum(
        1 for e in elements if e.tag == "joint" and is_entity_definition(e)
    )
    report.sensors = sum(
        1 for e in elements if e.tag == "sensor" and is_entity_definition(e)
    )
    report.plugins = sum(1 for e in elements if e.tag == "plugin")

    def context(element: ET.Element) -> str:
        return element_path(element, parents)

    # Scoped duplicate names and required names.
    sibling_groups: dict[tuple[int, str, str], list[ET.Element]] = defaultdict(list)
    for element in elements:
        name = element.attrib.get("name")
        if (
            element.tag in REQUIRED_NAME_TAGS
            and is_entity_definition(element)
            and not (name and name.strip())
        ):
            error(f"{context(element)} is missing a non-empty name attribute")
        if name is not None and not name.strip():
            error(f"{context(element)} has an empty name attribute")
        if (
            element.tag in SCOPED_NAME_TAGS
            and is_entity_definition(element)
            and name
            and name.strip()
        ):
            parent = parents.get(id(element))
            sibling_groups[(id(parent), element.tag, name)].append(element)
    for (_parent_id, tag, name), group in sorted(
        sibling_groups.items(), key=lambda item: (item[0][1], item[0][2])
    ):
        if len(group) > 1:
            scopes = "; ".join(context(e) for e in group)
            error(
                f"duplicate {tag} name {name!r} in the same scope "
                f"({len(group)} occurrences): {scopes}"
            )

    # Joint parent/child references must resolve to links in the parent model.
    for joint in (
        e for e in elements if e.tag == "joint" and is_entity_definition(e)
    ):
        parent_model = parents.get(id(joint))
        link_names = {
            child.attrib.get("name")
            for child in list(parent_model)
            if child.tag == "link" and child.attrib.get("name")
        } if parent_model is not None else set()
        # Nested models expose links as model::link; accept the link part.
        nested_link_names = {
            link.attrib.get("name")
            for model in (parent_model.iter("model") if parent_model is not None else [])
            for link in list(model)
            if link.tag == "link" and link.attrib.get("name")
        }
        known = link_names | nested_link_names | {"world"}
        for role in ("parent", "child"):
            node = joint.find(role)
            if node is None or not (node.text or "").strip():
                error(f"{context(joint)} is missing a <{role}> link reference")
                continue
            ref = (node.text or "").strip()
            leaf = ref.split("::")[-1]
            if ref not in known and leaf not in known:
                error(
                    f"{context(joint)} <{role}> references unknown link {ref!r}"
                )

    # Numeric and boolean element values.
    for element in elements:
        text = (element.text or "").strip()
        # A non-finite token anywhere in text or attributes is a defect,
        # even in an element this validator does not otherwise interpret.
        for attr, value in element.attrib.items():
            if attr == "version":
                continue
            if NONFINITE_RE.search(value):
                error(f"{context(element)} attribute {attr}={value!r} is not finite")
        if text and NONFINITE_RE.search(text):
            error(f"{context(element)} contains a non-finite value: {text[:80]!r}")
            continue

        parent = parents.get(id(element))
        is_link_gravity = element.tag == "gravity" and parent is not None and parent.tag == "link"
        if element.tag in BOOLEAN_TAGS or is_link_gravity:
            if text and text.lower() not in {"true", "false", "0", "1"}:
                error(f"{context(element)} must be a boolean, got {text!r}")
            continue

        if element.tag not in NUMERIC_ARITY:
            continue
        if len(element):
            # Container form, e.g. collision <surface><friction><ode>...
            # rather than the numeric joint-dynamics <friction> value.
            continue
        if not text:
            error(f"{context(element)} must contain a numeric value")
            continue
        tokens = text.split()
        allowed = NUMERIC_ARITY[element.tag]
        if allowed is not None and len(tokens) not in allowed:
            error(
                f"{context(element)} must contain "
                f"{' or '.join(str(n) for n in sorted(allowed))} numeric "
                f"value(s), got {len(tokens)}: {text[:80]!r}"
            )
        values: list[float] = []
        for token in tokens:
            report.numeric_tokens_checked += 1
            try:
                value = float(token)
            except ValueError:
                error(f"{context(element)} has a non-numeric value {token!r}")
                continue
            if not math.isfinite(value):
                error(f"{context(element)} has a non-finite value {token!r}")
                continue
            values.append(value)
        if element.tag in POSITIVE_TAGS and any(v <= 0 for v in values):
            error(f"{context(element)} must be positive, got {text!r}")
        if element.tag in NON_NEGATIVE_TAGS and any(v < 0 for v in values):
            error(f"{context(element)} must not be negative, got {text!r}")
        if element.tag == "size" and any(v <= 0 for v in values):
            error(f"{context(element)} dimensions must be positive, got {text!r}")
        if element.tag in COLOR_TAGS and any(v < 0 or v > 1 for v in values):
            error(f"{context(element)} colour components must be in [0, 1], got {text!r}")

    # Joint limit ordering, when both bounds are present and numeric.
    for limit in (e for e in elements if e.tag == "limit"):
        lower_node, upper_node = limit.find("lower"), limit.find("upper")
        try:
            lower = float((lower_node.text or "").strip()) if lower_node is not None else None
            upper = float((upper_node.text or "").strip()) if upper_node is not None else None
        except ValueError:
            continue  # already reported as a numeric error above
        if (
            lower is not None and upper is not None
            and math.isfinite(lower) and math.isfinite(upper)
            and lower > upper
        ):
            error(f"{context(limit)} lower limit {lower} exceeds upper limit {upper}")

    # File references.
    resolver = ReferenceResolver(path, model_paths, plugin_paths)

    def add_reference(kind: str, value: str, element: ET.Element) -> None:
        value = value.strip()
        if not value:
            error(f"{context(element)} has an empty {kind} reference")
            return
        ctx = context(element)
        if value.startswith(("http://", "https://")):
            report.references.append(Reference(kind, value, "external", None, ctx))
            warn(f"external {kind} reference not checked: {value}")
            return
        if kind == "plugin":
            if SYSTEM_PLUGIN_RE.match(value) and "/" not in value:
                report.references.append(Reference(kind, value, "external", None, ctx))
                return
            resolved = resolver.resolve_plugin(value)
            if resolved is not None:
                report.references.append(
                    Reference(kind, value, "resolved", str(resolved), ctx)
                )
            else:
                report.references.append(
                    Reference(kind, value, "unresolved-plugin", None, ctx)
                )
                message = (
                    f"plugin library not found in search paths: {value} "
                    "(may be built or installed at run time)"
                )
                if strict_references:
                    error(message)
                else:
                    warn(message)
            return

        if value.startswith("model://"):
            resolved = resolver.resolve_model_uri(value)
        else:
            resolved = resolver.resolve_path(value)
        if resolved is not None:
            report.references.append(Reference(kind, value, "resolved", str(resolved), ctx))
        else:
            report.references.append(Reference(kind, value, "missing", None, ctx))
            error(f"missing file reference {value!r} at {ctx}")

    for element in elements:
        if element.tag == "uri":
            add_reference("uri", element.text or "", element)
        elif element.tag == "filename" and (element.text or "").strip():
            # Physics/rendering engine plugin names are system-resolved.
            value = (element.text or "").strip()
            if "/" in value or value.startswith("."):
                add_reference("filename", value, element)
            else:
                report.references.append(
                    Reference("filename", value, "external", None, context(element))
                )
        if element.tag == "plugin" and element.attrib.get("filename"):
            add_reference("plugin", element.attrib["filename"], element)
        for attr in ("uri", "href"):
            if attr in element.attrib:
                add_reference(attr, element.attrib[attr], element)

    return report


def render_text(reports: Sequence[FileReport]) -> str:
    lines: list[str] = []
    for report in reports:
        status = "OK" if report.valid else "INVALID"
        lines.append(f"{status}: {report.path}")
        lines.append(
            f"  sdf version: {report.sdf_version or 'n/a'}  elements: {report.elements}  "
            f"models: {report.models}  links: {report.links}  joints: {report.joints}  "
            f"sensors: {report.sensors}  plugins: {report.plugins}"
        )
        lines.append(
            f"  named elements: {report.named_elements}  "
            f"numeric tokens checked: {report.numeric_tokens_checked}"
        )
        if report.references:
            counts = Counter(ref.status for ref in report.references)
            summary = ", ".join(f"{k}={v}" for k, v in sorted(counts.items()))
            lines.append(f"  references: {len(report.references)} ({summary})")
            for ref in report.references:
                if ref.status == "resolved":
                    lines.append(f"    resolved {ref.kind}: {ref.value} -> {ref.resolved_path}")
                elif ref.status != "external":
                    lines.append(f"    {ref.status} {ref.kind}: {ref.value} at {ref.context}")
        else:
            lines.append("  references: 0")
        for message in report.errors:
            lines.append(f"  ERROR: {message}")
        for message in report.warnings:
            lines.append(f"  warning: {message}")
        lines.append("")

    valid = sum(1 for r in reports if r.valid)
    lines.append(f"Overall: {valid}/{len(reports)} file(s) valid")
    return "\n".join(lines)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Validate Gazebo SDF world files (XML, scoped names, "
        "numeric values, and file references)."
    )
    parser.add_argument(
        "inputs",
        nargs="*",
        help="SDF files, directories containing .sdf files, or globs. "
        "Defaults to ../worlds/pickplace.sdf relative to this script.",
    )
    parser.add_argument(
        "--model-path",
        action="append",
        default=[],
        metavar="DIR",
        help="Additional model search root (repeatable).",
    )
    parser.add_argument(
        "--plugin-path",
        action="append",
        default=[],
        metavar="DIR",
        help="Additional plugin library search directory (repeatable).",
    )
    parser.add_argument(
        "--strict-references",
        action="store_true",
        help="Treat unresolved plugin libraries as errors instead of warnings.",
    )
    parser.add_argument(
        "--strict-warnings",
        action="store_true",
        help="Treat warnings as validation failures.",
    )
    parser.add_argument("--json", action="store_true", help="Emit JSON instead of text.")
    return parser


def main(argv: Optional[Iterable[str]] = None) -> int:
    args = build_parser().parse_args(list(argv) if argv is not None else None)
    paths = discover_inputs(args.inputs)
    if not paths:
        print(
            "error: no SDF files found; pass a file, directory, or glob",
            file=sys.stderr,
        )
        return 2

    reports = [
        validate_file(
            path,
            [Path(p).expanduser() for p in args.model_path],
            [Path(p).expanduser() for p in args.plugin_path],
            args.strict_references,
        )
        for path in paths
    ]

    if args.json:
        payload = {
            "files": [{**asdict(report), "valid": report.valid} for report in reports],
            "overall": {
                "files": len(reports),
                "valid_files": sum(1 for r in reports if r.valid),
                "invalid_files": sum(1 for r in reports if not r.valid),
            },
        }
        print(json.dumps(payload, indent=2))
    else:
        print(render_text(reports))

    deficient = any(not report.valid for report in reports)
    if args.strict_warnings and any(report.warnings for report in reports):
        deficient = True
    return 1 if deficient else 0


if __name__ == "__main__":
    raise SystemExit(main())
