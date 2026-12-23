#!/usr/bin/env python3
"""Re-tessellate Taha's STEP fine + smooth normals -> OBJ (local only).

Old meshes: 4 mm deflection, 0.9 rad angular, binary STL (flat shading)
-> visible facets ("high poly" look). New: 0.6 mm / 0.25 rad, OBJ with
angle-weighted smooth vertex normals, crease split at 45 deg so sharp
CAD edges stay sharp while curved surfaces shade smooth.

Output: models/DeltaFixed/meshes/*.obj (same link grouping/origins as
delta-robotic-arm/scripts/extract_step_meshes.py; PR #1 untouched).
Usage: delta-robotic-arm/.venv/bin/python scripts/extract_smooth_meshes.py \
           ../../cad/Delta_X_1_-_v2.STEP (repo cad/ folder)
"""
import math, os, sys, time
import numpy as np
from OCP.STEPCAFControl import STEPCAFControl_Reader
from OCP.TDocStd import TDocStd_Document
from OCP.TCollection import TCollection_ExtendedString
from OCP.XCAFDoc import XCAFDoc_DocumentTool
from OCP.collections import Sequence_TDF_Label
from OCP.TDataStd import TDataStd_Name
from OCP.TDF import TDF_Label
from OCP.TopAbs import TopAbs_FACE
from OCP.TopExp import TopExp_Explorer
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRep import BRep_Tool
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS

# Per-component tessellation (was uniform 4.0 mm / 0.9 rad STL).
# Uniform 0.6/0.25 gave 1.19M tris: helical springs + pulley teeth +
# 100+ bolts explode. Fine where the eye goes, coarse on hardware.
FINE = (0.6, 0.25)
MEDIUM = (1.2, 0.4)
COARSE = (2.5, 0.7)
FINE_NAMES = {'MainBox V2', 'MainBoxLid V2', 'GearboxBody V2',
              'GearboxLid V2', 'Outer Arm', 'MovingBase',
              'Frame connector'}  # profiles/steppers/rods: MEDIUM
COARSE_HINTS = ('Spring', 'bolt', 'Nut', 'Washer', 'ring')


def params_for(name):
    if name in FINE_NAMES:
        return FINE
    if any(h in name for h in COARSE_HINTS):
        return COARSE
    return MEDIUM
CREASE = math.cos(math.radians(45))  # smooth below 45 deg between faces
AXIS_X, AXIS_Z, ZOFF = 154.0, 138.5, 300.0
ARMS = [-60.0, 60.0, 180.0]
PIVOT_R, PIVOT_Z = 75.0, 58.0 + ZOFF
TIP_R, TIP_Z = 203.4, 38.0 + ZOFF
EFF_Z = -229.7 + ZOFF
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "models/DeltaFixed/meshes")


def load_components(path):
    doc = TDocStd_Document(TCollection_ExtendedString("step"))
    r = STEPCAFControl_Reader(); r.SetNameMode(True)
    assert r.ReadFile(path), f"cannot read {path}"
    r.Transfer(doc)
    st = XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())
    roots = Sequence_TDF_Label(); st.GetFreeShapes(roots)
    root = roots.Value(1)

    def name_of(label):
        n = TDataStd_Name()
        return n.Get().ToExtString() if label.FindAttribute(
            TDataStd_Name.GetID_s(), n) else "?"

    def tris_of(shape):
        tris = []
        fx = TopExp_Explorer(shape, TopAbs_FACE)
        while fx.More():
            face = TopoDS.Face(fx.Current())
            loc = TopLoc_Location()
            tri = BRep_Tool.Triangulation_s(face, loc)
            if tri is not None:
                trsf = loc.Transformation()
                pts = np.array([[p.X(), p.Y(), p.Z()] for p in
                                (tri.Node(i).Transformed(trsf)
                                 for i in range(1, tri.NbNodes() + 1))])
                idx = np.array([tri.Triangle(i).Get()
                                for i in range(1, tri.NbTriangles() + 1)]) - 1
                tris.append(pts[idx])
            fx.Next()
        return np.concatenate(tris) if tris else np.zeros((0, 3, 3))

    comps = Sequence_TDF_Label()
    assert st.GetComponents_s(root, comps)
    out = []
    for i in range(1, comps.Length() + 1):
        lab = comps.Value(i)
        rl = TDF_Label(); st.GetReferredShape_s(lab, rl)
        nm = name_of(rl)
        dfl, ang = params_for(nm)
        shape = st.GetShape_s(lab)
        BRepMesh_IncrementalMesh(shape, dfl, False, ang, True)
        out.append((nm, tris_of(shape)))
    return out


def gz(t):
    v = t.astype(np.float64)
    out = np.empty_like(v)
    out[..., 0] = v[..., 0] - AXIS_X
    out[..., 1] = -(v[..., 2] - AXIS_Z)
    out[..., 2] = v[..., 1] + ZOFF
    return out


def arm_index(t):
    c = t.reshape(-1, 3).mean(0)
    a = math.degrees(math.atan2(-(c[2] - AXIS_Z), c[0] - AXIS_X))
    return min(range(3), key=lambda i: abs((a - ARMS[i] + 180) % 360 - 180))


def origins():
    o = {'static': np.zeros(3), 'effector': np.array([0, 0, EFF_Z])}
    for i, phi_deg in enumerate(ARMS):
        phi = math.radians(phi_deg)
        u = np.array([math.cos(phi), math.sin(phi), 0])
        tg = np.array([-u[1], u[0], 0])
        o[f'arm_{i+1}'] = u * PIVOT_R + np.array([0, 0, PIVOT_Z])
        for j, sgn in enumerate((-1, 1)):
            o[f'rod_{i+1}_{j+1}'] = u * TIP_R + tg * (sgn * 28.6) \
                + np.array([0, 0, TIP_Z])
    return o


def write_obj_smooth(path, tris_mm):
    """Weld verts, split by crease angle, angle-weighted smooth normals."""
    T = tris_mm.astype(np.float64)
    flat = T.reshape(-1, 3)
    # weld by 1e-3 mm quantization
    keys = np.round(flat * 1000).astype(np.int64)
    uniq, inv = np.unique(keys, axis=0, return_inverse=True)
    verts = np.zeros((len(uniq), 3))
    np.add.at(verts, inv, flat)
    verts /= np.bincount(inv)[:, None]
    faces = inv.reshape(-1, 3)
    # drop degenerate
    n = np.cross(verts[faces[:, 1]] - verts[faces[:, 0]],
                 verts[faces[:, 2]] - verts[faces[:, 0]])
    area2 = np.linalg.norm(n, axis=1)
    keep = area2 > 1e-9
    faces, n, area2 = faces[keep], n[keep], area2[keep]
    fn = n / area2[:, None]
    # corner angles for weighting
    def corner(a, b, c):
        u = verts[b] - verts[a]; v = verts[c] - verts[a]
        u /= np.linalg.norm(u, axis=1, keepdims=True)
        v /= np.linalg.norm(v, axis=1, keepdims=True)
        return np.arccos(np.clip(np.einsum('ij,ij->i', u, v), -1, 1))
    ang = np.stack([corner(faces[:, 0], faces[:, 1], faces[:, 2]),
                    corner(faces[:, 1], faces[:, 2], faces[:, 0]),
                    corner(faces[:, 2], faces[:, 0], faces[:, 1])], axis=1)
    # per-vertex smoothing groups (greedy by face-normal similarity)
    order = np.argsort(faces.ravel(), kind='stable')
    vf = faces.ravel()[order]           # vertex id per corner, sorted
    cf = np.repeat(np.arange(len(faces)), 3)[order]   # face per corner
    cc = np.tile(np.arange(3), len(faces))[order]     # corner slot
    bounds = np.searchsorted(vf, np.arange(len(verts) + 1))
    corner_normal = np.zeros((len(faces), 3, 3))
    out_v, out_n, out_f = [], [], np.zeros_like(faces)
    for vi in range(len(verts)):
        cs = slice(bounds[vi], bounds[vi + 1])
        fids, slots = cf[cs], cc[cs]
        if len(fids) == 0:
            continue
        groups = []  # [rep_normal, weighted_sum, [(face, slot)]]
        for f, s in zip(fids, slots):
            for g in groups:
                if fn[f] @ g[0] > CREASE:
                    g[1] += fn[f] * ang[f, s]
                    g[2].append((f, s))
                    break
            else:
                groups.append([fn[f].copy(), fn[f] * ang[f, s], [(f, s)]])
        for _, wsum, members in groups:
            ln = np.linalg.norm(wsum)
            nrm = wsum / ln if ln > 0 else np.array([0, 0, 1.0])
            idx = len(out_v)
            out_v.append(verts[vi]); out_n.append(nrm)
            for f, s in members:
                out_f[f, s] = idx
    out_v = np.array(out_v); out_n = np.array(out_n)
    with open(path, 'w') as fh:
        fh.write("# Delta Robot link mesh, STEP per-component tessellation "
                 "(fine 0.6mm/0.25rad), smooth normals crease 45deg\n")
        fh.write("\n".join(f"v {x:.4f} {y:.4f} {z:.4f}" for x, y, z in out_v))
        fh.write("\n")
        fh.write("\n".join(f"vn {x:.5f} {y:.5f} {z:.5f}" for x, y, z in out_n))
        fh.write("\n")
        fh.write("\n".join(
            f"f {a+1}//{a+1} {b+1}//{b+1} {c+1}//{c+1}"
            for a, b, c in out_f))
        fh.write("\n")
    return len(out_f), len(out_v)


def main():
    t0 = time.time()
    comps = load_components(sys.argv[1])
    org = origins()
    groups = {k: [] for k in org}
    for nm, t in comps:
        if nm in ('Outer Arm', 'GT2_60T_8'):
            groups[f'arm_{arm_index(t)+1}'].append(t)
        elif nm == 'ArmSpring':
            if t.reshape(-1, 3)[:, 1].mean() > 0:
                groups[f'arm_{arm_index(t)+1}'].append(t)
            else:
                groups['effector'].append(t)
        elif nm == 'OuterArm1':
            i = arm_index(t)
            phi = math.radians(ARMS[i])
            tg = np.array([-math.sin(phi), math.cos(phi), 0])
            j = 1 if gz(t).reshape(-1, 3).mean(0) @ tg > 0 else 0
            groups[f'rod_{i+1}_{j+1}'].append(t)
        elif nm == 'MovingBase':
            groups['effector'].append(t)
        else:
            groups['static'].append(t)
    os.makedirs(OUT, exist_ok=True)
    total = 0
    for k, lst in groups.items():
        T = np.concatenate([gz(t) for t in lst]) - org[k]
        nf, nv = write_obj_smooth(os.path.join(OUT, k + '.obj'), T)
        total += nf
        print(k, len(lst), 'parts', nf, 'tris', nv, 'verts', flush=True)
    print(f"TOTAL {total} tris, {time.time()-t0:.1f}s, "
          f"fine={FINE} medium={MEDIUM} coarse={COARSE}")


if __name__ == '__main__':
    main()
