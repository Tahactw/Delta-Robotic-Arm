"""Extract per-link meshes from Taha's STEP assembly (Delta X 1.STEP).

The STEP file is the ground truth (SolidWorks 2020, AP214, Y-up, mm,
195 components / 303 solids). It is NOT committed to git; pass its path:

    pip install cadquery-ocp numpy
    python3 scripts/extract_step_meshes.py /path/to/Delta_X_1.STEP

Classification by component name:
  static    everything else (MainBox, lid, frame connectors, 2020
            profiles, gearboxes, steppers, belts, bolts, ...)
  arm_i     Outer Arm + GT2_60T_8 pulley + top ArmSpring
  rod_i_j   OuterArm1 (the six forearm rods)
  effector  MovingBase + three bottom ArmSprings

Meshes are tessellated from the STEP solids (4 mm deflection), converted
to Gazebo axes (x, -z, y), centred on the delta axis (STEP x=154,
z=138.5) with z offset +300 mm, and written relative to each link
origin (mm, scaled 0.001 in the SDF). Measured anchors are in
delta_kinematics.py.
"""
import math, os, struct, sys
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

AXIS_X, AXIS_Z, ZOFF = 154.0, 138.5, 300.0
ARMS = [-60.0, 60.0, 180.0]          # Gazebo azimuths (deg)
PIVOT_R, PIVOT_Z = 75.0, 58.0 + ZOFF
TIP_R, TIP_Z = 203.4, 38.0 + ZOFF
EFF_Z = -229.7 + ZOFF
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "models/DeltaFixed/meshes")


def load_components(path):
    doc = TDocStd_Document(TCollection_ExtendedString("step"))
    r = STEPCAFControl_Reader(); r.SetNameMode(True)
    assert r.ReadFile(path), f"cannot read {path}"
    r.Transfer(doc)
    st = XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())
    roots = Sequence_TDF_Label(); st.GetFreeShapes(roots)
    root = roots.Value(1)
    BRepMesh_IncrementalMesh(st.GetShape_s(root), 4.0, False, 0.9, True)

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
        out.append((name_of(rl), tris_of(st.GetShape_s(lab))))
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


def write_stl(path, tris_mm):
    T = tris_mm.astype(np.float32)
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    ln = np.linalg.norm(n, axis=1); ln[ln == 0] = 1
    rec = np.zeros(len(T), dtype=[('n', '<f4', (3,)), ('v', '<f4', (3, 3)),
                                  ('a', '<u2')])
    rec['n'] = (n / ln[:, None]).astype(np.float32); rec['v'] = T
    with open(path, 'wb') as f:
        f.write(b'\0' * 80); f.write(struct.pack('<I', len(T)))
        f.write(rec.tobytes())


def main():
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
    for k, lst in groups.items():
        T = np.concatenate([gz(t) for t in lst]) - org[k]
        write_stl(os.path.join(OUT, k + '.stl'), T)
        print(k, len(lst), 'parts', len(T), 'tris')


if __name__ == '__main__':
    main()
