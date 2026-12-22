"""Generate models/DeltaFixed/model.sdf + worlds/delta_world.sdf.

Faithful rebuild from Taha's own design, NOT an invented robot:
* STL vertices are in CAD assembly coordinates (mm). Upperarm /
  Upperarm-2 / Upperarm-3 / EndEffector placed exactly where CAD puts
  them (relative to centre (-7,-9,613) mm); the one arm CAD leaves
  raised (Upperarm-2, tip z=640 vs 593 mm) is rotated about its motor
  axis down to match the other two -> 3-fold symmetry.
* No invented motor boxes, no invented base disc. base_link is an
  invisible frame carrying only his three Shaft meshes at their
  exported poses, fixed to the world.
* Six Forearm rods (his mesh) in parallelogram pairs, universal joints
  both ends, upper-arm tip anchors -> effector ball anchors; DummyLink
  balls at rod ends. Geometry measured: delta_kinematics.py.
Original export models/Delta/Delta.sdf kept untouched.
"""
import math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from delta_kinematics import (R_BASE, R_EFF, L_UPPER, L_FORE, Z_BASE,
                              ROD_OFFSET, PHIS, EFF_HOME_Z, elbow,
                              inverse_kinematics)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
THETA0 = inverse_kinematics((0.0, 0.0, EFF_HOME_Z))[0]
CAD_C = (-0.007, -0.009, 0.613)
ARM_MESHES = ["Upperarm", "Upperarm-2", "Upperarm-3"]
SHAFT_POSES = [
    (0.031137712925060547, 0.07513615880440122, 0.6131802144262175,
     3.141592653589776, 0.15542841961040715, 0.5235987755982997),
    (0.04662745596015331, -0.08319104497595362, 0.6131802144262212,
     3.1415926535897856, 0.15542841961036513, -1.5707963267948892),
    (-0.09823279614133712, -0.017441954052258204, 0.6131802144262206,
     -3.1415926535897687, 0.1554284196103946, 2.617993877991504),
]
FORE_CENTROID = (-168.45, 50.94, 438.63)
FORE_PCA = [(0.183, -0.106, -0.977), (0.845, -0.491, 0.211),
            (-0.502, -0.865, -0.001)]


def sub(a, b): return [a[i] - b[i] for i in range(3)]
def add(a, b): return [a[i] + b[i] for i in range(3)]
def scale(a, s): return [x * s for x in a]
def cross(a, b):
    return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
def norm(a):
    n = math.sqrt(sum(x*x for x in a)); return [x/n for x in a]
def transpose(m): return [[m[j][i] for j in range(3)] for i in range(3)]
def mat_mul(a, b):
    return [[sum(a[i][k]*b[k][j] for k in range(3)) for j in range(3)]
            for i in range(3)]
def mat_vec(m, v): return [sum(m[i][j]*v[j] for j in range(3)) for i in range(3)]
def cols(x, y, z): return transpose([x, y, z])

def rpy_from_matrix(r):
    return (math.atan2(r[2][1], r[2][2]),
            math.atan2(-r[2][0], math.hypot(r[0][0], r[1][0])),
            math.atan2(r[1][0], r[0][0]))

def pose_str(xyz, rpy):
    return " ".join(f"{v:.6f}" for v in (*xyz, *rpy))

def rot_axis(axis, ang):
    x, y, z = norm(axis); c, s = math.cos(ang), math.sin(ang); C = 1 - c
    return [[c+x*x*C, x*y*C-z*s, x*z*C+y*s],
            [y*x*C+z*s, c+y*y*C, y*z*C-x*s],
            [z*x*C-y*s, z*y*C+x*s, c+z*z*C]]

def visual_from_affine(A, b, link_origin, R_link):
    Rv = mat_mul(transpose(R_link), A)
    t = mat_vec(transpose(R_link), sub(b, link_origin))
    return pose_str(t, rpy_from_matrix(Rv))

I3 = [[1,0,0],[0,1,0],[0,0,1]]


def link(name, pose, mass, ixx, visuals, collision=""):
    vis = "\n".join(visuals)
    return f"""    <link name="{name}">
      <pose>{pose}</pose>
      <inertial><mass>{mass}</mass><inertia><ixx>{ixx}</ixx><iyy>{ixx}</iyy><izz>{ixx}</izz><ixy>0</ixy><ixz>0</ixz><iyz>0</iyz></inertia></inertial>
{vis}{collision}
    </link>"""

def mesh_visual(name, mesh, pose, color):
    return f"""      <visual name="{name}">
        <pose>{pose}</pose>
        <geometry><mesh><uri>model://Delta/meshes/{mesh}.stl</uri><scale>0.001 0.001 0.001</scale></mesh></geometry>
        <material><ambient>{color}</ambient><diffuse>{color}</diffuse></material>
      </visual>"""

ARM_COLOR = "0.62 0.66 0.72 1"
ROD_COLOR = "0.25 0.26 0.29 1"
EFF_COLOR = "0.90 0.45 0.05 1"
STEEL = "0.55 0.58 0.62 1"


def build_model():
    links, joints, plugins = [], [], []
    base_vis = []
    for i, sp in enumerate(SHAFT_POSES, 1):
        base_vis.append(mesh_visual(f"shaft_{i}", "Shaft",
                                    pose_str(sub(sp[:3], CAD_C), sp[3:]), STEEL))
    links.append(link("base_link", f"0 0 {Z_BASE:.6f} 0 0 0", 2.0, 0.01, base_vis))
    joints.append("""    <joint name="base_fixed" type="fixed">
      <parent>world</parent><child>base_link</child>
    </joint>""")

    pca = [norm(list(a)) for a in FORE_PCA]
    if sum(cross(pca[0], pca[1])[i] * pca[2][i] for i in range(3)) < 0:
        pca[2] = scale(pca[2], -1)
    Rv = transpose(cols(*pca))
    cent = [c * 0.001 for c in FORE_CENTROID]
    fore_visual = pose_str(scale(mat_vec(Rv, cent), -1), rpy_from_matrix(Rv))
    ball = lambda x: f"{x:.6f} 0 0 0 0 0"

    for i, phi in enumerate(PHIS, 1):
        u = [math.cos(phi), math.sin(phi), 0.0]
        tang = [-math.sin(phi), math.cos(phi), 0.0]
        M = scale(u, R_BASE)
        X = norm(add(scale(u, math.cos(THETA0)), [0, 0, -math.sin(THETA0)]))
        R_link = cols(X, tang, cross(X, tang))
        if i == 2:
            alpha = math.radians(11.0) + THETA0
            tip_cad = sub([0.168, 0.092, 0.640], CAD_C)
            for sgn in (1, -1):
                A = rot_axis(tang, sgn * alpha)
                if add(M, mat_vec(A, sub(tip_cad, M)))[2] < -0.015:
                    break
            b = sub(M, mat_vec(A, add(CAD_C, M)))
        else:
            A, b = I3, scale(CAD_C, -1)
        arm_visual = visual_from_affine(A, b, M, R_link)
        links.append(link(
            f"upperarm_{i}",
            pose_str(add(M, [0, 0, Z_BASE]), rpy_from_matrix(R_link)),
            0.20, 0.0004,
            [mesh_visual("upperarm_mesh", ARM_MESHES[i-1], arm_visual, ARM_COLOR)],
            collision=f'\n      <collision name="upper_collision"><pose>{L_UPPER/2:.6f} 0 0 0 1.5708 0</pose><geometry><cylinder><radius>0.015</radius><length>{L_UPPER}</length></cylinder></geometry></collision>'))
        joints.append(f"""    <joint name="motor_{i}" type="revolute">
      <parent>base_link</parent><child>upperarm_{i}</child>
      <axis><xyz>0 1 0</xyz><limit><lower>-0.45</lower><upper>0.85</upper><effort>200</effort><velocity>3.0</velocity></limit>
      <dynamics><damping>0.5</damping><friction>0.05</friction></dynamics></axis>
    </joint>""")
        plugins.append(f"""    <plugin filename="gz-sim-joint-position-controller-system" name="gz::sim::systems::JointPositionController">
      <joint_name>motor_{i}</joint_name>
      <topic>/delta/motor_{i}/cmd_pos</topic>
      <p_gain>300</p_gain><i_gain>0</i_gain><d_gain>25</d_gain>
      <cmd_max>150</cmd_max><cmd_min>-150</cmd_min>
    </plugin>""")

        tip = sub(elbow(THETA0, phi), [0, 0, Z_BASE])
        for j, sgn in enumerate((-1, 1), 1):
            top = add(tip, scale(tang, sgn * ROD_OFFSET))
            bot = add(scale(u, R_EFF), scale(tang, sgn * ROD_OFFSET))
            bot[2] = EFF_HOME_Z - Z_BASE
            mid = scale(add(top, bot), 0.5)
            Xr = norm(sub(bot, top))
            R_rod = cols(Xr, tang, cross(Xr, tang))
            rod = f"forearm_{i}_{j}"
            links.append(link(
                rod, pose_str(add(mid, [0, 0, Z_BASE]), rpy_from_matrix(R_rod)),
                0.05, 0.0004,
                [mesh_visual("forearm_mesh", "Forearm", fore_visual, ROD_COLOR),
                 mesh_visual("ball_top", "DummyLink", ball(-L_FORE/2), STEEL),
                 mesh_visual("ball_bottom", "DummyLink", ball(L_FORE/2), STEEL)],
                collision=f'\n      <collision name="rod_collision"><pose>0 0 0 0 1.5708 0</pose><geometry><cylinder><radius>0.006</radius><length>{L_FORE}</length></cylinder></geometry></collision>'))
            joints.append(f"""    <joint name="elbow_universal_{i}_{j}" type="universal">
      <parent>upperarm_{i}</parent><child>{rod}</child>
      <pose>{-L_FORE/2:.6f} 0 0 0 0 0</pose>
      <axis><xyz>0 1 0</xyz></axis><axis2><xyz>0 0 1</xyz></axis2>
    </joint>""")
            anchor = add(scale(u, R_EFF), scale(tang, sgn * ROD_OFFSET))
            joints.append(f"""    <joint name="effector_universal_{i}_{j}" type="universal">
      <parent>{rod}</parent><child>end_effector</child>
      <pose>{anchor[0]:.6f} {anchor[1]:.6f} 0 0 0 0</pose>
      <axis><xyz>0 1 0</xyz></axis><axis2><xyz>0 0 1</xyz></axis2>
    </joint>""")

    E = [0, 0, EFF_HOME_Z - Z_BASE]
    eff_visual = visual_from_affine(I3, scale(CAD_C, -1), E, I3)
    links.append(link("end_effector", f"0 0 {EFF_HOME_Z:.6f} 0 0 0",
                      0.30, 0.0006,
                      [mesh_visual("effector_mesh", "EndEffector",
                                   eff_visual, EFF_COLOR)],
                      collision='\n      <collision name="effector_collision"><geometry><cylinder><radius>0.05</radius><length>0.02</length></cylinder></geometry></collision>'))

    return f"""<?xml version="1.0"?>
<!-- Faithful delta model from Taha's CAD/STLs. Original export untouched
     at models/Delta/Delta.sdf. See scripts/generate_model.py. -->
<sdf version="1.10">
  <model name="DeltaFixed">
    <self_collide>false</self_collide>
{chr(10).join(links)}
{chr(10).join(joints)}
{chr(10).join(plugins)}
    <plugin filename="gz-sim-pose-publisher-system" name="gz::sim::systems::PosePublisher">
      <publish_link_pose>true</publish_link_pose>
      <publish_model_pose>true</publish_model_pose>
    </plugin>
    <plugin filename="gz-sim-joint-state-publisher-system" name="gz::sim::systems::JointStatePublisher">
      <joint_name>motor_1</joint_name><joint_name>motor_2</joint_name><joint_name>motor_3</joint_name>
    </plugin>
  </model>
</sdf>
"""


def build_world():
    return """<?xml version="1.0"?>
<sdf version="1.10">
  <world name="delta_world">
    <physics name="default" type="bullet">
      <max_step_size>0.001</max_step_size>
      <real_time_factor>1.0</real_time_factor>
    </physics>
    <plugin filename="gz-sim-physics-system" name="gz::sim::systems::Physics">
      <engine><filename>gz-physics-bullet-plugin</filename></engine>
    </plugin>
    <plugin filename="gz-sim-user-commands-system" name="gz::sim::systems::UserCommands"/>
    <plugin filename="gz-sim-scene-broadcaster-system" name="gz::sim::systems::SceneBroadcaster"/>
    <plugin filename="gz-sim-sensors-system" name="gz::sim::systems::Sensors">
      <render_engine>ogre2</render_engine>
    </plugin>
    <scene>
      <ambient>0.65 0.65 0.68 1</ambient>
      <background>0.80 0.84 0.89 1</background>
      <shadows>true</shadows>
    </scene>
    <light name="sun" type="directional">
      <pose>0.5 -0.5 1.5 0 0.6 0</pose>
      <diffuse>1 1 1 1</diffuse><specular>0.3 0.3 0.3 1</specular>
      <cast_shadows>true</cast_shadows>
    </light>
    <model name="ground_plane">
      <static>true</static>
      <link name="link">
        <collision name="collision"><geometry><plane><normal>0 0 1</normal><size>4 4</size></plane></geometry></collision>
        <visual name="visual"><geometry><plane><normal>0 0 1</normal><size>4 4</size></plane></geometry>
          <material><ambient>0.45 0.48 0.52 1</ambient><diffuse>0.45 0.48 0.52 1</diffuse></material></visual>
      </link>
    </model>
    <include><uri>model://DeltaFixed</uri></include>
    <model name="camera_rig">
      <static>true</static>
      <pose>0.55 -0.55 0.60 0 0.28 2.356</pose>
      <link name="camera_link">
        <sensor name="delta_camera" type="camera">
          <topic>/delta/camera</topic>
          <update_rate>30</update_rate>
          <camera>
            <horizontal_fov>0.85</horizontal_fov>
            <image><width>960</width><height>720</height></image>
            <clip><near>0.05</near><far>10</far></clip>
          </camera>
        </sensor>
      </link>
    </model>
  </world>
</sdf>
"""


if __name__ == "__main__":
    os.makedirs(os.path.join(ROOT, "models/DeltaFixed"), exist_ok=True)
    os.makedirs(os.path.join(ROOT, "worlds"), exist_ok=True)
    with open(os.path.join(ROOT, "models/DeltaFixed/model.sdf"), "w") as fh:
        fh.write(build_model())
    with open(os.path.join(ROOT, "models/DeltaFixed/model.config"), "w") as fh:
        fh.write("""<?xml version="1.0"?>
<model>
  <name>DeltaFixed</name>
  <version>2.0.0</version>
  <sdf version="1.10">model.sdf</sdf>
  <author><name>Dash — Squad 1 Leader</name></author>
  <description>Faithful delta robot from the original CAD/STLs: invisible base frame with his shafts, 3 actuated revolute joints, 6 universal-jointed forearm rods, original meshes at CAD positions.</description>
</model>
""")
    with open(os.path.join(ROOT, "worlds/delta_world.sdf"), "w") as fh:
        fh.write(build_world())
    print("wrote models/DeltaFixed/model.sdf, model.config, worlds/delta_world.sdf")
