"""Generate models/DeltaFixed/model.sdf + worlds/delta_world.sdf.

Built from Taha's STEP assembly (Delta X 1.STEP), the ground truth:
meshes in models/DeltaFixed/meshes/ are tessellated directly from the
STEP solids by scripts/extract_step_meshes.py (static frame/MainBox/
gearboxes/steppers, 3 Outer Arms with pulleys, 6 OuterArm1 rods,
MovingBase effector). No invented geometry. Anchors measured from the
STEP: delta_kinematics.py. Original ACDC4Robot export
models/Delta/Delta.sdf kept untouched.
"""
import math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from delta_kinematics import (R_BASE, R_EFF, L_UPPER, L_FORE, Z_BASE,
                              ROD_OFFSET, PHIS, EFF_HOME_Z, elbow,
                              inverse_kinematics)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
THETA0 = inverse_kinematics((0.0, 0.0, EFF_HOME_Z))[0]
# Rotate the whole robot 30 deg in world: with an arm exactly at
# azimuth 180 deg, gz-sim reports that motor joint offset by pi and
# the position controller fights the closed loop.
ROT = math.radians(30)


def add(a, b): return [a[i] + b[i] for i in range(3)]
def sub(a, b): return [a[i] - b[i] for i in range(3)]
def scale(a, s): return [x * s for x in a]
def cross(a, b):
    return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]
def norm(a):
    n = math.sqrt(sum(x*x for x in a)); return [x/n for x in a]
def transpose(m): return [[m[j][i] for j in range(3)] for i in range(3)]
def cols(x, y, z): return transpose([x, y, z])

def rpy_from_matrix(r):
    return (math.atan2(r[2][1], r[2][2]),
            math.atan2(-r[2][0], math.hypot(r[0][0], r[1][0])),
            math.atan2(r[1][0], r[0][0]))

def mat_mul(a, b):
    return [[sum(a[i][k]*b[k][j] for k in range(3)) for j in range(3)]
            for i in range(3)]
def rot_z(a):
    return [[math.cos(a), -math.sin(a), 0],
            [math.sin(a), math.cos(a), 0], [0, 0, 1]]
def pose_str(xyz, rpy):
    return " ".join(f"{v:.6f}" for v in (*xyz, *rpy))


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
        <geometry><mesh><uri>model://DeltaFixed/meshes/{mesh}.stl</uri><scale>0.001 0.001 0.001</scale></mesh></geometry>
        <material><ambient>{color}</ambient><diffuse>{color}</diffuse></material>
      </visual>"""

STATIC_COLOR = "0.72 0.74 0.78 1"
ARM_COLOR = "0.85 0.45 0.10 1"
ROD_COLOR = "0.20 0.21 0.24 1"
EFF_COLOR = "0.85 0.45 0.10 1"


def build_model():
    links, joints, plugins = [], [], []
    # Static frame: mesh already in world coords (mm, axis at origin).
    links.append(link("base_link", "0 0 0 0 0 0", 5.0, 0.05,
                      [mesh_visual("static_mesh", "static",
                                   pose_str([0,0,0], (0, 0, ROT)),
                                   STATIC_COLOR)]))
    joints.append("""    <joint name="base_fixed" type="fixed">
      <parent>world</parent><child>base_link</child>
    </joint>""")

    for i, phi0 in enumerate(PHIS, 1):
        phi = phi0 + ROT
        u = [math.cos(phi), math.sin(phi), 0.0]
        tang = [-math.sin(phi), math.cos(phi), 0.0]
        pivot = add(scale(u, R_BASE), [0, 0, Z_BASE])
        X = norm(add(scale(u, math.cos(THETA0)), [0, 0, -math.sin(THETA0)]))
        R_link = cols(X, tang, cross(X, tang))
        # mesh verts are world-aligned relative to pivot; undo link frame
        arm_visual = pose_str([0, 0, 0], rpy_from_matrix(
            mat_mul(transpose(R_link), rot_z(ROT))))
        links.append(link(
            f"upperarm_{i}", pose_str(pivot, rpy_from_matrix(R_link)),
            0.20, 0.0004,
            [mesh_visual("arm_mesh", f"arm_{i}", arm_visual, ARM_COLOR)]))
        joints.append(f"""    <joint name="motor_{i}" type="revolute">
      <parent>base_link</parent><child>upperarm_{i}</child>
      <axis><xyz>0 1 0</xyz><limit><lower>-0.45</lower><upper>0.85</upper><effort>200</effort><velocity>3.0</velocity></limit>
      <dynamics><damping>0.75</damping><friction>0.1</friction></dynamics></axis>
    </joint>""")
        plugins.append(f"""    <plugin filename="gz-sim-joint-position-controller-system" name="gz::sim::systems::JointPositionController">
      <joint_name>motor_{i}</joint_name>
      <topic>/delta/motor_{i}/cmd_pos</topic>
      <p_gain>500</p_gain><i_gain>0</i_gain><d_gain>35</d_gain>
      <cmd_max>150</cmd_max><cmd_min>-150</cmd_min>
    </plugin>""")

        tip = elbow(THETA0, phi)
        for j, sgn in enumerate((-1, 1), 1):
            top = add(tip, scale(tang, sgn * ROD_OFFSET))
            bot = add(add(scale(u, R_EFF), scale(tang, sgn * ROD_OFFSET)),
                      [0, 0, EFF_HOME_Z])
            Xr = norm(sub(bot, top))
            R_rod = cols(Xr, tang, cross(Xr, tang))
            rod = f"forearm_{i}_{j}"
            rod_visual = pose_str([0, 0, 0], rpy_from_matrix(
                mat_mul(transpose(R_rod), rot_z(ROT))))
            links.append(link(
                rod, pose_str(top, rpy_from_matrix(R_rod)),
                0.05, 0.0004,
                [mesh_visual("rod_mesh", f"rod_{i}_{j}", rod_visual,
                             ROD_COLOR)]))
            joints.append(f"""    <joint name="elbow_universal_{i}_{j}" type="universal">
      <parent>upperarm_{i}</parent><child>{rod}</child>
      <axis><xyz>0 1 0</xyz><dynamics><damping>0.02</damping><friction>0.004</friction></dynamics></axis><axis2><xyz>0 0 1</xyz><dynamics><damping>0.02</damping><friction>0.004</friction></dynamics></axis2>
    </joint>""")
            anchor = add(scale(u, R_EFF), scale(tang, sgn * ROD_OFFSET))
            joints.append(f"""    <joint name="effector_universal_{i}_{j}" type="universal">
      <parent>{rod}</parent><child>end_effector</child>
      <pose>{anchor[0]:.6f} {anchor[1]:.6f} 0 0 0 0</pose>
      <axis><xyz>0 1 0</xyz><dynamics><damping>0.02</damping><friction>0.004</friction></dynamics></axis><axis2><xyz>0 0 1</xyz><dynamics><damping>0.02</damping><friction>0.004</friction></dynamics></axis2>
    </joint>""")

    links.append(link("end_effector", f"0 0 {EFF_HOME_Z:.6f} 0 0 0",
                      0.30, 0.0006,
                      [mesh_visual("effector_mesh", "effector",
                                   pose_str([0,0,0], (0, 0, ROT)),
                                   EFF_COLOR)]))

    return f"""<?xml version="1.0"?>
<!-- Delta robot from Taha's STEP assembly (Delta X 1.STEP): meshes
     tessellated from the STEP solids, anchors measured from the STEP.
     See scripts/extract_step_meshes.py + scripts/delta_kinematics.py. -->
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
      <!-- Closed-loop delta: 12 universal joints over-constrain the
           parallelogram pairs. Default SOR 1.3 (over-relaxation)
           makes the redundant constraints fight and buzz; SOR 1.0,
           more iterations and softer ERP settle it. -->
      <bullet>
        <solver>
          <type>sequential_impulse</type>
          <iters>200</iters>
          <sor>1.0</sor>
        </solver>
        <constraints>
          <cfm>0.0001</cfm>
          <erp>0.2</erp>
          <contact_surface_layer>0.001</contact_surface_layer>
          <split_impulse>true</split_impulse>
          <split_impulse_penetration_threshold>-0.01</split_impulse_penetration_threshold>
        </constraints>
      </bullet>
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
      <pose>0 0 -0.02 0 0 0</pose>
      <link name="link">
        <collision name="collision"><geometry><plane><normal>0 0 1</normal><size>4 4</size></plane></geometry></collision>
        <visual name="visual"><geometry><plane><normal>0 0 1</normal><size>4 4</size></plane></geometry>
          <material><ambient>0.45 0.48 0.52 1</ambient><diffuse>0.45 0.48 0.52 1</diffuse></material></visual>
      </link>
    </model>
    <include><uri>model://DeltaFixed</uri></include>
    <model name="camera_rig">
      <static>true</static>
      <pose>0.76 -0.20 0.44 0 0.30 2.880</pose>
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
  <version>3.0.0</version>
  <sdf version="1.10">model.sdf</sdf>
  <author><name>Dash — Squad 1 Leader</name></author>
  <description>Delta robot built from the STEP assembly (Delta X 1.STEP): meshes tessellated from STEP solids (static frame/MainBox/gearboxes/steppers, Outer Arms, OuterArm1 rods, MovingBase), anchors measured from the STEP, 3 actuated revolute joints, 6 universal-jointed forearm rods.</description>
</model>
""")
    with open(os.path.join(ROOT, "worlds/delta_world.sdf"), "w") as fh:
        fh.write(build_world())
    print("wrote models/DeltaFixed/model.sdf, model.config, worlds/delta_world.sdf")
    print("home theta deg:", round(math.degrees(THETA0), 2))
