"""Generate models/DeltaFixed/model.sdf + worlds/delta_world.sdf.

Fixes vs the ACDC4Robot export in models/Delta/Delta.sdf:
unique link names, a base_link fixed to the world tying the three motor
shafts, three actuated revolute joints at 120 deg, six forearm rods on
universal joints (parallelogram pairs), end effector constrained by the
closed loop. Original STL meshes are reused as visuals, re-centred and
re-oriented from their measured PCA axes (see delta_kinematics.py).
"""
import math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from delta_kinematics import R_BASE, R_EFF, L_UPPER, L_FORE, Z_BASE, ROD_OFFSET, PHIS, elbow, effector_home_z

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Measured mesh data (mm): centroid + PCA axes (unit vectors, mesh frame)
MESH = {
    "Upperarm": dict(centroid=(-153.72, 76.26, 598.25),
                     pca=[(0.854, -0.497, 0.155), (0.503, 0.864, -0.001), (0.133, -0.079, -0.988)]),
    "Forearm": dict(centroid=(-168.45, 50.94, 438.63),
                    pca=[(0.183, -0.106, -0.977), (0.845, -0.491, 0.211), (0.502, 0.865, 0.001)]),
    "EndEffector": dict(centroid=(-7.20, -9.15, 322.42), pca=None),
    "Shaft": dict(centroid=(-0.25, 59.0, 1.19), pca=None),
    "DummyLink": dict(centroid=(-0.24, 0.01, 0.02), pca=None),
}

def mat_vec(m, v): return [sum(m[i][j] * v[j] for j in range(3)) for i in range(3)]
def transpose(m): return [[m[j][i] for j in range(3)] for i in range(3)]
def mat_mul(a, b): return [[sum(a[i][k] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]

def rpy_from_matrix(r):
    pitch = math.atan2(-r[2][0], math.hypot(r[0][0], r[1][0]))
    roll = math.atan2(r[2][1], r[2][2])
    yaw = math.atan2(r[1][0], r[0][0])
    return roll, pitch, yaw

def visual_pose(mesh, targets, offset=(0, 0, 0)):
    """Pose (xyz rpy) placing mesh centroid at offset, PCA axes -> targets."""
    info = MESH[mesh]
    c = [x * 0.001 for x in info["centroid"]]
    if info["pca"] is None:
        r = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    else:
        p = transpose(info["pca"])          # columns = PCA axes
        t = transpose(targets)              # columns = target dirs
        r = mat_mul(t, transpose(p))
    rc = mat_vec(r, c)
    xyz = [offset[i] - rc[i] for i in range(3)]
    rpy = rpy_from_matrix(r)
    return " ".join(f"{v:.6f}" for v in (*xyz, *rpy))

def f(v): return f"{v:.6f}"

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

def build_model():
    z_eff = effector_home_z(0.0)  # assembled pose: upper arms horizontal (theta=0)
    links, joints, plugins = [], [], []

    # base_link: plate + motor housings, fixed to world
    base_vis = [f"""      <visual name="base_plate">
        <geometry><cylinder><radius>0.115</radius><length>0.02</length></cylinder></geometry>
        <material><ambient>0.15 0.16 0.18 1</ambient><diffuse>0.15 0.16 0.18 1</diffuse></material>
      </visual>"""]
    for i, phi in enumerate(PHIS, 1):
        x, y = R_BASE * math.cos(phi), R_BASE * math.sin(phi)
        base_vis.append(f"""      <visual name="motor_{i}">
        <pose>{f(x)} {f(y)} 0.035 0 0 {f(phi)}</pose>
        <geometry><box><size>0.055 0.045 0.05</size></box></geometry>
        <material><ambient>0.85 0.45 0.05 1</ambient><diffuse>0.85 0.45 0.05 1</diffuse></material>
      </visual>""")
    links.append(link("base_link", f"0 0 {Z_BASE} 0 0 0", 2.0, 0.01, base_vis,
        collision='\n      <collision name="base_collision"><geometry><cylinder><radius>0.115</radius><length>0.02</length></cylinder></geometry></collision>'))
    joints.append("""    <joint name="base_fixed" type="fixed">
      <parent>world</parent><child>base_link</child>
    </joint>""")

    upper_pose = visual_pose("Upperarm", [(-1, 0, 0), (0, 1, 0), (0, 0, 1)], offset=(0.098, 0, 0))
    shaft_pose = visual_pose("Shaft", None)
    fore_pose = visual_pose("Forearm", [(0, 0, 1), (1, 0, 0), (0, -1, 0)])
    ball_pose = lambda z: visual_pose("DummyLink", None, offset=(0, 0, z))

    for i, phi in enumerate(PHIS, 1):
        ax, ay = R_BASE * math.cos(phi), R_BASE * math.sin(phi)
        links.append(link(f"upperarm_{i}", f"{f(ax)} {f(ay)} {Z_BASE} 0 0 {f(phi)}", 0.20, 0.0004, [
            mesh_visual("upperarm_mesh", "Upperarm", upper_pose, "0.85 0.45 0.05 1"),
            mesh_visual("shaft_mesh", "Shaft", shaft_pose, "0.6 0.62 0.65 1"),
        ], collision=f'\n      <collision name="upper_collision"><pose>{L_UPPER/2} 0 0 0 1.5708 0</pose><geometry><cylinder><radius>0.018</radius><length>{L_UPPER}</length></cylinder></geometry></collision>'))
        joints.append(f"""    <joint name="motor_{i}" type="revolute">
      <parent>base_link</parent><child>upperarm_{i}</child>
      <axis><xyz>0 1 0</xyz><limit><lower>-0.35</lower><upper>1.20</upper><effort>200</effort><velocity>3.0</velocity></limit>
      <dynamics><damping>0.5</damping><friction>0.05</friction></dynamics></axis>
    </joint>""")
        plugins.append(f"""    <plugin filename="gz-sim-joint-position-controller-system" name="gz::sim::systems::JointPositionController">
      <joint_name>motor_{i}</joint_name>
      <topic>/delta/motor_{i}/cmd_pos</topic>
      <p_gain>300</p_gain><i_gain>0</i_gain><d_gain>25</d_gain>
      <cmd_max>150</cmd_max><cmd_min>-150</cmd_min>
    </plugin>""")

        b = elbow(0.0, phi)
        tang = (-math.sin(phi), math.cos(phi))
        for j, sgn in enumerate((-1, 1), 1):
            top = (b[0] + sgn * ROD_OFFSET * tang[0], b[1] + sgn * ROD_OFFSET * tang[1], b[2])
            bot = (R_EFF * math.cos(phi) + sgn * ROD_OFFSET * tang[0],
                   R_EFF * math.sin(phi) + sgn * ROD_OFFSET * tang[1], z_eff)
            mid = [(top[k] + bot[k]) / 2 for k in range(3)]
            zaxis = [(bot[k] - top[k]) / L_FORE for k in range(3)]
            xaxis = [tang[0], tang[1], 0.0]
            d = sum(xaxis[k] * zaxis[k] for k in range(3))
            xaxis = [xaxis[k] - d * zaxis[k] for k in range(3)]
            n = math.sqrt(sum(v * v for v in xaxis)); xaxis = [v / n for v in xaxis]
            yaxis = [zaxis[1] * xaxis[2] - zaxis[2] * xaxis[1],
                     zaxis[2] * xaxis[0] - zaxis[0] * xaxis[2],
                     zaxis[0] * xaxis[1] - zaxis[1] * xaxis[0]]
            rpy = rpy_from_matrix(transpose([xaxis, yaxis, zaxis]))
            pose = " ".join(f(v) for v in (*mid, *rpy))
            rod = f"forearm_{i}_{j}"
            links.append(link(rod, pose, 0.05, 0.0004, [
                mesh_visual("forearm_mesh", "Forearm", fore_pose, "0.75 0.77 0.80 1"),
                mesh_visual("ball_top", "DummyLink", ball_pose(-L_FORE / 2), "0.2 0.2 0.22 1"),
                mesh_visual("ball_bottom", "DummyLink", ball_pose(L_FORE / 2), "0.2 0.2 0.22 1"),
            ], collision=f'\n      <collision name="rod_collision"><geometry><cylinder><radius>0.006</radius><length>{L_FORE}</length></cylinder></geometry></collision>'))
            joints.append(f"""    <joint name="elbow_universal_{i}_{j}" type="universal">
      <parent>upperarm_{i}</parent><child>{rod}</child>
      <pose>0 0 {f(-L_FORE / 2)} 0 0 0</pose>
      <axis><xyz>1 0 0</xyz></axis><axis2><xyz>0 1 0</xyz></axis2>
    </joint>""")
            ex = R_EFF * math.cos(phi) + sgn * ROD_OFFSET * tang[0]
            ey = R_EFF * math.sin(phi) + sgn * ROD_OFFSET * tang[1]
            joints.append(f"""    <joint name="effector_universal_{i}_{j}" type="universal">
      <parent>{rod}</parent><child>end_effector</child>
      <pose>{f(ex)} {f(ey)} 0 {f(rpy[0])} {f(rpy[1])} {f(rpy[2])}</pose>
      <axis><xyz>1 0 0</xyz></axis><axis2><xyz>0 1 0</xyz></axis2>
    </joint>""")

    eff_pose = visual_pose("EndEffector", None)
    links.append(link("end_effector", f"0 0 {f(z_eff)} 0 0 0", 0.30, 0.0006, [
        mesh_visual("effector_mesh", "EndEffector", eff_pose, "0.10 0.35 0.85 1"),
        """      <visual name="tool_tip">
        <pose>0 0 -0.045 0 0 0</pose>
        <geometry><cylinder><radius>0.006</radius><length>0.07</length></cylinder></geometry>
        <material><ambient>0.9 0.1 0.1 1</ambient><diffuse>0.9 0.1 0.1 1</diffuse></material>
      </visual>""",
    ], collision='\n      <collision name="effector_collision"><geometry><cylinder><radius>0.05</radius><length>0.02</length></cylinder></geometry></collision>'))

    return f"""<?xml version="1.0"?>
<!-- Corrected delta model. Original ACDC4Robot export kept at models/Delta/Delta.sdf.
     Geometry derived from the original STL meshes; see scripts/delta_kinematics.py. -->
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
      <ambient>0.55 0.55 0.58 1</ambient>
      <background>0.75 0.80 0.86 1</background>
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
      <pose>1.05 -1.05 0.78 0 0.32 2.356</pose>
      <link name="camera_link">
        <sensor name="delta_camera" type="camera">
          <topic>/delta/camera</topic>
          <update_rate>30</update_rate>
          <camera>
            <horizontal_fov>0.95</horizontal_fov>
            <image><width>960</width><height>720</height></image>
            <clip><near>0.05</near><far>10</far></clip>
          </camera>
          <plugin filename="gz-sim-camera-video-recorder-system" name="gz::sim::systems::CameraVideoRecorder">
            <service>delta/record_video</service>
          </plugin>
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
  <version>1.0.0</version>
  <sdf version="1.10">model.sdf</sdf>
  <author><name>Dash — Squad 1 Leader</name></author>
  <description>Corrected delta robot: base_link, 3 actuated revolute joints, 6 universal-jointed forearm rods, original STL visuals.</description>
</model>
""")
    with open(os.path.join(ROOT, "worlds/delta_world.sdf"), "w") as fh:
        fh.write(build_world())
    print("wrote models/DeltaFixed/model.sdf, model.config, worlds/delta_world.sdf")
