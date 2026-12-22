#!/usr/bin/env python3
"""Generate polished pick-and-place world SDF .
Robot meshes: Taha's STEP model (DeltaFixed) split into static link-models
driven kinematically by PickPlace plugin; cubes/belt/boxes dynamic physics.
"""
import math, os, random, re

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SEED = int(os.environ.get("SEED", "7"))
BELT_TOP = -0.004
BELT_SPEED = float(os.environ.get("BELT_SPEED", "0.05"))
CUBE = 0.032
COLORS = {
    "red":   (0.85, 0.12, 0.12),
    "green": (0.10, 0.65, 0.25),
    "blue":  (0.10, 0.30, 0.90),
}
BOX_X = {"red": -0.115, "green": 0.0, "blue": 0.115}
BOX_Y = 0.175

def mat(rgb, a=1.0):
    r, g, b = rgb
    return (f"<material><ambient>{r} {g} {b} {a}</ambient>"
            f"<diffuse>{r} {g} {b} {a}</diffuse>"
            f"<specular>0.25 0.25 0.25 1</specular></material>")

def box_visual(name, size, rgb, pose="0 0 0 0 0 0"):
    return (f'<visual name="{name}"><pose>{pose}</pose><geometry><box><size>'
            f'{size[0]} {size[1]} {size[2]}</size></box></geometry>{mat(rgb)}</visual>')

def box_collision(name, size, pose="0 0 0 0 0 0", mu=0.9):
    return (f'<collision name="{name}"><pose>{pose}</pose><geometry><box><size>'
            f'{size[0]} {size[1]} {size[2]}</size></box></geometry>'
            f'<surface><friction><ode><mu>{mu}</mu><mu2>{mu}</mu2></ode></friction>'
            f'<bounce><restitution_coefficient>0.05</restitution_coefficient></bounce>'
            f'</surface></collision>')

def static_box(name, pose, size, rgb, collide=True, mu=0.9):
    col = box_collision("col", size, mu=mu) if collide else ""
    return (f'<model name="{name}"><static>true</static><pose>{pose}</pose>'
            f'<link name="link">{col}{box_visual("vis", size, rgb)}</link></model>')

def robot_models():
    src = open(os.path.expanduser(
        os.path.join(ROOT, "models/DeltaFixed/model.sdf"))).read()
    out = []
    for m in re.finditer(r'<link name="([^"]+)">\s*<pose>([^<]+)</pose>(.*?)</link>', src, re.S):
        name, pose, body = m.groups()
        visuals = re.findall(r'<visual.*?</visual>', body, re.S)
        extra = ""
        if name == "end_effector":
            # suction cup: stem + bellows + cup disc below MovingBase
            extra = (
                box_visual("cup_stem", (0.012, 0.012, 0.030), (0.15, 0.15, 0.17),
                           "0 0 -0.028 0 0 0") +
                '<visual name="cup"><pose>0 0 -0.046 0 0 0</pose><geometry>'
                '<cylinder><radius>0.016</radius><length>0.008</length></cylinder>'
                f'</geometry>{mat((0.08,0.08,0.09))}</visual>')
        plugins = ""
        out.append(f'<model name="{name}"><static>true</static><pose>{pose}</pose>'
                   f'<link name="link">{"".join(visuals)}{extra}</link>{plugins}</model>')
    return "\n".join(out)

def conveyor():
    parts = []
    # belt plate: dynamic link, plugin holds pose + sets surface velocity
    parts.append(f'''<model name="belt"><static>true</static><pose>-0.35 0 {BELT_TOP-0.006} 0 0 0</pose>
      <link name="belt_link"><gravity>false</gravity>
        <inertial><mass>20</mass><inertia><ixx>1</ixx><iyy>1</iyy><izz>1</izz><ixy>0</ixy><ixz>0</ixz><iyz>0</iyz></inertia></inertial>
        <collision name="belt_col"><geometry><box><size>2.6 0.20 0.012</size></box></geometry>
        <surface><friction><ode><mu>0.7</mu><mu2>150</mu2><fdir1>0 1 0</fdir1></ode></friction>
        <contact><ode><kp>100000</kp><kd>1</kd></ode></contact></surface></collision>
        {box_visual("belt_vis", (2.6, 0.20, 0.012), (0.13,0.14,0.16))}
        {box_visual("stripe_0", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "-2.0 0 0.007 0 0 0")}
        {box_visual("stripe_1", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "-1.8 0 0.007 0 0 0")}
        {box_visual("stripe_2", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "-1.6 0 0.007 0 0 0")}
        {box_visual("stripe_3", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "-1.4 0 0.007 0 0 0")}
        {box_visual("stripe_4", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "-1.2 0 0.007 0 0 0")}
        {box_visual("stripe_5", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "-1.0 0 0.007 0 0 0")}
        {box_visual("stripe_6", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "-0.8 0 0.007 0 0 0")}
        {box_visual("stripe_7", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "-0.6 0 0.007 0 0 0")}
        {box_visual("stripe_8", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "-0.4 0 0.007 0 0 0")}
        {box_visual("stripe_9", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "-0.2 0 0.007 0 0 0")}
        {box_visual("stripe_10", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "0.0 0 0.007 0 0 0")}
        {box_visual("stripe_11", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "0.2 0 0.007 0 0 0")}
        {box_visual("stripe_12", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "0.4 0 0.007 0 0 0")}
        {box_visual("stripe_13", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "0.6 0 0.007 0 0 0")}
        {box_visual("stripe_14", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "0.8 0 0.007 0 0 0")}
        {box_visual("stripe_15", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "1.0 0 0.007 0 0 0")}
        {box_visual("stripe_16", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "1.2 0 0.007 0 0 0")}
        {box_visual("stripe_17", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "1.4 0 0.007 0 0 0")}
        {box_visual("stripe_18", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "1.6 0 0.007 0 0 0")}
        {box_visual("stripe_19", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "1.8 0 0.007 0 0 0")}
        {box_visual("stripe_20", (0.012, 0.19, 0.002), (0.30,0.32,0.35), "2.0 0 0.007 0 0 0")}
      </link>
      <plugin filename="gz-sim-track-controller-system"
              name="gz::sim::systems::TrackController">
        <link>belt_link</link>
      </plugin>
      </model>''')
    # frame rails + legs + rollers (visual, rollers rotate via plugin)
    for sy in (-1, 1):
        parts.append(static_box(f"rail_{sy}", f"-0.35 {sy*0.115} {BELT_TOP-0.018} 0 0 0",
                                (2.52, 0.018, 0.05), (0.55, 0.58, 0.62), collide=False))
        for lx in (-1.5, -1.1, -0.7, -0.3, 0.1, 0.5, 0.85):
            parts.append(static_box(f"leg_{sy}_{lx}", f"{lx} {sy*0.115} -0.16 0 0 0",
                                    (0.03, 0.03, 0.24), (0.35, 0.37, 0.40), collide=False))
    for i, rx in enumerate([x / 100 for x in range(-156, 87, 6)]):
        parts.append(f'''<model name="roller_{i}"><static>true</static>
          <pose>{rx} 0 {BELT_TOP-0.020} 1.5708 0 0</pose><link name="link">
          <visual name="vis"><geometry><cylinder><radius>0.014</radius>
          <length>0.21</length></cylinder></geometry>{mat((0.65,0.67,0.70))}</visual>
          </link>
</model>''')
    # end motor drum
    parts.append(f'''<model name="belt_motor"><static>true</static>
      <pose>0.78 0 {BELT_TOP-0.02} 1.5708 0 0</pose><link name="link">
      <visual name="vis"><geometry><cylinder><radius>0.035</radius>
      <length>0.24</length></cylinder></geometry>{mat((0.85,0.45,0.10))}</visual>
      </link></model>''')
    # guide rails above belt edges (physical, keep cubes centred)
    for sy in (-1, 1):
        parts.append(static_box(f"guide_{sy}", f"-0.45 {sy*0.062} {BELT_TOP+0.012} 0 0 0",
                                (1.7, 0.004, 0.024), (0.75, 0.77, 0.80), mu=0.2))
    return "\n".join(parts)

def boxes():
    out = []
    for color, bx in BOX_X.items():
        rgb = COLORS[color]
        w, d, h, t = 0.105, 0.105, 0.075, 0.006
        floor_z = -0.055
        walls = [
            ((w, d, t), (0, 0, floor_z + t/2)),
            ((w, t, h), (0, -d/2, floor_z + h/2)),
            ((w, t, h), (0,  d/2, floor_z + h/2)),
            ((t, d, h), (-w/2, 0, floor_z + h/2)),
            ((t, d, h), ( w/2, 0, floor_z + h/2)),
        ]
        body = "".join(
            box_collision(f"col{i}", s, f"{p[0]} {p[1]} {p[2]} 0 0 0") +
            box_visual(f"vis{i}", s, rgb, f"{p[0]} {p[1]} {p[2]} 0 0 0")
            for i, (s, p) in enumerate(walls))
        # white label plate on front wall
        body += box_visual("label", (0.07, 0.002, 0.03), (0.95, 0.95, 0.95),
                           f"0 {-d/2-0.004} {floor_z+0.045} 0 0 0")
        out.append(f'<model name="box_{color}"><static>true</static>'
                   f'<pose>{bx} {BOX_Y} 0 0 0 0</pose><link name="link">{body}</link></model>')
    return "\n".join(out)

def cubes():
    rng = random.Random(SEED)
    n = int(os.environ.get("CUBES", "6"))
    base = ["red", "blue", "green", "green", "red", "blue"]
    seq = [base[i % len(base)] for i in range(n)]
    out, manifest = [], []
    x = -0.30
    for i, color in enumerate(seq):
        y = rng.uniform(-0.028, 0.028)
        yaw = rng.uniform(-0.25, 0.25)
        z = BELT_TOP + CUBE/2 + 0.001
        out.append(f'''<model name="cube_{i}_{color}"><pose>{x:.3f} {y:.3f} {z:.3f} 0 0 {yaw:.3f}</pose>
          <link name="link">
            <inertial><mass>0.05</mass><inertia><ixx>8e-6</ixx><iyy>8e-6</iyy><izz>8e-6</izz><ixy>0</ixy><ixz>0</ixz><iyz>0</iyz></inertia></inertial>
            {box_collision("col", (CUBE,CUBE,CUBE), mu=1.0)}
            {box_visual("vis", (CUBE,CUBE,CUBE), COLORS[color])}
          </link></model>''')
        manifest.append((f"cube_{i}_{color}", color, round(x,3), round(y,3)))
        x -= rng.uniform(0.23, 0.26)
    return "\n".join(out), manifest

def world():
    cube_sdf, manifest = cubes()
    sdf = f'''<?xml version="1.0"?>
<sdf version="1.10">
<world name="pickplace">
  <physics name="default" type="bullet">
    <max_step_size>0.004</max_step_size><real_time_factor>0</real_time_factor>
    <bullet><solver><type>sequential_impulse</type><iters>80</iters><sor>1.0</sor></solver>
    <constraints><cfm>0.0001</cfm><erp>0.2</erp>
    <contact_surface_layer>0.001</contact_surface_layer>
    <split_impulse>true</split_impulse>
    <split_impulse_penetration_threshold>-0.01</split_impulse_penetration_threshold>
    </constraints></bullet>
  </physics>
  <plugin filename="libPickPlace.so" name="PickPlace">
    <belt_speed>{BELT_SPEED}</belt_speed>
  </plugin>
  <plugin filename="gz-sim-physics-system" name="gz::sim::systems::Physics">
    <engine><filename>gz-physics-dartsim-plugin</filename></engine></plugin>
  <plugin filename="gz-sim-user-commands-system" name="gz::sim::systems::UserCommands"/>
  <plugin filename="gz-sim-scene-broadcaster-system" name="gz::sim::systems::SceneBroadcaster"/>
  <plugin filename="gz-sim-sensors-system" name="gz::sim::systems::Sensors">
    <render_engine>ogre2</render_engine></plugin>
  <plugin filename="gz-sim-apply-link-wrench-system" name="gz::sim::systems::ApplyLinkWrench"/>
  <plugin filename="gz-sim-apply-joint-force-system" name="gz::sim::systems::ApplyJointForce"/>
  <scene><ambient>0.55 0.57 0.60 1</ambient>
    <background>0.78 0.83 0.89 1</background><shadows>true</shadows></scene>
  <light name="sun" type="directional"><pose>0.6 -0.8 1.6 0 0.55 0.6</pose>
    <diffuse>1 1 1 1</diffuse><specular>0.25 0.25 0.25 1</specular>
    <cast_shadows>true</cast_shadows></light>
  <light name="fill" type="point"><pose>-0.7 0.7 0.9 0 0 0</pose>
    <diffuse>0.5 0.52 0.55 1</diffuse><cast_shadows>false</cast_shadows></light>
  {static_box("floor", "0 0 -0.285 0 0 0", (3.2, 2.4, 0.01), (0.62,0.65,0.68), mu=0.8)}
  {static_box("table", "-0.35 0.02 -0.075 0 0 0", (2.7, 0.62, 0.03), (0.42,0.45,0.49), mu=0.8)}
  {conveyor()}
  {boxes()}
  {robot_models()}
  {cube_sdf}
  <model name="main_camera"><static>true</static>
    <pose>0.88 -1.08 0.74 0 0.42 2.27</pose><link name="link">
    <sensor name="main_cam" type="camera"><topic>/delta/main_camera</topic>
      <update_rate>30</update_rate><camera><horizontal_fov>0.95</horizontal_fov>
      <image><width>1280</width><height>720</height></image>
      <clip><near>0.05</near><far>10</far></clip></camera></sensor></link></model>
  <model name="vision_camera"><static>true</static>
    <pose>-0.15 0 0.66 0 1.5708 0</pose><link name="link">
    <sensor name="vision_cam" type="camera"><topic>/delta/vision_camera</topic>
      <update_rate>20</update_rate><camera><horizontal_fov>0.75</horizontal_fov>
      <image><width>480</width><height>360</height></image>
      <clip><near>0.05</near><far>10</far></clip></camera></sensor></link></model>
</world></sdf>'''
    path = os.path.join(ROOT, "worlds", "pickplace.sdf")
    open(path, "w").write(sdf)
    print("wrote", path)
    print("seed", SEED, "cubes", manifest)

if __name__ == "__main__":
    world()
