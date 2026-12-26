import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__))
from kinematics import ik, Rb, Rp, L1, L2, ZB, PHIS
import scenario as sc_mod

HOME = np.array([0.,0.,0.3539])
Q0, ELB = ik(HOME)
def v(x): return " ".join(f"{a:.6f}" for a in x)
def quat_z_to(d):
    d=np.asarray(d,float); d=d/np.linalg.norm(d); z=np.array([0,0,1.])
    ax=np.cross(z,d); s=np.linalg.norm(ax); c=z@d
    if s<1e-9: return "0 0 0"
    ax=ax/s; ang=np.arctan2(s,c)
    # axis-angle -> rpy via rotation matrix
    K=np.array([[0,-ax[2],ax[1]],[ax[2],0,-ax[0]],[-ax[1],ax[0],0]])
    R=np.eye(3)+np.sin(ang)*K+(1-np.cos(ang))*K@K
    pitch=np.arctan2(-R[2,0], np.hypot(R[0,0],R[1,0]))
    roll=np.arctan2(R[2,1],R[2,2]); yaw=np.arctan2(R[1,0],R[0,0])
    return f"{roll:.6f} {pitch:.6f} {yaw:.6f}"

def R_axis(ax,ang):
    ax=np.asarray(ax,float); ax=ax/np.linalg.norm(ax)
    K=np.array([[0,-ax[2],ax[1]],[ax[2],0,-ax[0]],[-ax[1],ax[0],0]])
    return np.eye(3)+np.sin(ang)*K+(1-np.cos(ang))*K@K
def rpy_from_R(R):
    pitch=np.arctan2(-R[2,0],np.hypot(R[0,0],R[1,0]))
    return f"{np.arctan2(R[2,1],R[2,2]):.6f} {pitch:.6f} {np.arctan2(R[1,0],R[0,0]):.6f}"
def R_z_to(d):
    d=np.asarray(d,float); d=d/np.linalg.norm(d); z=np.array([0,0,1.])
    ax=np.cross(z,d); s=np.linalg.norm(ax)
    if s<1e-9: return np.eye(3)
    return R_axis(ax/s,np.arctan2(s,z@d))
def mat(r,g,b,a=1,metal=None,rough=None):
    # PBR realism (#59): infer surface from colour when not given --
    # bright grey = brushed metal, yellow = painted metal, near-black
    # = matte polymer, saturated cube colours = glossy plastic.
    if metal is None:
        if r>0.8 and abs(r-g)<0.05 and abs(g-b)<0.05: metal,rough=0.85,0.35
        elif r>0.8 and g>0.6 and b<0.2: metal,rough=0.55,0.42
        elif max(r,g,b)<0.25: metal,rough=0.10,0.72
        elif max(r,g,b)-min(r,g,b)>0.35: metal,rough=0.0,0.38
        else: metal,rough=0.25,0.60
    return (f"<material><ambient>{r} {g} {b} {a}</ambient>"
            f"<diffuse>{r} {g} {b} {a}</diffuse>"
            f"<specular>0.2 0.2 0.2 1</specular>"
            f"<pbr><metal><metalness>{metal}</metalness>"
            f"<roughness>{rough}</roughness></metal></pbr></material>")
def link(name, pose, mass, inertia, visuals, collisions=None, gravity=True, ipose=None):
    s=f'<link name="{name}"><pose>{v(pose)} 0 0 0</pose>'
    s+=f'<inertial>'+(f'<pose>{ipose}</pose>' if ipose else '')+f'<mass>{mass}</mass><inertia><ixx>{inertia[0]}</ixx><iyy>{inertia[1]}</iyy><izz>{inertia[2]}</izz><ixy>0</ixy><ixz>0</ixz><iyz>0</iyz></inertia></inertial>'
    s+=f'<gravity>{str(gravity).lower()}</gravity>'
    for nm,vp,geom,m in visuals:
        s+=f'<visual name="{nm}"><pose>{vp}</pose><geometry>{geom}</geometry>{m}</visual>'
    for nm,vp,geom in (collisions or []):
        s+=f'<collision name="{nm}"><pose>{vp}</pose><geometry>{geom}</geometry><surface><friction><ode><mu>0.8</mu><mu2>0.8</mu2></ode></friction></surface></collision>'
    return s+'</link>'
def box(sx,sy,sz): return f'<box><size>{sx} {sy} {sz}</size></box>'
def cyl(r,l): return f'<cylinder><radius>{r}</radius><length>{l}</length></cylinder>'
def sph(r): return f'<sphere><radius>{r}</radius></sphere>'

def robot(sc=None):
    s='<model name="delta_robot"><pose>0 0 0 0 0 0</pose>'
    # static base + frame (black profile, yellow top plate)
    # real colours (issue #8): yellow printed parts on top, black underneath,
    # black brackets/profile, white aluminium arms, static shaft-support plate.
    # Visuals only: collisions/inertias below are the validated dynamics.
    vis=[("plate_top",f"0 0 {ZB+0.026} 0 0 0",cyl(0.105,0.010),mat(.95,.75,.05)),
         ("plate_under",f"0 0 {ZB+0.014} 0 0 0",cyl(0.105,0.014),mat(.08,.08,.08)),
         ("shaft_support",f"0 0 {ZB+0.038} 0 0 0",box(.16,.16,.008),mat(.12,.12,.12)),
         ("hub",f"0 0 {ZB+0.062} 0 0 0",cyl(0.052,0.042),mat(.08,.08,.08))]
    for i,(x,y) in enumerate([(-.34,-.34),(.34,-.34),(-.34,.34),(.34,.34)]):
        vis.append((f"post{i}",f"{x} {y} {ZB/2} 0 0 0",box(.020,.020,ZB),mat(.08,.08,.08)))
        vis.append((f"foot{i}",f"{x} {y} 0.012 0 0 0",box(.10,.10,.024),mat(.08,.08,.08)))
    for i,y in enumerate([-.34,.34]):
        vis.append((f"beamx{i}",f"0 {y} {ZB+0.015} 0 0 0",box(.70,.022,.022),mat(.08,.08,.08)))
    for i,x in enumerate([-.34,.34]):
        vis.append((f"beamy{i}",f"{x} 0 {ZB+0.015} 0 0 0",box(.022,.70,.022),mat(.08,.08,.08)))
    vis.append(("crossbar",f"0 0 {ZB+0.032} 0 0 0",box(.70,.028,.016),mat(.12,.12,.12)))
    s+=link("base",[0,0,0],5.0,(0.05,0.05,0.05),vis)
    s+='<joint name="base_fixed" type="fixed"><parent>world</parent><child>base</child></joint>'
    for i,phi in enumerate(PHIS):
        u=np.array([np.cos(phi),np.sin(phi),0.]); t=np.array([-np.sin(phi),np.cos(phi),0.])
        S=Rb*u+np.array([0,0,ZB]); E=ELB[i]
        mid=(E-S)/2
        # upper arm: aluminium tube + yellow shoulder / black elbow brackets
        R=R_axis(t,Q0[i])
        def lp(c,Rv=None):
            return f"{v(R.T@np.asarray(c,float))} {rpy_from_R(R.T@(Rv if Rv is not None else np.eye(3)))}"
        vis=[("arm",lp(mid,R_z_to(E-S)),cyl(0.009,L1),mat(.85,.85,.87)),
             ("shoulder","0 0 0 0 0 0",sph(0.021),mat(.95,.75,.05)),
             ("elbow",lp(E-S),sph(0.017),mat(.08,.08,.08)),
             ("pulley",lp(-0.012*u,R_z_to(t)),cyl(0.03,0.012),mat(.15,.15,.15))]
        col=[("arm_c",lp(mid,R_z_to(E-S)),cyl(0.009,L1))]
        # rotating assembly 112 g; link frame rotated by q0 so joint angle = q0
        s+=link(f"upper{i}",S,0.112,(8e-4,8e-4,8e-4),vis,col,ipose=lp(mid)).replace(
            f'<pose>{v(S)} 0 0 0</pose>', f'<pose>{v(S)} {rpy_from_R(R)}</pose>')
        s+=(f'<joint name="motor{i}" type="revolute"><parent>base</parent><child>upper{i}</child>'
            f'<axis><xyz>{v(t)}</xyz><limit><lower>-0.35</lower><upper>1.45</upper><effort>1.40</effort><velocity>10.47</velocity></limit>'
            f'<dynamics><damping>0.02</damping><friction>0.011</friction></dynamics></axis>'
            f'<pose relative_to="upper{i}">0 0 0 {rpy_from_R(R_axis(t,-Q0[i]))}</pose></joint>')
        A=HOME+Rp*u
        for j,sgn in enumerate([-1,1]):
            off=sgn*0.02835*t
            Eo, Ao = E+off, A+off
            d=Ao-Eo
            vis=[("rod",f"{v(d/2)} {quat_z_to(d)}",cyl(0.0035,L2),mat(.85,.85,.87)),
                 ("ball_e","0 0 0 0 0 0",sph(0.008),mat(.2,.2,.2)),
                 ("ball_a",f"{v(d)} 0 0 0",sph(0.008),mat(.2,.2,.2))]
            col=[("rod_c",f"{v(d/2)} {quat_z_to(d)}",cyl(0.0035,L2))]
            # aluminium forearm tube ~19 g each; inertial pose uses the
            # rod alignment rotation so izz=1e-6 lies along the rod axis
            # (identity rotation made effective axial inertia 47x, #71/#82)
            s+=link(f"rod{i}_{j}",Eo,0.019,(1.6e-4,1.6e-4,1e-6),vis,col,ipose=f"{v(d/2)} {quat_z_to(d)}")
            s+=(f'<joint name="ball_e{i}_{j}" type="ball"><parent>upper{i}</parent><child>rod{i}_{j}</child>'
                f'<pose relative_to="rod{i}_{j}">0 0 0 0 0 0</pose></joint>')
            # platform-end ball joint is a loop closure: gz physics engines
            # drop loop joints, so DeltaControl enforces it as a stiff
            # spring-damper constraint wrench (closure error is logged).
    # platform 35 g + suction cup
    vis=[("disc_top","0 0 0.003 0 0 0",cyl(0.045,0.006),mat(.95,.75,.05)),
         ("disc_under","0 0 -0.003 0 0 0",cyl(0.045,0.006),mat(.08,.08,.08)),
         ("stem","0 0 -0.018 0 0 0",cyl(0.006,0.026),mat(.1,.1,.1)),
         ("cup","0 0 -0.034 0 0 0",cyl(0.021,0.008),mat(.05,.05,.05))]
    col=[("disc_c","0 0 0 0 0 0",cyl(0.045,0.012)),("cup_c","0 0 -0.034 0 0 0",cyl(0.021,0.008))]
    s+=link("platform",HOME,0.055,(4e-5,4e-5,6e-5),vis,col)
    plug='<plugin filename="libDeltaControl.so" name="DeltaControl"><q0>'+v(Q0)+'</q0>'
    # PID-A (#73): DELTA_KP/KD/KI env overrides emit gain params; unset
    # keeps the default world byte-identical (plugin defaults kp=8
    # kd=0.55 ki=1.2). PD run: DELTA_KI=0.
    for env,tag in (("DELTA_KP","kp"),("DELTA_KD","kd"),("DELTA_KI","ki"),
                    ("DELTA_ANTISPIN","antispin"),
                    ("DELTA_ANTISPIN_K","antispin_k"),
                    ("DELTA_ANTISPIN_C","antispin_c"),
                    ("DELTA_ANTISPIN_CAP","antispin_cap"),
                    ("DELTA_SOCKET_C","socket_c"),
                    ("DELTA_SEALED_SUCTION","sealed_suction")):
        if env in os.environ:
            val=float(os.environ[env])
            if not (val>=0) or val!=val or val in (float('inf'),):
                raise ValueError(f"{env} must be finite >=0")
            plug+=f'<{tag}>{val}</{tag}>'
    if sc is not None and (sc.mass_kg != 0.05 or sc.size_m != 0.04
                           or sc.mixed_sizes):
        # Non-default payload (#6): plugin defaults are the validated
        # 0.05 kg / 8 N / 20 mm half-size; only override when needed
        # so the default world stays byte-identical.
        plug+=(f'<suction_mass>{sc.mass_kg}</suction_mass>'
               f'<suction_cap>{sc.suction_force_cap_n()}</suction_cap>'
               f'<suction_half_size>{sc.size_m/2}</suction_half_size>')
    s+=plug+'</plugin>'
    return s+'</model>'

def cube(name,color,x,y,z=0.20,mass=0.05,size=0.04,inertia=1.3e-5):
    r,g,b=sc_mod.COLORS[color]
    return (f'<model name="{name}"><pose>{x} {y} {z} 0 0 {np.random.uniform(-.4,.4):.3f}</pose>'
      +link("link",[0,0,0],mass,(inertia,)*3,
            [("v","0 0 0 0 0 0",box(size,size,size),mat(r,g,b))],
            [("c","0 0 0 0 0 0",box(size,size,size))])
      +'</model>')

def boxbin(name,color,x,y,width=0.105):
    cr,cg,cb=sc_mod.COLORS[color]
    W,H,T=width,0.055,0.006; s=f'<model name="{name}"><static>true</static><pose>{x} {y} 0.22 0 0 0</pose>'
    parts=[("floor",f"0 0 {T/2} 0 0 0",box(W,W,T)),
           ("w1",f"0 {W/2} {H/2} 0 0 0",box(W,T,H)),("w2",f"0 {-W/2} {H/2} 0 0 0",box(W,T,H)),
           ("w3",f"{W/2} 0 {H/2} 0 0 0",box(T,W,H)),("w4",f"{-W/2} 0 {H/2} 0 0 0",box(T,W,H))]
    vis=[(n,p,g,mat(cr,cg,cb)) for n,p,g in parts]; col=[(n+"_c",p,g) for n,p,g in parts]
    return s+link("link",[0,0,0],1,(.01,)*3,vis,col)+'</model>'

def world(seed=7, n=6, belt=0.10, sc=None):
    if sc is None:
        sc=sc_mod.Scenario({"SEED":str(seed),"CUBES":str(n),
                            "BELT_SPEED":str(belt)})
    rng=np.random.default_rng(seed); np.random.seed(seed)
    colors=sc.colors
    belt_len=sc.belt_length(); belt_cx=sc.belt_center_x()
    s='''<?xml version="1.0"?><sdf version="1.9"><world name="delta_world">
<physics name="dart" type="dart"><max_step_size>0.001</max_step_size><real_time_factor>1.0</real_time_factor></physics>
<plugin filename="gz-sim-physics-system" name="gz::sim::systems::Physics"/>
<plugin filename="gz-sim-sensors-system" name="gz::sim::systems::Sensors"><render_engine>ogre2</render_engine></plugin>
<plugin filename="gz-sim-scene-broadcaster-system" name="gz::sim::systems::SceneBroadcaster"/>
<plugin filename="gz-sim-user-commands-system" name="gz::sim::systems::UserCommands"/>
<scene><ambient>0.72 0.72 0.72 1</ambient><background>0.97 0.97 0.98 1</background><grid>false</grid></scene>
<light name="sun" type="directional"><pose>0.5 -0.5 2 0 0.6 0.8</pose><diffuse>0.80 0.78 0.74 1</diffuse><specular>0.08 0.08 0.08 1</specular><cast_shadows>true</cast_shadows></light>
<light name="fill" type="directional"><pose>-0.5 0.5 2 0 -0.5 -2.2</pose><diffuse>0.34 0.36 0.40 1</diffuse><cast_shadows>true</cast_shadows></light>
<light name="rim" type="directional"><pose>-0.8 -0.8 1.6 0 -0.9 -0.8</pose><diffuse>0.25 0.25 0.25 1</diffuse><cast_shadows>false</cast_shadows></light>
<model name="ground"><static>true</static><link name="link"><collision name="c"><geometry><plane><normal>0 0 1</normal><size>4 4</size></plane></geometry></collision>
<visual name="v"><geometry><plane><normal>0 0 1</normal><size>4 4</size></plane></geometry>'''+mat(.90,.90,.91)+'''</visual></link></model>
'''
    # white-studio backdrop (visual only, no collision, clear of workspace)
    s+='<model name="studio"><static>true</static><pose>0 0 0 0 0 0</pose>'+link("link",[0,0,0],1,(.01,)*3,
        [("back_wall","0 1.15 0.75 0 0 0",box(3.2,.02,1.5),mat(.96,.96,.97)),
         ("side_wall","-1.55 0 0.75 0 0 0",box(.02,2.3,1.5),mat(.94,.94,.95))])+'</model>'
    # conveyor along +x at y=0, top z=0.18, belt link driven by TrackController
    s+=f'''<model name="conveyor"><static>true</static><pose>0 0 0 0 0 0</pose>
<link name="belt"><pose>{belt_cx} 0 0.165 0 0 0</pose><inertial><mass>10</mass><inertia><ixx>1</ixx><iyy>1</iyy><izz>1</izz></inertia></inertial>
<collision name="c"><geometry>{box(belt_len,0.17,0.03)}</geometry>
<surface><friction><ode><mu>1.2</mu><mu2>0.05</mu2><fdir1>1 0 0</fdir1></ode></friction></surface></collision>
<visual name="v"><geometry>{box(belt_len,0.17,0.03)}</geometry>{mat(.16,.16,.18)}</visual></link>
<link name="frame"><pose>{belt_cx} 0 0.07 0 0 0</pose><inertial><mass>10</mass><inertia><ixx>1</ixx><iyy>1</iyy><izz>1</izz></inertia></inertial>
<visual name="v"><geometry>{box(belt_len,0.20,0.14)}</geometry>{mat(.55,.57,.6)}</visual></link>
<joint name="belt_fixed" type="fixed"><parent>world</parent><child>belt</child></joint>
<joint name="frame_fixed" type="fixed"><parent>world</parent><child>frame</child></joint>
<plugin filename="gz-sim-track-controller-system" name="gz::sim::systems::TrackController">
<link>belt</link><min_velocity>-1</min_velocity><max_velocity>1</max_velocity>
</plugin></model>
'''
    # guide rails
    for sgn in [-1,1]:
        s+=f'<model name="rail{sgn}"><static>true</static><pose>{belt_cx} {sgn*0.072} 0.20 0 0 0</pose>'+link("link",[0,0,0],1,(.01,)*3,[("v","0 0 0 0 0 0",box(belt_len,.006,.04),mat(.7,.7,.72))],[("c","0 0 0 0 0 0",box(belt_len,.006,.04))])+'</model>'
    for c,(bx,by) in sc.box_centers().items():
        s+=boxbin(f"box_{c}",c,bx,by,sc.box_width())
    s+='<model name="sort_table"><static>true</static><pose>0 -0.165 0 0 0 0</pose>'+link("link",[0,0,0],5,(.01,)*3,
        [("top","0 0 0.211 0 0 0",box(.46,.17,.018),mat(.72,.74,.76)),
         ("leg1","-0.19 -0.06 0.101 0 0 0",box(.025,.025,.202),mat(.15,.15,.15)),
         ("leg2","0.19 -0.06 0.101 0 0 0",box(.025,.025,.202),mat(.15,.15,.15)),
         ("leg3","-0.19 0.06 0.101 0 0 0",box(.025,.025,.202),mat(.15,.15,.15)),
         ("leg4","0.19 0.06 0.101 0 0 0",box(.025,.025,.202),mat(.15,.15,.15))],
        [("top_c","0 0 0.211 0 0 0",box(.46,.17,.018))])+'</model>'
    s+=robot(sc)
    for i,cube_spec in enumerate(sc.stream()):
        c=cube_spec["color"]; y=float(rng.uniform(-0.035,0.035))
        size=cube_spec["size_m"]
        s+=cube(cube_spec["name"],c,cube_spec["x"],y,
                z=round(sc_mod.BELT_TOP_Z+size/2,6),mass=cube_spec["mass_kg"],
                size=size,inertia=sc.cube_inertia(i))
    # cameras: main + overhead vision
    s+='''<model name="main_cam"><static>true</static><pose>1.05 -0.72 0.90 0 0.44 2.54</pose><link name="link">
<sensor name="cam" type="camera"><camera><horizontal_fov>1.15</horizontal_fov><image><width>1280</width><height>720</height></image>
<clip><near>0.05</near><far>5</far></clip></camera><always_on>true</always_on><update_rate>30</update_rate>
<topic>/main_cam</topic></sensor></link></model>
<model name="vision_cam"><static>true</static><pose>-0.55 0 1.05 0 1.5708 0</pose><link name="link">
<sensor name="cam" type="camera"><camera><horizontal_fov>1.15</horizontal_fov><image><width>640</width><height>480</height></image>
<clip><near>0.05</near><far>5</far></clip></camera><always_on>true</always_on><update_rate>20</update_rate>
<topic>/vision_cam</topic></sensor></link></model>
<model name="closeup_cam"><static>true</static><pose>0.42 -0.52 0.52 0 0.62 2.32</pose><link name="link">
<sensor name="cam" type="camera"><camera><horizontal_fov>0.85</horizontal_fov><image><width>640</width><height>480</height></image>
<clip><near>0.03</near><far>5</far></clip></camera><always_on>true</always_on><update_rate>30</update_rate>
<topic>/closeup_cam</topic></sensor></link></model>
'''
    return s+'</world></sdf>'

if __name__=="__main__":
    import argparse, os; ap=argparse.ArgumentParser()
    ap.add_argument('--seed',type=int,default=None)
    ap.add_argument('--cubes',type=int,default=None)
    ap.add_argument('--out',default='worlds/pickplace.sdf')
    a=ap.parse_args()
    env=dict(os.environ)
    if a.seed is not None: env["SEED"]=str(a.seed)
    if a.cubes is not None: env["CUBES"]=str(a.cubes)
    sc=sc_mod.Scenario(env)
    open(a.out,'w').write(world(sc.seed,sc.cubes,sc.belt_speed,sc))
    print("wrote",a.out)
