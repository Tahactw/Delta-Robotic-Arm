// PickPlace system: kinematic robot link poses (exact IK from Python),
// physical conveyor surface velocity, physical suction force on cubes.
// Cubes/boxes/belt contact are full Bullet physics; robot links are
// kinematic because Bullet universal joints lock the closed delta loop
// (measured in prior work). Suction = capped spring-damper wrench +
// gravity compensation applied to the dynamic cube; release = force off.
//
// Wobble fix (2026-12-22): the carried cube oscillated under the cup.
// Causes in v1: (1) angular damping torque -0.01*avel on a cube with
// I=8e-6 kg m^2 is an explicit-integration instability at dt=4 ms
// (c*dt/I = 5, angular velocity sign-flips and amplifies each step);
// (2) cup velocity was a finite difference over one physics step, but
// poses arrive at 60 Hz while physics runs at 250 Hz, so the
// feedforward was a 4x velocity spike for one step then zero -- pulsed
// forcing at the publish rate; (3) no alignment torque, so nothing
// kept the cube face flat against the cup. Fix: cup pose is
// extrapolated between publishes with a low-pass velocity/acceleration
// estimate, linear PD is near-critically damped with a soft-seal ->
// firm-hold gain ramp, and a seal alignment torque (yaw preserved,
// roll/pitch -> 0) with gains scaled by the cube inertia. Still a
// force model: cube stays dynamic, can slip, release = force off.
// (4) the DART physics system does not populate the LinearVelocity /
// AngularVelocity components (verified: they read exactly zero while
// the cube moves), so the v1/v2 damping terms were dead -- an
// undamped spring. Cube velocity is now estimated in-plugin from
// pose finite differences at physics rate, low-pass filtered.
#include <gz/sim/System.hh>
#include <gz/sim/EntityComponentManager.hh>
#include <gz/sim/components/Pose.hh>
#include <gz/sim/components/Name.hh>
#include <gz/sim/components/Link.hh>
#include <gz/sim/components/LinearVelocity.hh>
#include <gz/sim/components/LinearVelocityCmd.hh>
#include <gz/sim/components/AngularVelocityCmd.hh>
#include <gz/sim/components/JointVelocityCmd.hh>
#include <gz/sim/components/JointPosition.hh>
#include <gz/sim/components/JointVelocity.hh>
#include <gz/sim/components/JointForceCmd.hh>
#include <gz/sim/components/AngularVelocity.hh>
#include <gz/sim/components/ExternalWorldWrenchCmd.hh>
#include <gz/transport/Node.hh>
#include <gz/msgs/pose_v.pb.h>
#include <gz/msgs/stringmsg.pb.h>
#include <gz/msgs/empty.pb.h>
#include <gz/plugin/Register.hh>
#include <gz/math/Pose3.hh>
#include <mutex>
#include <map>
#include <string>
#include <iostream>
#include <cmath>

using namespace gz;
using namespace gz::sim;

class PickPlace : public System, public ISystemConfigure, public ISystemPreUpdate
{
  public: void Configure(const Entity &,
      const std::shared_ptr<const sdf::Element> &_sdf,
      EntityComponentManager &, EventManager &) override
  {
    if (_sdf->HasElement("belt_speed"))
      this->beltSpeed = _sdf->Get<double>("belt_speed");
    this->node.Subscribe("/delta/link_poses", &PickPlace::OnPoses, this);
    this->node.Subscribe("/delta/suction", &PickPlace::OnSuction, this);
    for (int i = 0; i < 6; ++i)
    {
      this->attachPub[i] = this->node.Advertise<msgs::Empty>(
          "/suction/cube_" + std::to_string(i) + "/attach");
      this->detachPub[i] = this->node.Advertise<msgs::Empty>(
          "/suction/cube_" + std::to_string(i) + "/detach");
    }
    std::cerr << "[PickPlace] belt_speed=" << this->beltSpeed << "\n";
  }

  void OnPoses(const msgs::Pose_V &_msg)
  {
    std::lock_guard<std::mutex> lock(this->mutex);
    for (auto &p : _msg.pose())
      this->cmdPoses[p.name()] = math::Pose3d(
          p.position().x(), p.position().y(), p.position().z(),
          p.orientation().w(), p.orientation().x(),
          p.orientation().y(), p.orientation().z());
  }
  void OnSuction(const msgs::StringMsg &_msg)
  {
    std::lock_guard<std::mutex> lock(this->mutex);
    this->suctionCmd = _msg.data();   // "on" / "off"
  }

  Entity Find(EntityComponentManager &_ecm, const std::string &_name)
  {
    auto it = this->entities.find(_name);
    if (it != this->entities.end()) return it->second;
    auto eo = _ecm.EntityByName(_name);
    Entity e = eo ? *eo : kNullEntity;
    if (e != kNullEntity) this->entities[_name] = e;
    return e;
  }
  // child link entity of a model (first link)
  Entity LinkOf(EntityComponentManager &_ecm, const std::string &_model)
  {
    std::string key = _model + "/link";
    auto it = this->entities.find(key);
    if (it != this->entities.end()) return it->second;
    Entity m = this->Find(_ecm, _model);
    if (m == kNullEntity) return kNullEntity;
    for (Entity child : _ecm.Descendants(m))
    {
      if (_ecm.Component<components::Link>(child))
      {
        this->entities[key] = child;
        return child;
      }
    }
    return kNullEntity;
  }
  math::Pose3d WorldPose(EntityComponentManager &_ecm, Entity _e)
  {
    auto *c = _ecm.Component<components::Pose>(_e);
    return c ? c->Data() : math::Pose3d();
  }
  void SetPose(EntityComponentManager &_ecm, Entity _e, const math::Pose3d &_p)
  {
    auto *c = _ecm.Component<components::Pose>(_e);
    if (c) { *c = components::Pose(_p); }
    else _ecm.CreateComponent(_e, components::Pose(_p));
    _ecm.SetChanged(_e, components::Pose::typeId, ComponentState::OneTimeChange);
  }

  public: void PreUpdate(const UpdateInfo &_info,
      EntityComponentManager &_ecm) override
  {
    double t = std::chrono::duration<double>(_info.simTime).count();
    double dt = std::chrono::duration<double>(_info.dt).count();
    std::map<std::string, math::Pose3d> poses;
    std::string suction;
    {
      std::lock_guard<std::mutex> lock(this->mutex);
      poses = this->cmdPoses;
      suction = this->suctionCmd;
      this->suctionCmd.clear();
    }
    // robot link poses (kinematic, exact IK)
    for (auto &kv : poses)
    {
      Entity e = this->Find(_ecm, kv.first);
      if (e != kNullEntity) this->SetPose(_ecm, e, kv.second);
    }
    // conveyor: hold belt pose, set surface velocity so friction drags cubes
    // rollers rotate (visual)
    double ang = -this->beltSpeed / 0.014 * t;
    for (int i = 0; i < 42; ++i)
    {
      Entity r = this->Find(_ecm, "roller_" + std::to_string(i));
      if (r == kNullEntity) continue;
      auto p = this->WorldPose(_ecm, r);
      this->SetPose(_ecm, r, math::Pose3d(p.Pos(),
          math::Quaterniond(math::Vector3d(1.5708, 0, 0)) *
          math::Quaterniond(math::Vector3d(0, 0, ang))));
    }
    // suction attach: nearest cube to cup tip
    auto effIt = poses.find("end_effector");
    math::Vector3d cupTip(0, 0, -10);
    if (effIt != poses.end())
      cupTip = effIt->second.Pos() + math::Vector3d(0, 0, -0.050);
    // Smooth cup state: detect a fresh pose publish, estimate cup
    // velocity/acceleration over the publish interval (not one physics
    // step), low-pass both, then extrapolate the cup between publishes
    // so the suction target moves continuously at physics rate.
    math::Vector3d cupSmooth = cupTip;
    if (effIt != poses.end())
    {
      if (this->lastCmdT < 0)
      {
        this->lastCmdCup = cupTip; this->lastCmdT = t;
      }
      else if ((cupTip - this->lastCmdCup).Length() > 1e-9)
      {
        double dtPose = t - this->lastCmdT;
        if (dtPose > 1e-4)
        {
          math::Vector3d velRaw = (cupTip - this->lastCmdCup) / dtPose;
          if (velRaw.Length() > 1.0) velRaw = velRaw.Normalized() * 1.0;
          double aV = dtPose / (dtPose + 0.030);
          this->cupVelFilt += aV * (velRaw - this->cupVelFilt);
          if (this->haveVelRaw)
          {
            math::Vector3d accRaw = (velRaw - this->prevVelRaw) / dtPose;
            if (accRaw.Length() > 20.0) accRaw = accRaw.Normalized() * 20.0;
            double aA = dtPose / (dtPose + 0.080);
            this->cupAccFilt += aA * (accRaw - this->cupAccFilt);
          }
          this->prevVelRaw = velRaw; this->haveVelRaw = true;
        }
        this->lastCmdCup = cupTip; this->lastCmdT = t;
      }
      double ahead = std::min(t - this->lastCmdT, 0.025);
      cupSmooth = this->lastCmdCup + this->cupVelFilt * ahead;
    }
    if (suction.rfind("on", 0) == 0 && this->attached == kNullEntity)
    {
      double best = 0.030;
      std::string want = suction.size() > 3 ? suction.substr(3) : "";
      for (int i = 0; i < 12; ++i)
        for (auto color : {"red", "green", "blue"}) { if (!want.empty() && want != color) continue;
        {
          std::string name = "cube_" + std::to_string(i) + "_" + color;
          Entity link = this->LinkOf(_ecm, name);
          if (link == kNullEntity) continue;
          auto p = this->WorldPose(_ecm, this->Find(_ecm, name));
          double d = (p.Pos() + math::Vector3d(0,0,0.016) - cupTip).Length();
          if (d < best) { best = d; this->attached = link; this->attachedName = name; }
        } }
      if (this->attached != kNullEntity)
      {
        this->attachT = t;
        this->prevCubeT = -1;
        this->cubeVelFilt = math::Vector3d::Zero;
        this->cubeAvelFilt = math::Vector3d::Zero;
        auto cp = this->WorldPose(_ecm, this->Find(_ecm, this->attachedName));
        double yaw = cp.Rot().Yaw();
        this->desRot = math::Quaterniond(math::Vector3d(0, 0, yaw));
        int idx = this->attachedName[5] - '0';
        msgs::Empty e; this->attachPub[idx].Publish(e);
      }
      std::cerr << "[PickPlace] cup=" << cupTip << " best=" << best << " ";
      std::cerr << "[PickPlace] suction on -> "
                << (this->attached == kNullEntity ? "none" : this->attachedName)
                << " t=" << t << "\n";
    }
    if (suction == "off")
    {
      if (!this->attachedName.empty())
      {
        int idx = this->attachedName[5] - '0';
        msgs::Empty e; this->detachPub[idx].Publish(e);
      }
      std::cerr << "[PickPlace] suction off (" << this->attachedName
                << ") t=" << t << "\n";
      this->attached = kNullEntity;
      this->attachedName.clear();
    }
    // suction force: two-phase (soft seal -> firm hold) near-critically
    // damped spring-damper + cup velocity/acceleration feedforward +
    // gravity compensation; seal alignment torque keeps the cube face
    // flat (yaw as grasped, roll/pitch driven to zero).
    if (this->attached != kNullEntity && effIt != poses.end())
    {
      Entity model = this->Find(_ecm, this->attachedName);
      auto p = this->WorldPose(_ecm, model);
      math::Vector3d target = cupSmooth - math::Vector3d(0, 0, 0.016);
      math::Vector3d err = target - p.Pos();
      // Estimate cube velocity from pose differences (the velocity
      // components are not populated by the DART physics system).
      if (this->prevCubeT >= 0 && t > this->prevCubeT)
      {
        double cdt = t - this->prevCubeT;
        double alpha = cdt / (cdt + 0.015);
        math::Vector3d velRaw = (p.Pos() - this->prevCubePos) / cdt;
        if (velRaw.Length() > 3.0) velRaw = velRaw.Normalized() * 3.0;
        this->cubeVelFilt += alpha * (velRaw - this->cubeVelFilt);
        math::Quaterniond dq = p.Rot() * this->prevCubeRot.Inverse();
        if (dq.W() < 0) dq = math::Quaterniond(-dq.W(), -dq.X(),
                                               -dq.Y(), -dq.Z());
        double dw = std::min(std::max(dq.W(), -1.0), 1.0);
        double dang = 2.0 * std::acos(dw);
        double ds = std::sqrt(std::max(1.0 - dw * dw, 1e-12));
        math::Vector3d avelRaw = (dang < 1e-9)
            ? math::Vector3d::Zero
            : math::Vector3d(dq.X(), dq.Y(), dq.Z()) * (dang / ds / cdt);
        if (avelRaw.Length() > 30.0) avelRaw = avelRaw.Normalized() * 30.0;
        this->cubeAvelFilt += alpha * (avelRaw - this->cubeAvelFilt);
      }
      this->prevCubePos = p.Pos();
      this->prevCubeRot = p.Rot();
      this->prevCubeT = t;
      math::Vector3d vel = this->cubeVelFilt;
      math::Vector3d avel = this->cubeAvelFilt;
      const double mass = 0.05, inertia = 8e-6;
      // gain ramp: seal (soft, zeta~1.2) -> hold (firm, zeta~1.15)
      double age = (this->attachT >= 0) ? (t - this->attachT) : 1.0;
      double u = std::min(std::max((age - 0.12) / 0.35, 0.0), 1.0);
      double ramp = u * u * (3.0 - 2.0 * u);          // smoothstep
      double kp  = 500.0  + ramp * 1100.0;             // -> 1600 1/s^2
      double kd  = 55.0   + ramp * 37.0;               // -> 92 1/s
      double kpA = 400.0  + ramp * 800.0;              // -> 1200 1/s^2
      double kdA = 50.0   + ramp * 30.0;               // -> 80 1/s
      math::Vector3d F = mass * (kp * err
                                 + kd * (this->cupVelFilt - vel)
                                 + this->cupAccFilt
                                 + math::Vector3d(0, 0, 9.81));
      if (F.Length() > 8.0) F = F.Normalized() * 8.0;
      // alignment error: axis-angle of desRot * curRot^-1 (world frame)
      math::Quaterniond qErr = this->desRot * p.Rot().Inverse();
      if (qErr.W() < 0) qErr = math::Quaterniond(-qErr.W(), -qErr.X(),
                                                 -qErr.Y(), -qErr.Z());
      double w = std::min(std::max(qErr.W(), -1.0), 1.0);
      double ang = 2.0 * std::acos(w);
      double sHalf = std::sqrt(std::max(1.0 - w * w, 1e-12));
      math::Vector3d errVec = (ang < 1e-6)
          ? math::Vector3d::Zero
          : math::Vector3d(qErr.X(), qErr.Y(), qErr.Z()) * (ang / sHalf);
      math::Vector3d T = inertia * (kpA * errVec - kdA * avel);
      if (T.Length() > 0.02) T = T.Normalized() * 0.02;
      msgs::Wrench wr;
      wr.mutable_force()->set_x(F.X());
      wr.mutable_force()->set_y(F.Y());
      wr.mutable_force()->set_z(F.Z());
      wr.mutable_torque()->set_x(T.X());
      wr.mutable_torque()->set_y(T.Y());
      wr.mutable_torque()->set_z(T.Z());
      auto *wc = _ecm.Component<components::ExternalWorldWrenchCmd>(this->attached);
      if (wc) *wc = components::ExternalWorldWrenchCmd(wr);
      else _ecm.CreateComponent(this->attached,
                                components::ExternalWorldWrenchCmd(wr));
      _ecm.SetChanged(this->attached,
          components::ExternalWorldWrenchCmd::typeId,
          ComponentState::OneTimeChange);
      if (std::getenv("PP_DEBUG") && t - this->lastDbg > 0.1)
      {
        this->lastDbg = t;
        std::cerr << "[dbg] t=" << t << " err=" << err << " vel=" << vel
                  << " avel=" << avel << " cupVel=" << this->cupVelFilt
                  << " F=" << F << "\n";
      }
    }
    if (effIt != poses.end()) { this->prevCup = cupTip; this->prevT = t; }
    (void)dt;
  }

  private: transport::Node node;
  private: std::mutex mutex;
  private: std::map<std::string, math::Pose3d> cmdPoses;
  private: std::map<std::string, Entity> entities;
  private: std::string suctionCmd;
  private: double beltSpeed = 0.04;
  private: Entity attached = kNullEntity;
  private: std::string attachedName;
  private: bool dbgDone = false;
  private: transport::Node::Publisher attachPub[6];
  private: transport::Node::Publisher detachPub[6];
  private: math::Vector3d prevCup;
  private: double prevT = -1;
  // smoothed cup state (pose publishes at 60 Hz, physics at 250 Hz)
  private: math::Vector3d lastCmdCup;
  private: double lastCmdT = -1;
  private: math::Vector3d cupVelFilt = math::Vector3d::Zero;
  private: math::Vector3d cupAccFilt = math::Vector3d::Zero;
  private: math::Vector3d prevVelRaw = math::Vector3d::Zero;
  private: bool haveVelRaw = false;
  private: double attachT = -1;
  private: double lastDbg = -1;
  // cube velocity estimate (velocity components read zero under DART)
  private: math::Vector3d prevCubePos;
  private: math::Quaterniond prevCubeRot;
  private: double prevCubeT = -1;
  private: math::Vector3d cubeVelFilt = math::Vector3d::Zero;
  private: math::Vector3d cubeAvelFilt = math::Vector3d::Zero;
  private: math::Quaterniond desRot;  // yaw-only seal orientation
};

GZ_ADD_PLUGIN(PickPlace, System, PickPlace::ISystemConfigure,
              PickPlace::ISystemPreUpdate)
GZ_ADD_PLUGIN_ALIAS(PickPlace, "PickPlace")
