// Delta Robot dynamic control + capped suction force (own implementation).
// Motor joints are real revolute joints driven by torque-limited PID (ki=0 => PD, #73)
// (1.40 N.m output-shaft limit = 0.52 holding x 3:1 x eta 0.90).
// Suction is a capped spring-damper wrench on the dynamic cube, never a weld.
// Issue #5 (Agent 2): model gravity/inertia feedforward (mirrors
// scripts/control.py constants), conditional-integration anti-windup,
// backlash approach bias (deadband itself unchanged), filtered desired
// velocity/acceleration (joint commands arrive as 50 ms steps; the raw
// finite difference spikes kd into saturation), per-phase logging.
#include <gz/sim/System.hh>
#include <gz/sim/Model.hh>
#include <gz/sim/Util.hh>
#include <gz/sim/components/Joint.hh>
#include <gz/sim/components/JointPosition.hh>
#include <gz/sim/components/JointVelocity.hh>
#include <gz/sim/components/JointForceCmd.hh>
#include <gz/sim/components/AngularVelocity.hh>
#include <gz/sim/components/ExternalWorldWrenchCmd.hh>
#include <gz/sim/components/Name.hh>
#include <gz/sim/components/ParentEntity.hh>
#include <gz/transport/Node.hh>
#include <gz/msgs/vector3d.pb.h>
#include <gz/msgs/stringmsg.pb.h>
#include <gz/msgs/boolean.pb.h>
#include <gz/plugin/Register.hh>
#include <fstream>
#include <iostream>
#include <cmath>
#include <mutex>
using namespace gz;
class DeltaControl : public sim::System,
  public sim::ISystemConfigure, public sim::ISystemPreUpdate {
 public:
  void Configure(const sim::Entity &e, const std::shared_ptr<const sdf::Element> &sdf,
                 sim::EntityComponentManager &ecm, sim::EventManager &) override {
    model_ = sim::Model(e);
    if (sdf->HasElement("q0")) {
      auto v = sdf->Get<math::Vector3d>("q0");
      // A non-finite q0 would poison integ_ exactly like a NaN command.
      if (std::isfinite(v.X()) && std::isfinite(v.Y()) &&
          std::isfinite(v.Z()))
        qdes_ = {v.X(), v.Y(), v.Z()};
      else
        std::cerr << "[DeltaControl] ignoring non-finite q0\n";
    }
    // Payload scenario (#6): gen_world emits these only for
    // non-default cube mass/size; defaults are the validated
    // 50 g / 8 N cap / 20 mm half-size.
    // Validate scenario params: NaN slips past comparisons and a
    // negative cap would flip the suction force direction. Invalid
    // values keep the validated defaults instead of breaking physics.
    auto positiveParam = [&](const char *name, double &dst) {
      if (!sdf->HasElement(name)) return;
      double v = sdf->Get<double>(name);
      if (std::isfinite(v) && v > 0) dst = v;
      else std::cerr << "[DeltaControl] ignoring invalid " << name
                     << "=" << v << ", keeping " << dst << "\n";
    };
    // PID-A (#73): gains SDF-configurable, defaults = validated PID
    // kp=8 kd=0.55 ki=1.2. PD comparison sets ki=0 (same kp/kd/ff/cap).
    // ki may be exactly 0, so it cannot use positiveParam.
    positiveParam("kp", kp_);
    positiveParam("kd", kd_);
    if (sdf->HasElement("ki")) {
      double v = sdf->Get<double>("ki");
      if (std::isfinite(v) && v >= 0) ki_ = v;
      else std::cerr << "[DeltaControl] ignoring invalid ki=" << v
                     << ", keeping " << ki_ << "\n";
    }
    std::cerr << "[DeltaControl] gains kp=" << kp_ << " kd=" << kd_
              << " ki=" << ki_ << (ki_ == 0 ? " (PD)" : " (PID)") << "\n";
    positiveParam("suction_mass", suctionMass_);
    // ROS2-prep r1 (#80): antispin/sealed_suction 0 disables (before
    // measurement); defaults on.
    auto flagParam = [&](const char *name, bool &dst) {
      if (!sdf->HasElement(name)) return;
      double v = sdf->Get<double>(name);
      if (std::isfinite(v)) dst = v != 0;
    };
    flagParam("antispin", antispin_);
    flagParam("sealed_suction", sealedSuction_);
    // Antispin retune (#118): coefficients SDF-configurable so the
    // double damping (#88 socket + #108 antispin) can be swept from
    // measured spin-decay evidence without recompiling. c/socket_c
    // may be exactly 0 (ablation), so they cannot use positiveParam.
    auto nonnegParam = [&](const char *name, double &dst) {
      if (!sdf->HasElement(name)) return;
      double v = sdf->Get<double>(name);
      if (std::isfinite(v) && v >= 0) dst = v;
      else std::cerr << "[DeltaControl] ignoring invalid " << name
                     << "=" << v << ", keeping " << dst << "\n";
    };
    positiveParam("antispin_k", antispinK_);
    nonnegParam("antispin_c", antispinC_);
    positiveParam("antispin_cap", antispinCap_);
    nonnegParam("socket_c", socketC_);
    std::cerr << "[DeltaControl] antispin=" << antispin_
              << " sealed_suction=" << sealedSuction_
              << " antispin_k=" << antispinK_ << " antispin_c=" << antispinC_
              << " antispin_cap=" << antispinCap_
              << " socket_c=" << socketC_ << "\n";
    positiveParam("suction_cap", suctionCap_);
    positiveParam("suction_half_size", suctionHalf_);
    node_.Subscribe("/delta/joint_cmd", &DeltaControl::OnCmd, this);
    // Joint-state feedback (#148): measured motor positions/velocities
    // for joint_state_broadcaster/bridge consumers. Vector3d mirrors
    // /delta/joint_cmd; dynamics unchanged (publish only).
    jointPosPub_ = node_.Advertise<msgs::Vector3d>("/delta/joint_position");
    jointVelPub_ = node_.Advertise<msgs::Vector3d>("/delta/joint_velocity");
    node_.Subscribe("/delta/suction", &DeltaControl::OnSuction, this);
    node_.Subscribe("/delta/phase", &DeltaControl::OnPhase, this);
    node_.Subscribe("/delta/estop", &DeltaControl::OnEstop, this);  // #153
    log_.open("results/control_log.csv");
    if (!log_)
      std::cerr << "[DeltaControl] cannot open results/control_log.csv; "
                   "continuing without control log\n";
    log_ << "t,q0,q1,q2,tau0,tau1,tau2,px,py,pz,suction,serr,closure_mm,"
            "phase,qdes0,qdes1,qdes2,track_err_rad,saturated,ff0,ff1,ff2,"
            "rod_twist_max_deg,cube_lat_mm,engaged,suction_force_n,"
            "spin0,spin1,spin2,spin3,spin4,spin5\n";
  }
  // E-stop (#153): latched. true halts motion+suction (zero torque,
  // integrator cleared, commands ignored); only explicit false resets.
  void OnEstop(const msgs::Boolean &m) {
    std::lock_guard<std::mutex> lk(mu_);
    estop_ = m.data();
    if (estop_) { suctionCube_.clear(); engaged_ = false; }
    std::cerr << "[DeltaControl] estop=" << estop_ << "\n";
  }
  void OnCmd(const msgs::Vector3d &m) {
    // Reject non-finite commands: a single NaN/inf would poison integ_
    // permanently (NaN survives std::clamp) and freeze control.
    if (!std::isfinite(m.x()) || !std::isfinite(m.y()) ||
        !std::isfinite(m.z())) return;
    std::lock_guard<std::mutex> lk(mu_); if (!estop_) qdes_ = {m.x(), m.y(), m.z()};
  }
  void OnSuction(const msgs::StringMsg &m) {
    std::lock_guard<std::mutex> lk(mu_); if (!estop_) { suctionCube_ = m.data(); engaged_ = false; }
  }
  void OnPhase(const msgs::StringMsg &m) {
    std::lock_guard<std::mutex> lk(mu_);
    phase_ = m.data();
    for (auto &c : phase_) if (c == ',' || c == '\n') c = ' ';
  }
  void PreUpdate(const sim::UpdateInfo &info, sim::EntityComponentManager &ecm) override {
    if (info.paused) return;
    double dt = std::chrono::duration<double>(info.dt).count();
    // Nominal physics step is 1 ms (world max_step_size). Clamp the dt
    // used for integrators/filters/finite differences so a pause, step
    // or reset spike cannot jump the integrator or velocity estimates;
    // normal seed runs (dt=0.001) are bit-identical.
    if (!std::isfinite(dt) || dt < 0) dt = 0;
    dt = std::min(dt, 0.01);
    double t = std::chrono::duration<double>(info.simTime).count();
    if (!init_) {
      for (int i = 0; i < 3; i++)
        joints_[i] = model_.JointByName(ecm, "motor" + std::to_string(i));
      platform_ = model_.LinkByName(ecm, "platform");
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 2; j++)
          rods_[i*2+j] = model_.LinkByName(ecm,
              "rod" + std::to_string(i) + "_" + std::to_string(j));
      // Fail safe until every entity exists (spawn delay or an SDF
      // rename): applying torque/wrenches through kNullEntity is
      // undefined, silently. Retry next step, warn once, apply nothing.
      bool missing = platform_ == sim::kNullEntity;
      for (auto e : joints_) missing |= e == sim::kNullEntity;
      for (auto e : rods_) missing |= e == sim::kNullEntity;
      if (missing) {
        if (!warnedMissing_) {
          warnedMissing_ = true;
          std::cerr << "[DeltaControl] motor/platform/rod entity not "
                       "found yet; holding zero torque until present\n";
        }
        return;
      }
      for (int i = 0; i < 3; i++) {
        if (!ecm.Component<sim::components::JointPosition>(joints_[i]))
          ecm.CreateComponent(joints_[i], sim::components::JointPosition());
        if (!ecm.Component<sim::components::JointVelocity>(joints_[i]))
          ecm.CreateComponent(joints_[i], sim::components::JointVelocity());
        if (!ecm.Component<sim::components::JointForceCmd>(joints_[i]))
          ecm.CreateComponent(joints_[i], sim::components::JointForceCmd());
      }
      qdesPrev_ = qdes_; init_ = true;
    }
    std::array<double,3> qdes; std::string cubeName, phase; bool estop;
    { std::lock_guard<std::mutex> lk(mu_);
      qdes = qdes_; cubeName = suctionCube_; phase = phase_; estop = estop_; }
    if (estop) { cubeName.clear(); integ_ = {0,0,0}; }
    std::array<double,3> q{}, qd{}, tau{}, ff{};
    double trackErr = 0; bool saturated = false;
    // Feedforward from the dynamic model masses (gen_world.py):
    // upper 0.112 kg COM at L1/2, 2 rods 0.019 kg, platform 0.055 kg,
    // cube 0.05 kg when suction is addressed. Gravity model gives
    // 0.143 N.m (no cube) / 0.164 N.m (cube) at q=0; the 0.136 residual
    // keeps the carrying total at the baseline-identified 0.30 N.m
    // (closure-spring/friction bias the rigid model does not capture),
    // instead of silently dropping it. Cap stays exactly 1.40 N.m.
    const double payload = cubeName.empty() ? 0.0 : 0.05;
    const double tipMass = 2*0.019 + (0.055 + payload) / 3.0;
    const double gravCoeff = 9.81 * (0.112*0.06495 + tipMass*0.1299) + 0.136;
    const double inertia = 0.0008 + 0.112*0.06495*0.06495
                         + tipMass*0.1299*0.1299;
    for (int i = 0; i < 3; i++) {
      auto jp = ecm.Component<sim::components::JointPosition>(joints_[i]);
      auto jv = ecm.Component<sim::components::JointVelocity>(joints_[i]);
      q[i] = (jp && !jp->Data().empty()) ? jp->Data()[0] : qdes[i];
      qd[i] = (jv && !jv->Data().empty()) ? jv->Data()[0] : 0.0;
      // Non-finite feedback (physics blow-up) must fail safe: NaN
      // survives std::clamp, so an unguarded tau would write NaN force
      // into the joint and poison the integrator permanently. Zero
      // torque this step, freeze filter/integrator state.
      if (!std::isfinite(q[i]) || !std::isfinite(qd[i])) {
        tau[i] = 0.0;
        if (auto *fc = ecm.Component<sim::components::JointForceCmd>(joints_[i]))
          fc->Data() = {0.0};
        continue;
      }
      trackErr = std::max(trackErr, std::abs(qdes[i] - q[i]));
      // Desired velocity/acceleration, low-pass filtered: commands are
      // published in 50 ms steps, so the raw difference is a 1 ms spike
      // that saturates the kd term without moving the arm faster.
      double alpha = dt > 0 ? dt / (dt + 0.03) : 0.0;
      double qdRaw = dt > 0 ? (qdes[i] - qdesPrev_[i]) / dt : 0.0;
      double qdPrev = qdDesFilt_[i];
      qdDesFilt_[i] += alpha * (qdRaw - qdDesFilt_[i]);
      double qddRaw = dt > 0 ? std::clamp((qdDesFilt_[i] - qdPrev) / dt,
                                          -40.0, 40.0) : 0.0;
      qddDesFilt_[i] += alpha * (qddRaw - qddDesFilt_[i]);
      // Backlash: bias the command half the deadband in the approach
      // direction; the physical deadband width is unchanged.
      if (qdDesFilt_[i] > 0.02) backlashDir_[i] = 1.0;
      else if (qdDesFilt_[i] < -0.02) backlashDir_[i] = -1.0;
      const double dead = 0.004;  // belt backlash deadband, rad at output shaft
      double err = (qdes[i] + backlashDir_[i] * dead / 2.0) - q[i];
      if (std::abs(err) < dead) err = 0; else err -= std::copysign(dead, err);
      ff[i] = -gravCoeff * std::cos(q[i]) + inertia * qddDesFilt_[i];
      double u = kp_ * err + kd_ * (qdDesFilt_[i] - qd[i])
               + ki_ * integ_[i] + ff[i];
      tau[i] = estop ? 0.0 : std::clamp(u, -1.40, 1.40);  // cap; estop zero
      if (tau[i] != u) saturated = true;
      // Conditional integration: freeze the integrator while saturated
      // in the direction of the error (anti-windup).
      if (!(tau[i] != u && err * u > 0))
        integ_[i] = std::clamp(integ_[i] + err * dt, -0.03, 0.03);
      if (auto *fc = ecm.Component<sim::components::JointForceCmd>(joints_[i]))
        fc->Data() = {tau[i]};
    }
    qdesPrev_ = qdes;
    // Publish measured feedback at 100 Hz sim time; skip non-finite
    // samples so consumers never receive NaN state (#148).
    if (t - lastJointState_ >= 0.01 &&
        std::isfinite(q[0]) && std::isfinite(q[1]) && std::isfinite(q[2]) &&
        std::isfinite(qd[0]) && std::isfinite(qd[1]) && std::isfinite(qd[2])) {
      lastJointState_ = t;
      msgs::Vector3d pos, vel;
      pos.set_x(q[0]); pos.set_y(q[1]); pos.set_z(q[2]);
      vel.set_x(qd[0]); vel.set_y(qd[1]); vel.set_z(qd[2]);
      jointPosPub_.Publish(pos);
      jointVelPub_.Publish(vel);
    }
    auto ppose = sim::worldPose(platform_, ecm);
    // ---- loop closure: rod platform-ends <-> platform attach points ----
    // gz-physics (DART/Bullet) drops loop-closing joints, so enforce the
    // six ball joints as stiff spring-damper constraint wrenches.
    {
      const double Rb=0.07465, Rp=0.0347, L2=0.3157, off=0.02835;
      const double phis[3]={1.5707963, 3.6651914, 5.7595865};
      math::Vector3d Fp = math::Vector3d::Zero, Tp = math::Vector3d::Zero;
      closureErr_ = 0; rodTwistMax_ = 0;
      for (int i = 0; i < 3; i++) {
        math::Vector3d u(std::cos(phis[i]), std::sin(phis[i]), 0);
        math::Vector3d t(-std::sin(phis[i]), std::cos(phis[i]), 0);
        for (int j = 0; j < 2; j++) {
          double sgn = j ? 1 : -1;
          auto rpose = sim::worldPose(rods_[i*2+j], ecm);
          // rod local +end: initial direction stored on first step
          if (!rodEndLocal_[i*2+j].has_value()) {
            math::Vector3d attach0 = math::Vector3d(0,0,0.3539) + Rp*u + sgn*off*t;
            rodEndLocal_[i*2+j] = rpose.Rot().Inverse().RotateVector(attach0 - rpose.Pos());
            prevRodEnd_[i*2+j] = attach0; prevAttach_[i*2+j] = attach0;
          }
          math::Vector3d rodEnd = rpose.Pos() + rpose.Rot().RotateVector(*rodEndLocal_[i*2+j]);
          math::Vector3d attach = ppose.Pos() + ppose.Rot().RotateVector(Rp*u + sgn*off*t);
          math::Vector3d err = attach - rodEnd;
          closureErr_ = std::max(closureErr_, err.Length());
          math::Vector3d vRod = dt>0 ? (rodEnd - *prevRodEnd_[i*2+j])/dt : math::Vector3d::Zero;
          math::Vector3d vAtt = dt>0 ? (attach - *prevAttach_[i*2+j])/dt : math::Vector3d::Zero;
          prevRodEnd_[i*2+j] = rodEnd; prevAttach_[i*2+j] = attach;
          math::Vector3d F = 5000.0*err + 4.0*(vAtt - vRod);
          if (!FiniteVec(F)) F = math::Vector3d::Zero;
          else if (F.Length() > 60.0) F = F.Normalized()*60.0;
          // Forearm spin (#80): ball joints + point wrench leave rod
          // rotation about its own axis unconstrained. Measure twist
          // of rod local X vs its initial direction (projected perp
          // to rod axis); anti-spin torque = -k*twist - c*omega_axis
          // about the axis (parallelogram pair keeps rods untwisted
          // on the real robot; this is that constraint, capped).
          math::Vector3d axis = rpose.Rot().RotateVector(
              rodEndLocal_[i*2+j]->Normalized());
          math::Vector3d xcur = rpose.Rot().RotateVector(
              math::Vector3d::UnitX);
          xcur -= axis * xcur.Dot(axis);
          if (!rodRefX_[i*2+j].has_value() && xcur.Length() > 1e-6)
            rodRefX_[i*2+j] = xcur.Normalized();
          double twist = 0;
          if (rodRefX_[i*2+j].has_value() && xcur.Length() > 1e-6) {
            math::Vector3d xn = xcur.Normalized();
            twist = std::atan2(axis.Dot(rodRefX_[i*2+j]->Cross(xn)),
                               rodRefX_[i*2+j]->Dot(xn));
            rodTwistMax_ = std::max(rodTwistMax_, std::abs(twist));
          }
          math::Vector3d antiSpin = math::Vector3d::Zero;
          if (antispin_) {
            double omegaAxis = 0;
            if (auto *av = ecm.Component<
                    sim::components::WorldAngularVelocity>(rods_[i*2+j]))
              omegaAxis = av->Data().Dot(axis);
            double tmag = std::clamp(-antispinK_ * twist - antispinC_ * omegaAxis,
                                     -antispinCap_, antispinCap_);
            antiSpin = axis * tmag;
          }
          // wrench on rod at its end, equal/opposite on platform
          msgs::Wrench w;
          w.mutable_force()->set_x(F.X()); w.mutable_force()->set_y(F.Y());
          w.mutable_force()->set_z(F.Z());
          math::Vector3d com = rpose.Pos() + rpose.Rot().RotateVector(*rodEndLocal_[i*2+j]*0.5);
          math::Vector3d Tr = (rodEnd - com).Cross(F) + antiSpin;
          // Forearm spin fix (#82): axial socket-friction damping.
          // Closure/elbow/gravity torques are all perpendicular to the
          // rod axis, so spin was an undamped DOF (#71 audit). Add
          // -c*(w.u)*u about the rod axis u only; transverse dynamics
          // untouched. c=1e-5 N.m.s/rad vs axial inertia 1e-6 kg.m2
          // decays spin with ~0.1 s time constant, like a real socket.
          {
            math::Vector3d axis = rodEnd - rpose.Pos();
            double spin = 0;
            if (axis.Length() > 1e-9) {
              axis = axis.Normalized();
              auto *av = ecm.Component<sim::components::AngularVelocity>(
                  rods_[i*2+j]);
              if (!av) {
                ecm.CreateComponent(rods_[i*2+j],
                    sim::components::AngularVelocity(math::Vector3d::Zero));
                av = ecm.Component<sim::components::AngularVelocity>(
                    rods_[i*2+j]);
              }
              if (av && FiniteVec(av->Data())) {
                spin = av->Data().Dot(axis);
                Tr += -socketC_ * spin * axis;
              }
            }
            rodSpin_[i*2+j] = spin;
          }
          w.mutable_torque()->set_x(Tr.X()); w.mutable_torque()->set_y(Tr.Y());
          w.mutable_torque()->set_z(Tr.Z());
          auto *cmd = ecm.Component<sim::components::ExternalWorldWrenchCmd>(rods_[i*2+j]);
          if (!cmd) ecm.CreateComponent(rods_[i*2+j], sim::components::ExternalWorldWrenchCmd(w));
          else cmd->Data() = w;
          Fp -= F; Tp -= (attach - ppose.Pos()).Cross(F);
        }
      }
      if (!FiniteVec(Fp)) Fp = math::Vector3d::Zero;
      if (!FiniteVec(Tp)) Tp = math::Vector3d::Zero;
      msgs::Wrench w;
      w.mutable_force()->set_x(Fp.X()); w.mutable_force()->set_y(Fp.Y());
      w.mutable_force()->set_z(Fp.Z());
      w.mutable_torque()->set_x(Tp.X()); w.mutable_torque()->set_y(Tp.Y());
      w.mutable_torque()->set_z(Tp.Z());
      auto *cmd = ecm.Component<sim::components::ExternalWorldWrenchCmd>(platform_);
      if (!cmd) ecm.CreateComponent(platform_, sim::components::ExternalWorldWrenchCmd(w));
      else cmd->Data() = w;
    }
    double serr = -1;
    if (!cubeName.empty()) {
      sim::Entity cube = sim::kNullEntity;
      ecm.Each<sim::components::Name, sim::components::ParentEntity>(
        [&](const sim::Entity &ent, const sim::components::Name *nm,
            const sim::components::ParentEntity *par) {
          if (nm->Data() == "link") {
            auto pn = ecm.Component<sim::components::Name>(par->Data());
            if (pn && pn->Data() == cubeName) cube = ent;
          }
          return true;
        });
      if (cube != sim::kNullEntity) {
        auto cpose = sim::worldPose(cube, ecm);
        math::Vector3d cup = ppose.Pos() + math::Vector3d(0, 0, -0.038);
        math::Vector3d target = cup - math::Vector3d(0, 0, suctionHalf_);
        math::Vector3d err = target - cpose.Pos();
        serr = err.Length();
        cubeLat_ = engaged_ ? std::hypot(err.X(), err.Y()) : -1;
        if (!engaged_ && serr < 0.028) engaged_ = true;
        if (engaged_) {
          math::Vector3d vel = prevCube_.has_value() && dt > 0
              ? (cpose.Pos() - *prevCube_) / dt : math::Vector3d::Zero;
          math::Vector3d velCup = prevTarget_.has_value() && dt > 0
              ? (target - *prevTarget_) / dt : math::Vector3d::Zero;
          // Sealed suction (#83): gravity feedforward + isotropic
          // 180 N/m spring, damping relative to the cup (not absolute
          // cube velocity, which caused carry lag c*v/k). The #108
          // lateral 900 N/m / 30 N.s/m stiffening is reverted: it was
          // merged without compile/seed evidence. sealed_suction flag
          // kept for run-script compatibility; both states now use
          // the evidenced 180/10 form. Force cap unchanged.
          (void)sealedSuction_;
          math::Vector3d F = math::Vector3d(0, 0, suctionMass_ * 9.81)
              + 180.0 * err + 10.0 * (velCup - vel);
          if (!FiniteVec(F)) F = math::Vector3d::Zero;
          else if (F.Length() > suctionCap_) F = F.Normalized() * suctionCap_;
          // tilt alignment torque (keep top face on cup), capped
          auto q = cpose.Rot();
          math::Vector3d up = q.RotateVector(math::Vector3d::UnitZ);
          math::Vector3d T = 0.35 * up.Cross(math::Vector3d::UnitZ);
          if (!FiniteVec(T)) T = math::Vector3d::Zero;
          else if (T.Length() > 0.06) T = T.Normalized() * 0.06;
          msgs::Wrench w;
          w.mutable_force()->set_x(F.X()); w.mutable_force()->set_y(F.Y());
          w.mutable_force()->set_z(F.Z());
          w.mutable_torque()->set_x(T.X()); w.mutable_torque()->set_y(T.Y());
          w.mutable_torque()->set_z(T.Z());
          auto *cmd = ecm.Component<sim::components::ExternalWorldWrenchCmd>(cube);
          if (!cmd) ecm.CreateComponent(cube, sim::components::ExternalWorldWrenchCmd(w));
          else cmd->Data() = w;
          suctionForce_ = F.Length();
        } else suctionForce_ = 0;
        prevCube_ = cpose.Pos(); prevTarget_ = target;
      } else { suctionForce_ = 0; prevTarget_.reset(); }
    } else { engaged_ = false; prevCube_.reset(); prevTarget_.reset();
             suctionForce_ = 0; cubeLat_ = -1; }
    if (t - lastLog_ >= 0.01) {
      lastLog_ = t;
      log_ << t << "," << q[0] << "," << q[1] << "," << q[2] << ","
           << tau[0] << "," << tau[1] << "," << tau[2] << ","
           << ppose.Pos().X() << "," << ppose.Pos().Y() << "," << ppose.Pos().Z()
           << "," << (cubeName.empty() ? 0 : 1) << "," << serr
           << "," << closureErr_*1000.0 << "," << phase
           << "," << qdes[0] << "," << qdes[1] << "," << qdes[2]
           << "," << trackErr << "," << (saturated ? 1 : 0)
           << "," << ff[0] << "," << ff[1] << "," << ff[2]
           << "," << rodTwistMax_ * 180.0 / M_PI
           << "," << (cubeLat_ < 0 ? -1 : cubeLat_ * 1000.0)
           << "," << (engaged_ ? 1 : 0) << "," << suctionForce_
           << "," << rodSpin_[0] << "," << rodSpin_[1] << "," << rodSpin_[2]
           << "," << rodSpin_[3] << "," << rodSpin_[4] << "," << rodSpin_[5]
           << "\n"; log_.flush();
    }
  }
 private:
  static bool FiniteVec(const math::Vector3d &v) {
    return std::isfinite(v.X()) && std::isfinite(v.Y()) &&
           std::isfinite(v.Z());
  }
  sim::Model model_{sim::kNullEntity};
  transport::Node node_;
  transport::Node::Publisher jointPosPub_, jointVelPub_;
  double lastJointState_{-1};
  std::mutex mu_;
  std::array<double,3> qdes_{0.24,0.24,0.24}, qdesPrev_{0.24,0.24,0.24}, integ_{0,0,0};
  std::array<double,3> qdDesFilt_{0,0,0}, qddDesFilt_{0,0,0}, backlashDir_{0,0,0};
  std::string phase_{"init"};
  std::array<sim::Entity,3> joints_{};
  sim::Entity platform_{sim::kNullEntity};
  std::array<sim::Entity,6> rods_{};
  std::array<std::optional<math::Vector3d>,6> rodEndLocal_, prevRodEnd_, prevAttach_, rodRefX_;
  double rodTwistMax_{0}, cubeLat_{-1};
  bool antispin_{true}, sealedSuction_{true};
  double antispinK_{0.01}, antispinC_{0.00019}, antispinCap_{0.02};
  double socketC_{1e-5};
  double closureErr_{0}; math::Vector3d dbgErr_;
  std::array<double,6> rodSpin_{};  // axial spin rad/s per rod (#82)
  std::string suctionCube_;
  bool init_{false}, engaged_{false}, warnedMissing_{false}, estop_{false};
  double suctionMass_{0.05}, suctionCap_{8.0}, suctionHalf_{0.020};
  double kp_{8.0}, kd_{0.55}, ki_{1.2};  // PID-A defaults (validated)
  std::optional<math::Vector3d> prevCube_, prevTarget_;
  double suctionForce_{0};
  double lastLog_{-1};
  std::ofstream log_;
};
GZ_ADD_PLUGIN(DeltaControl, sim::System,
              DeltaControl::ISystemConfigure, DeltaControl::ISystemPreUpdate)
