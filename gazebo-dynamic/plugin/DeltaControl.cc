// Delta Robot dynamic control + capped suction force (own implementation).
// Motor joints are real revolute joints driven by torque-limited PD
// (1.40 N.m output-shaft limit = 0.52 holding x 3:1 x eta 0.90).
// Suction is a capped spring-damper wrench on the dynamic cube, never a weld.
#include <gz/sim/System.hh>
#include <gz/sim/Model.hh>
#include <gz/sim/Util.hh>
#include <gz/sim/components/Joint.hh>
#include <gz/sim/components/JointPosition.hh>
#include <gz/sim/components/JointVelocity.hh>
#include <gz/sim/components/JointForceCmd.hh>
#include <gz/sim/components/ExternalWorldWrenchCmd.hh>
#include <gz/sim/components/Name.hh>
#include <gz/sim/components/ParentEntity.hh>
#include <gz/transport/Node.hh>
#include <gz/msgs/vector3d.pb.h>
#include <gz/msgs/stringmsg.pb.h>
#include <gz/plugin/Register.hh>
#include <fstream>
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
      auto v = sdf->Get<math::Vector3d>("q0"); qdes_ = {v.X(), v.Y(), v.Z()};
    }
    node_.Subscribe("/delta/joint_cmd", &DeltaControl::OnCmd, this);
    node_.Subscribe("/delta/suction", &DeltaControl::OnSuction, this);
    log_.open("results/control_log.csv");
    log_ << "t,q0,q1,q2,tau0,tau1,tau2,px,py,pz,suction,serr,closure_mm\n";
  }
  void OnCmd(const msgs::Vector3d &m) {
    // Reject non-finite commands: a single NaN/inf would poison integ_
    // permanently (NaN survives std::clamp) and freeze control.
    if (!std::isfinite(m.x()) || !std::isfinite(m.y()) ||
        !std::isfinite(m.z())) return;
    std::lock_guard<std::mutex> lk(mu_); qdes_ = {m.x(), m.y(), m.z()};
  }
  void OnSuction(const msgs::StringMsg &m) {
    std::lock_guard<std::mutex> lk(mu_); suctionCube_ = m.data(); engaged_ = false;
  }
  void PreUpdate(const sim::UpdateInfo &info, sim::EntityComponentManager &ecm) override {
    if (info.paused) return;
    double dt = std::chrono::duration<double>(info.dt).count();
    double t = std::chrono::duration<double>(info.simTime).count();
    if (!init_) {
      for (int i = 0; i < 3; i++) {
        joints_[i] = model_.JointByName(ecm, "motor" + std::to_string(i));
        if (!ecm.Component<sim::components::JointPosition>(joints_[i]))
          ecm.CreateComponent(joints_[i], sim::components::JointPosition());
        if (!ecm.Component<sim::components::JointVelocity>(joints_[i]))
          ecm.CreateComponent(joints_[i], sim::components::JointVelocity());
        if (!ecm.Component<sim::components::JointForceCmd>(joints_[i]))
          ecm.CreateComponent(joints_[i], sim::components::JointForceCmd());
      }
      platform_ = model_.LinkByName(ecm, "platform");
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 2; j++)
          rods_[i*2+j] = model_.LinkByName(ecm,
              "rod" + std::to_string(i) + "_" + std::to_string(j));
      qdesPrev_ = qdes_; init_ = true;
    }
    std::array<double,3> qdes; std::string cubeName;
    { std::lock_guard<std::mutex> lk(mu_); qdes = qdes_; cubeName = suctionCube_; }
    std::array<double,3> q{}, qd{}, tau{};
    for (int i = 0; i < 3; i++) {
      auto jp = ecm.Component<sim::components::JointPosition>(joints_[i]);
      auto jv = ecm.Component<sim::components::JointVelocity>(joints_[i]);
      q[i] = (jp && !jp->Data().empty()) ? jp->Data()[0] : qdes[i];
      qd[i] = (jv && !jv->Data().empty()) ? jv->Data()[0] : 0.0;
      double err = qdes[i] - q[i];
      const double dead = 0.004;  // belt backlash deadband, rad at output shaft
      if (std::abs(err) < dead) err = 0; else err -= std::copysign(dead, err);
      integ_[i] = std::clamp(integ_[i] + err * dt, -0.03, 0.03);
      double qdDes = dt > 0 ? (qdes[i] - qdesPrev_[i]) / dt : 0.0;
      double u = 8.0 * err + 0.55 * (qdDes - qd[i]) + 1.2 * integ_[i] - 0.30 * std::cos(q[i]);
      tau[i] = std::clamp(u, -1.40, 1.40);   // hard output-torque limit
      if (auto *fc = ecm.Component<sim::components::JointForceCmd>(joints_[i]))
        fc->Data() = {tau[i]};
    }
    qdesPrev_ = qdes;
    auto ppose = sim::worldPose(platform_, ecm);
    // ---- loop closure: rod platform-ends <-> platform attach points ----
    // gz-physics (DART/Bullet) drops loop-closing joints, so enforce the
    // six ball joints as stiff spring-damper constraint wrenches.
    {
      const double Rb=0.07465, Rp=0.0347, L2=0.3157, off=0.02835;
      const double phis[3]={1.5707963, 3.6651914, 5.7595865};
      math::Vector3d Fp = math::Vector3d::Zero, Tp = math::Vector3d::Zero;
      closureErr_ = 0;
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
          if (F.Length() > 60.0) F = F.Normalized()*60.0;
          // wrench on rod at its end, equal/opposite on platform
          msgs::Wrench w;
          w.mutable_force()->set_x(F.X()); w.mutable_force()->set_y(F.Y());
          w.mutable_force()->set_z(F.Z());
          math::Vector3d com = rpose.Pos() + rpose.Rot().RotateVector(*rodEndLocal_[i*2+j]*0.5);
          math::Vector3d Tr = (rodEnd - com).Cross(F);
          w.mutable_torque()->set_x(Tr.X()); w.mutable_torque()->set_y(Tr.Y());
          w.mutable_torque()->set_z(Tr.Z());
          auto *cmd = ecm.Component<sim::components::ExternalWorldWrenchCmd>(rods_[i*2+j]);
          if (!cmd) ecm.CreateComponent(rods_[i*2+j], sim::components::ExternalWorldWrenchCmd(w));
          else cmd->Data() = w;
          Fp -= F; Tp -= (attach - ppose.Pos()).Cross(F);
        }
      }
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
        math::Vector3d target = cup - math::Vector3d(0, 0, 0.020);
        math::Vector3d err = target - cpose.Pos();
        serr = err.Length();
        if (!engaged_ && serr < 0.028) engaged_ = true;
        if (engaged_) {
          math::Vector3d vel = prevCube_.has_value() && dt > 0
              ? (cpose.Pos() - *prevCube_) / dt : math::Vector3d::Zero;
          // 50 g cube: gravity comp + spring-damper, force capped at 18 N
          math::Vector3d F = math::Vector3d(0, 0, 0.05 * 9.81) + 180.0 * err - 10.0 * vel;
          if (F.Length() > 8.0) F = F.Normalized() * 8.0;
          // tilt alignment torque (keep top face on cup), capped
          auto q = cpose.Rot();
          math::Vector3d up = q.RotateVector(math::Vector3d::UnitZ);
          math::Vector3d T = 0.35 * up.Cross(math::Vector3d::UnitZ);
          if (T.Length() > 0.06) T = T.Normalized() * 0.06;
          msgs::Wrench w;
          w.mutable_force()->set_x(F.X()); w.mutable_force()->set_y(F.Y());
          w.mutable_force()->set_z(F.Z());
          w.mutable_torque()->set_x(T.X()); w.mutable_torque()->set_y(T.Y());
          w.mutable_torque()->set_z(T.Z());
          auto *cmd = ecm.Component<sim::components::ExternalWorldWrenchCmd>(cube);
          if (!cmd) ecm.CreateComponent(cube, sim::components::ExternalWorldWrenchCmd(w));
          else cmd->Data() = w;
        }
        prevCube_ = cpose.Pos();
      }
    } else { engaged_ = false; prevCube_.reset(); }
    if (t - lastLog_ >= 0.01) {
      lastLog_ = t;
      log_ << t << "," << q[0] << "," << q[1] << "," << q[2] << ","
           << tau[0] << "," << tau[1] << "," << tau[2] << ","
           << ppose.Pos().X() << "," << ppose.Pos().Y() << "," << ppose.Pos().Z()
           << "," << (cubeName.empty() ? 0 : 1) << "," << serr
           << "," << closureErr_*1000.0 << "\n"; log_.flush();
    }
  }
 private:
  sim::Model model_{sim::kNullEntity};
  transport::Node node_;
  std::mutex mu_;
  std::array<double,3> qdes_{0.24,0.24,0.24}, qdesPrev_{0.24,0.24,0.24}, integ_{0,0,0};
  std::array<sim::Entity,3> joints_{};
  sim::Entity platform_{sim::kNullEntity};
  std::array<sim::Entity,6> rods_{};
  std::array<std::optional<math::Vector3d>,6> rodEndLocal_, prevRodEnd_, prevAttach_;
  double closureErr_{0}; math::Vector3d dbgErr_;
  std::string suctionCube_;
  bool init_{false}, engaged_{false};
  std::optional<math::Vector3d> prevCube_;
  double lastLog_{-1};
  std::ofstream log_;
};
GZ_ADD_PLUGIN(DeltaControl, sim::System,
              DeltaControl::ISystemConfigure, DeltaControl::ISystemPreUpdate)
