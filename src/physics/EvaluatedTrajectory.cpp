#include "bh/physics/EvaluatedTrajectory.h"

#include <algorithm>
#include <cmath>

namespace bh
{

namespace
{

inline double evalTableBranchU(
    const StandardOrbit &orb,
    double phiStart,
    bool reverseRead,
    double psi)
{
  // 内向き光線は標準軌道を順方向（phiStart + psi）、外向き光線は時間反転対称性により逆方向（phiStart - psi）に参照する
  const double phi = reverseRead ? (phiStart - psi) : (phiStart + psi);
  return orb.sampleUAtPhi(phi);
}

} // namespace

EvaluatedTrajectory EvaluatedTrajectory::makeTable(
    const StandardOrbit *lo,
    const StandardOrbit *hi,
    double t,
    bool useSingle,
    bool reverseRead,
    double phiStartLo,
    double phiStartHi,
    const Vec3 &e1,
    const Vec3 &e2)
{
  EvaluatedTrajectory traj;
  traj.model_ = TrajectoryModel::Table;
  traj.e1_ = e1;
  traj.e2_ = e2;
  traj.lo_ = lo;
  traj.hi_ = hi;
  traj.t_ = t;
  traj.useSingle_ = useSingle;
  traj.reverseRead_ = reverseRead;
  traj.phiStartLo_ = phiStartLo;
  traj.phiStartHi_ = phiStartHi;

  if (reverseRead)
  {
    // 外向き光線は時間反転対称性により、常に内向き区間 [0, periapsisIdx] を逆向きに読む
    traj.psiEndLo_ = phiStartLo;
    traj.psiEndHi_ = phiStartHi;
    traj.outcome_ = RayOutcome::Escaped;
    traj.uEnd_ = lo->u.front();

    const double duEndLo = -lo->duDphiStart;
    const double duEndHi = -hi->duDphiStart;
    if (useSingle)
    {
      const bool pickLo = (t < 0.5);
      traj.psiEnd_ = pickLo ? traj.psiEndLo_ : traj.psiEndHi_;
      traj.duDpsiEnd_ = pickLo ? duEndLo : duEndHi;
    }
    else
    {
      traj.psiEnd_ = traj.psiEndLo_ + t * (traj.psiEndHi_ - traj.psiEndLo_);
      traj.duDpsiEnd_ = duEndLo + t * (duEndHi - duEndLo);
    }
    return traj;
  }

  // 内向き光線
  traj.psiEndLo_ = std::max(0.0, lo->phiEnd - phiStartLo);
  traj.psiEndHi_ = std::max(0.0, hi->phiEnd - phiStartHi);

  if (useSingle)
  {
    const bool pickLo = (t < 0.5);
    const StandardOrbit *chosen = pickLo ? lo : hi;
    traj.outcome_ = chosen->outcome;
    traj.psiEnd_ = pickLo ? traj.psiEndLo_ : traj.psiEndHi_;
    traj.uEnd_ = chosen->uEnd;
    traj.duDpsiEnd_ = chosen->duDphiEnd;
  }
  else
  {
    traj.outcome_ = lo->outcome;
    traj.psiEnd_ = traj.psiEndLo_ + t * (traj.psiEndHi_ - traj.psiEndLo_);
    traj.uEnd_ = lo->uEnd + t * (hi->uEnd - lo->uEnd);
    traj.duDpsiEnd_ = lo->duDphiEnd + t * (hi->duDphiEnd - lo->duDphiEnd);
  }
  return traj;
}

EvaluatedTrajectory EvaluatedTrajectory::makeWeakField(
    double b,
    double rG,
    double uMin,
    double thetaStart,
    double thetaEnd,
    const Vec3 &e1,
    const Vec3 &e2)
{
  EvaluatedTrajectory traj;
  traj.model_ = TrajectoryModel::WeakField;
  traj.outcome_ = RayOutcome::Escaped;
  traj.e1_ = e1;
  traj.e2_ = e2;
  traj.wfB_ = b;
  traj.wfRG_ = rG;
  traj.wfThetaStart_ = thetaStart;
  traj.psiEnd_ = std::max(0.0, thetaEnd - thetaStart);
  traj.uEnd_ = uMin;

  const double sinEnd = std::sin(thetaEnd);
  const double cosEnd = std::cos(thetaEnd);
  traj.duDpsiEnd_ = -(1.0 / b) * sinEnd + (rG / (b * b)) * sinEnd * cosEnd;
  return traj;
}

bool EvaluatedTrajectory::evalU(double psi, double &outU) const
{
  if (model_ == TrajectoryModel::Fallback || psi < 0.0 || psi > psiEnd_)
  {
    return false;
  }

  if (model_ == TrajectoryModel::WeakField)
  {
    const double theta = wfThetaStart_ + psi;
    const double sinT = std::sin(theta);
    const double cosT = std::cos(theta);
    outU = (1.0 / wfB_) * cosT + (wfRG_ / (2.0 * wfB_ * wfB_)) * (1.0 + sinT * sinT);
    return true;
  }

  // Table モード
  if (useSingle_)
  {
    const bool pickLo = (t_ < 0.5);
    const StandardOrbit *chosen = pickLo ? lo_ : hi_;
    const double phiStart = pickLo ? phiStartLo_ : phiStartHi_;
    const double psiEndChosen = pickLo ? psiEndLo_ : psiEndHi_;
    if (psi > psiEndChosen)
    {
      return false;
    }
    outU = evalTableBranchU(*chosen, phiStart, reverseRead_, psi);
    return true;
  }

  const double minPsiEnd = std::min(psiEndLo_, psiEndHi_);
  if (psi <= minPsiEnd)
  {
    const double uLo = evalTableBranchU(*lo_, phiStartLo_, reverseRead_, psi);
    const double uHi = evalTableBranchU(*hi_, phiStartHi_, reverseRead_, psi);
    outU = uLo + t_ * (uHi - uLo);
    return true;
  }

  // 片方の軌道が先に終端に到達している場合、近い側が有効な間のみその値を使う
  const bool pickLo = (t_ < 0.5);
  const StandardOrbit *nearOrb = pickLo ? lo_ : hi_;
  const double nearPhiStart = pickLo ? phiStartLo_ : phiStartHi_;
  const double nearPsiEnd = pickLo ? psiEndLo_ : psiEndHi_;
  if (psi > nearPsiEnd)
  {
    return false;
  }
  outU = evalTableBranchU(*nearOrb, nearPhiStart, reverseRead_, psi);
  return true;
}

bool EvaluatedTrajectory::evalPosition(double psi, Vec3 &outPos) const
{
  double uVal = 0.0;
  if (!evalU(psi, uVal) || uVal <= 0.0)
  {
    return false;
  }
  const double r = 1.0 / uVal;
  outPos = r * (std::cos(psi) * e1_ + std::sin(psi) * e2_);
  return true;
}

Vec3 EvaluatedTrajectory::escapeDirection() const
{
  if (model_ == TrajectoryModel::Fallback || outcome_ != RayOutcome::Escaped || uEnd_ <= 0.0)
  {
    return Vec3(0.0, 0.0, 0.0);
  }

  const double cosEnd = std::cos(psiEnd_);
  const double sinEnd = std::sin(psiEnd_);
  const Vec3 eR = cosEnd * e1_ + sinEnd * e2_;
  const Vec3 ePsi = -sinEnd * e1_ + cosEnd * e2_;

  // dr/dpsi = -(1/u^2) * du/dpsi, r * e_psi との比より 1/r = u を掛けると:
  // d_out ∝ -(1/u_end) * (du/dpsi)_end * e_r + e_psi
  const Vec3 tangent = -(1.0 / uEnd_) * duDpsiEnd_ * eR + ePsi;
  return unitVector(tangent);
}

} // namespace bh
