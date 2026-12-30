#include "bh/physics/EvaluatedTrajectory.h"

#include <algorithm>
#include <cmath>

namespace bh
{

namespace
{

inline double evalTableBranchU(
    const StandardOrbit &orb,
    double startAngle,
    bool reverseRead,
    double travelAngle)
{
  // 内向き光線は標準軌道を順方向（startAngle + travelAngle）、
  // 外向き光線は時間反転対称性により逆方向（startAngle - travelAngle）に参照する
  const double orbitAngle = reverseRead ? (startAngle - travelAngle) : (startAngle + travelAngle);
  return orb.sampleUAtAngle(orbitAngle);
}

} // namespace

EvaluatedTrajectory EvaluatedTrajectory::makeTable(
    const StandardOrbit *lo,
    const StandardOrbit *hi,
    double t,
    bool useSingle,
    bool reverseRead,
    double startAngleLo,
    double startAngleHi,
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
  traj.startAngleLo_ = startAngleLo;
  traj.startAngleHi_ = startAngleHi;

  if (reverseRead)
  {
    // 外向き光線は時間反転対称性により、常に内向き区間 [0, periapsisIdx] を逆向きに読む
    traj.maxTravelAngleLo_ = startAngleLo;
    traj.maxTravelAngleHi_ = startAngleHi;
    traj.outcome_ = RayOutcome::Escaped;
    traj.uEnd_ = lo->u.front();

    const double uDerivEndLo = -lo->uDerivStart;
    const double uDerivEndHi = -hi->uDerivStart;
    if (useSingle)
    {
      const bool pickLo = (t < 0.5);
      traj.maxTravelAngle_ = pickLo ? traj.maxTravelAngleLo_ : traj.maxTravelAngleHi_;
      traj.uDerivEnd_ = pickLo ? uDerivEndLo : uDerivEndHi;
    }
    else
    {
      traj.maxTravelAngle_ = traj.maxTravelAngleLo_ + t * (traj.maxTravelAngleHi_ - traj.maxTravelAngleLo_);
      traj.uDerivEnd_ = uDerivEndLo + t * (uDerivEndHi - uDerivEndLo);
    }
    return traj;
  }

  // 内向き光線
  traj.maxTravelAngleLo_ = std::max(0.0, lo->endAngle - startAngleLo);
  traj.maxTravelAngleHi_ = std::max(0.0, hi->endAngle - startAngleHi);

  if (useSingle)
  {
    const bool pickLo = (t < 0.5);
    const StandardOrbit *chosen = pickLo ? lo : hi;
    traj.outcome_ = chosen->outcome;
    traj.maxTravelAngle_ = pickLo ? traj.maxTravelAngleLo_ : traj.maxTravelAngleHi_;
    traj.uEnd_ = chosen->uEnd;
    traj.uDerivEnd_ = chosen->uDerivEnd;
  }
  else
  {
    traj.outcome_ = lo->outcome;
    traj.maxTravelAngle_ = traj.maxTravelAngleLo_ + t * (traj.maxTravelAngleHi_ - traj.maxTravelAngleLo_);
    traj.uEnd_ = lo->uEnd + t * (hi->uEnd - lo->uEnd);
    traj.uDerivEnd_ = lo->uDerivEnd + t * (hi->uDerivEnd - lo->uDerivEnd);
  }
  return traj;
}

EvaluatedTrajectory EvaluatedTrajectory::makeWeakField(
    double b,
    double rG,
    double uMin,
    double anomalyStart,
    double anomalyEnd,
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
  traj.wfAnomalyStart_ = anomalyStart;
  traj.maxTravelAngle_ = std::max(0.0, anomalyEnd - anomalyStart);
  traj.uEnd_ = uMin;

  const double sinEnd = std::sin(anomalyEnd);
  const double cosEnd = std::cos(anomalyEnd);
  traj.uDerivEnd_ = -(1.0 / b) * sinEnd + (rG / (b * b)) * sinEnd * cosEnd;
  return traj;
}

bool EvaluatedTrajectory::evalU(double travelAngle, double &outU) const
{
  if (model_ == TrajectoryModel::Fallback || travelAngle < 0.0 || travelAngle > maxTravelAngle_)
  {
    return false;
  }

  if (model_ == TrajectoryModel::WeakField)
  {
    const double anomaly = wfAnomalyStart_ + travelAngle;
    const double sinA = std::sin(anomaly);
    const double cosA = std::cos(anomaly);
    outU = (1.0 / wfB_) * cosA + (wfRG_ / (2.0 * wfB_ * wfB_)) * (1.0 + sinA * sinA);
    return true;
  }

  // Table モード
  if (useSingle_)
  {
    const bool pickLo = (t_ < 0.5);
    const StandardOrbit *chosen = pickLo ? lo_ : hi_;
    const double startAngle = pickLo ? startAngleLo_ : startAngleHi_;
    const double maxAngleChosen = pickLo ? maxTravelAngleLo_ : maxTravelAngleHi_;
    if (travelAngle > maxAngleChosen)
    {
      return false;
    }
    outU = evalTableBranchU(*chosen, startAngle, reverseRead_, travelAngle);
    return true;
  }

  const double minMaxAngle = std::min(maxTravelAngleLo_, maxTravelAngleHi_);
  if (travelAngle <= minMaxAngle)
  {
    const double uLo = evalTableBranchU(*lo_, startAngleLo_, reverseRead_, travelAngle);
    const double uHi = evalTableBranchU(*hi_, startAngleHi_, reverseRead_, travelAngle);
    outU = uLo + t_ * (uHi - uLo);
    return true;
  }

  // 片方の軌道が先に終端に到達している場合、近い側が有効な間のみその値を使う
  const bool pickLo = (t_ < 0.5);
  const StandardOrbit *nearOrb = pickLo ? lo_ : hi_;
  const double nearStartAngle = pickLo ? startAngleLo_ : startAngleHi_;
  const double nearMaxAngle = pickLo ? maxTravelAngleLo_ : maxTravelAngleHi_;
  if (travelAngle > nearMaxAngle)
  {
    return false;
  }
  outU = evalTableBranchU(*nearOrb, nearStartAngle, reverseRead_, travelAngle);
  return true;
}

Vec3 EvaluatedTrajectory::positionFromU(double travelAngle, double u) const
{
  const double r = 1.0 / u;
  return r * (std::cos(travelAngle) * e1_ + std::sin(travelAngle) * e2_);
}

bool EvaluatedTrajectory::evalPosition(double travelAngle, Vec3 &outPos) const
{
  double uVal = 0.0;
  if (!evalU(travelAngle, uVal) || uVal <= 0.0)
  {
    return false;
  }
  outPos = positionFromU(travelAngle, uVal);
  return true;
}

Vec3 EvaluatedTrajectory::escapeDirection() const
{
  if (model_ == TrajectoryModel::Fallback || outcome_ != RayOutcome::Escaped || uEnd_ <= 0.0)
  {
    return Vec3(0.0, 0.0, 0.0);
  }

  const double cosEnd = std::cos(maxTravelAngle_);
  const double sinEnd = std::sin(maxTravelAngle_);
  const Vec3 eR = cosEnd * e1_ + sinEnd * e2_;
  const Vec3 eTangent = -sinEnd * e1_ + cosEnd * e2_;

  // dr/d(travelAngle) = -(1/u^2) * uDeriv, r * e_tangent との比より 1/r = u を掛けると:
  // d_out ∝ -(1/u_end) * uDerivEnd * e_r + e_tangent
  const Vec3 tangent = -(1.0 / uEnd_) * uDerivEnd_ * eR + eTangent;
  return unitVector(tangent);
}

} // namespace bh
