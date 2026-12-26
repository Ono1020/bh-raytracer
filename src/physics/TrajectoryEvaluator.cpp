#include "bh/physics/TrajectoryEvaluator.h"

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

inline double computeWeakFieldCosTheta(double b, double rG, double u)
{
  // 弱場1次摂動解 u(theta) = cos(theta)/b + r_g/(2*b^2)*(1 + sin^2(theta)) を cos(theta) について整理した2次方程式:
  //   (r_g / (2*b^2)) * c^2 - (1/b) * c + (u - r_g / b^2) = 0
  // r_g / b << 1 で通常解の公式が桁落ちするのを防ぐため、分子を有理化した安定形式を用いる
  const double shifted = u - rG / (b * b);
  const double disc = std::max(0.0, 1.0 - 2.0 * rG * shifted);
  const double cosVal = (2.0 * b * shifted) / (1.0 + std::sqrt(disc));
  return std::clamp(cosVal, -1.0, 1.0);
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

TrajectoryEvaluator::TrajectoryEvaluator(const GeodesicTable &table)
    : table_(table)
{
}

EvaluatedTrajectory TrajectoryEvaluator::evaluate(const Vec3 &pos, const Vec3 &dir) const
{
  const SceneConfig &scene = table_.scene();
  const double rG = scene.rBH;
  const double rMax = scene.worldSize;

  const double rCam = pos.length();
  // 光子球内側またはテーブル外周以上の距離は RK4 フォールバック
  if (rCam <= 1.5 * rG || rCam >= rMax)
  {
    return EvaluatedTrajectory::makeFallback();
  }

  const Vec3 e1 = pos / rCam;
  const Vec3 normalRaw = cross(pos, dir);
  const double normalLen = normalRaw.length();
  const double sinAlpha = normalLen / rCam;

  // 動径とほぼ平行（b ~ 0）で軌道面法線が定まらない場合は RK4 フォールバック
  if (sinAlpha < 1e-12)
  {
    return EvaluatedTrajectory::makeFallback();
  }

  const Vec3 n = normalRaw / normalLen;
  const Vec3 e2 = cross(n, e1);
  const double cosAlpha = dot(e1, dir);
  const bool inward = (cosAlpha < 0.0);

  // 既存 Ray の座標基底初期条件に厳密整合する衝突パラメータ b
  // （静止観測者テトラッド基準 b = r*sin(a)/sqrt(1 - r_g/r) とは異なり、
  //   座標微分射影から得られる b = r*sin(a)/sqrt(1 - (r_g/r)*sin^2(a)) を用いる）
  const double denomSq = std::max(1e-15, 1.0 - (rG / rCam) * sinAlpha * sinAlpha);
  const double b = (rCam * sinAlpha) / std::sqrt(denomSq);

  if (b < table_.bMin())
  {
    return EvaluatedTrajectory::makeFallback();
  }

  const double uCam = 1.0 / rCam;
  const double uMin = 1.0 / rMax;

  // 1. b > b_max の領域は一般相対論の1次摂動解（弱場近似）を適用
  // theta = 0 が最接近点、theta < 0 が内向き側、theta > 0 が外向き側に対応する
  if (b > table_.bMax())
  {
    const double cosStart = computeWeakFieldCosTheta(b, rG, uCam);
    const double cosEnd = computeWeakFieldCosTheta(b, rG, uMin);
    const double thetaStart = (inward ? -1.0 : 1.0) * std::acos(cosStart);
    const double thetaEnd = std::acos(cosEnd);
    return EvaluatedTrajectory::makeWeakField(b, rG, uMin, thetaStart, thetaEnd, e1, e2);
  }

  // 2. b_min <= b <= b_max の領域は標準軌道表を参照
  // 隣接2軌道 lo / hi を求め、それぞれの内向き区間で uCam に一致する開始位相 phiStart を取得する
  size_t loIdx = 0;
  size_t hiIdx = 0;
  double t = 0.0;
  if (!table_.findBracket(b, loIdx, hiIdx, t))
  {
    return EvaluatedTrajectory::makeFallback();
  }

  const StandardOrbit &lo = table_.orbit(loIdx);
  const StandardOrbit &hi = table_.orbit(hiIdx);

  double phiStartLo = 0.0;
  double phiStartHi = 0.0;
  if (!lo.findStartPhi(uCam, phiStartLo) || !hi.findStartPhi(uCam, phiStartHi))
  {
    // 接線方向付近で片側の最接近点が rCam に届かない場合は RK4 フォールバック
    return EvaluatedTrajectory::makeFallback();
  }

  const bool reverseRead = !inward;
  // 内向き光線で b_c を跨ぎ結末が不一致な場合は、補間せず近い側の単一軌道を採用する
  const bool useSingle = (!reverseRead) && (lo.outcome != hi.outcome);

  return EvaluatedTrajectory::makeTable(
      &lo,
      &hi,
      t,
      useSingle,
      reverseRead,
      phiStartLo,
      phiStartHi,
      e1,
      e2);
}

} // namespace bh
