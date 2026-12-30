#include "bh/physics/TrajectoryEvaluator.h"

#include <algorithm>
#include <cmath>

namespace bh
{

namespace
{

inline double computeWeakFieldCosAnomaly(double b, double rG, double u)
{
  // 弱場1次摂動解 u(anomaly) = cos(anomaly)/b + r_g/(2*b^2)*(1 + sin^2(anomaly)) を cos(anomaly) について整理した2次方程式:
  //   (r_g / (2*b^2)) * c^2 - (1/b) * c + (u - r_g / b^2) = 0
  // r_g / b << 1 で通常解の公式が桁落ちするのを防ぐため、分子を有理化した安定形式を用いる
  const double shifted = u - rG / (b * b);
  const double disc = std::max(0.0, 1.0 - 2.0 * rG * shifted);
  const double cosVal = (2.0 * b * shifted) / (1.0 + std::sqrt(disc));
  return std::clamp(cosVal, -1.0, 1.0);
}

} // namespace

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
  // anomaly = 0 が最接近点、anomaly < 0 が内向き側、anomaly > 0 が外向き側に対応する
  if (b > table_.bMax())
  {
    const double cosStart = computeWeakFieldCosAnomaly(b, rG, uCam);
    const double cosEnd = computeWeakFieldCosAnomaly(b, rG, uMin);
    const double anomalyStart = (inward ? -1.0 : 1.0) * std::acos(cosStart);
    const double anomalyEnd = std::acos(cosEnd);
    return EvaluatedTrajectory::makeWeakField(b, rG, uMin, anomalyStart, anomalyEnd, e1, e2);
  }

  // 2. b_min <= b <= b_max の領域は標準軌道表を参照
  // 隣接2軌道 lo / hi を求め、それぞれの内向き区間で uCam に一致する開始角 startAngle を取得する
  size_t loIdx = 0;
  size_t hiIdx = 0;
  double t = 0.0;
  if (!table_.findBracket(b, loIdx, hiIdx, t))
  {
    return EvaluatedTrajectory::makeFallback();
  }

  const StandardOrbit &lo = table_.orbit(loIdx);
  const StandardOrbit &hi = table_.orbit(hiIdx);

  double startAngleLo = 0.0;
  double startAngleHi = 0.0;
  if (!lo.findStartAngle(uCam, startAngleLo) || !hi.findStartAngle(uCam, startAngleHi))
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
      startAngleLo,
      startAngleHi,
      e1,
      e2);
}

} // namespace bh
