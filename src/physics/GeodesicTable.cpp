#include "bh/physics/GeodesicTable.h"

#include <algorithm>
#include <cmath>

#include "bh/ConfigValidator.h"
#include "bh/Constants.h"

namespace bh
{

namespace
{

struct UDeriv
{
  double du;
  double dv;
};

inline UDeriv evalGeodesicODE(double u, double v, double rG)
{
  // シュヴァルツシルト時空における零測地線の軌道方程式（u = 1/r, v = du/dphi）:
  //   d^2 u / dphi^2 + u = (3/2) * r_g * u^2
  // 2階常微分方程式を 1階連立系 (du/dphi, dv/dphi) として評価する
  return {v, -u + 1.5 * rG * u * u};
}

} // namespace

GeodesicTable::GeodesicTable(const SceneConfig &scene, const TableConfig &tableConfig)
    : scene_(scene),
      tableConfig_(tableConfig),
      bMin_(tableConfig.bMin),
      bCritical_(constants::kCriticalImpactFactor * scene.rBH)
{
  // 入り口で SceneConfig / TableConfig の整合性と有効範囲を検証し、不正設定を黙殺せず即座に通知する
  validateGeodesicTableConfigsOrThrow(scene_, tableConfig_);

  const double rMax = scene_.worldSize;
  const double rG = scene_.rBH;
  // R_max から内向きに入射できる接線限界 b_lim = R_max / sqrt(1 - r_g / R_max) を超えないよう安全クランプする
  const double boundaryBMax = rMax / std::sqrt(1.0 - rG / rMax) - tableConfig_.bMaxMargin;
  effectiveBMax_ = std::min(tableConfig_.bMax, boundaryBMax);
  build();
}

void GeodesicTable::build()
{
  std::vector<double> bValues;
  bValues.reserve(
      static_cast<size_t>(tableConfig_.uniformSamples) +
      static_cast<size_t>(tableConfig_.criticalSamplesPerSide) * 2);

  // 1. [bMin, effectiveBMax] の等間隔サンプル（入り口で uniformSamples >= 2 を検証済み）
  const int nUniform = tableConfig_.uniformSamples;
  for (int i = 0; i < nUniform; ++i)
  {
    const double ratio = static_cast<double>(i) / static_cast<double>(nUniform - 1);
    bValues.push_back(bMin_ + ratio * (effectiveBMax_ - bMin_));
  }

  // 2. 臨界衝突パラメータ b_c 両側近傍の対数間隔サンプル（入り口で criticalMaxDelta > criticalMinDelta を検証済み）
  const int nCrit = tableConfig_.criticalSamplesPerSide;
  if (nCrit > 0)
  {
    const double logMin = std::log10(tableConfig_.criticalMinDelta);
    const double logMax = std::log10(tableConfig_.criticalMaxDelta);
    for (int i = 0; i < nCrit; ++i)
    {
      const double ratio = (nCrit > 1) ? (static_cast<double>(i) / static_cast<double>(nCrit - 1)) : 0.0;
      const double delta = std::pow(10.0, logMin + ratio * (logMax - logMin));
      const double bMinus = bCritical_ - delta;
      const double bPlus = bCritical_ + delta;
      if (bMinus >= bMin_ && bMinus <= effectiveBMax_)
      {
        bValues.push_back(bMinus);
      }
      if (bPlus >= bMin_ && bPlus <= effectiveBMax_)
      {
        bValues.push_back(bPlus);
      }
    }
  }

  std::sort(bValues.begin(), bValues.end());

  // 補間時のゼロ除算を防ぐため、近接・重複する b を除去する
  std::vector<double> uniqueB;
  uniqueB.reserve(bValues.size());
  for (double b : bValues)
  {
    if (uniqueB.empty() || (b - uniqueB.back()) >= 1e-12)
    {
      uniqueB.push_back(b);
    }
  }

  orbits_.resize(uniqueB.size());

  // 各衝突パラメータ b の軌道積分は完全に独立しているため、OpenMP で並列構築する
#pragma omp parallel for schedule(dynamic, 4)
  for (size_t i = 0; i < uniqueB.size(); ++i)
  {
    orbits_[i] = integrateOrbit(uniqueB[i]);
  }
}

StandardOrbit GeodesicTable::integrateOrbit(double b) const
{
  const double rG = scene_.rBH;
  const double rMax = scene_.worldSize;
  const double uMin = 1.0 / rMax;
  const double uCapture = 1.0 / rG;

  StandardOrbit orbit;
  orbit.b = b;
  // 小 b 領域では初期傾き v ~ 1/b が大きくなるため、1 ステップあたりの Δu ≲ maxDeltaU を保ちつつ
  // 軌道内は等間隔 angleStep を維持して O(1) 参照と空間解像度を両立する
  orbit.angleStep = std::min(tableConfig_.maxAngleStep, tableConfig_.maxDeltaU * b);

  // 保存量エネルギー・角運動量の関係 (du/dangle)^2 = 1/b^2 - u^2 + r_g * u^3 より内向き初期微分 v0 >= 0 を算出
  const double u0 = uMin;
  const double v0Sq = std::max(0.0, 1.0 / (b * b) - u0 * u0 + rG * u0 * u0 * u0);
  const double v0 = std::sqrt(v0Sq);
  orbit.uDerivStart = v0;

  const size_t approxSteps = static_cast<size_t>(tableConfig_.maxOrbitAngle / orbit.angleStep) + 2;
  orbit.u.reserve(std::min<size_t>(approxSteps, 16384));
  orbit.u.push_back(u0);

  double uCurr = u0;
  double vCurr = v0;
  double angleCurr = 0.0;
  bool stillIncreasing = true;
  orbit.periapsisIdx = 0;

  const double h = orbit.angleStep;
  while (angleCurr < tableConfig_.maxOrbitAngle)
  {
    // 4次ルンゲ＝クッタ法（RK4）により角度 h = angleStep だけ状態を進める
    const UDeriv k1 = evalGeodesicODE(uCurr, vCurr, rG);
    const UDeriv k2 = evalGeodesicODE(uCurr + 0.5 * h * k1.du, vCurr + 0.5 * h * k1.dv, rG);
    const UDeriv k3 = evalGeodesicODE(uCurr + 0.5 * h * k2.du, vCurr + 0.5 * h * k2.dv, rG);
    const UDeriv k4 = evalGeodesicODE(uCurr + h * k3.du, vCurr + h * k3.dv, rG);

    const double uNext = uCurr + (h / 6.0) * (k1.du + 2.0 * k2.du + 2.0 * k3.du + k4.du);
    const double vNext = vCurr + (h / 6.0) * (k1.dv + 2.0 * k2.dv + 2.0 * k3.dv + k4.dv);
    const double angleNext = angleCurr + h;

    // 1. 事象の地平面（u >= 1 / r_g）への捕獲判定
    if (uNext >= uCapture)
    {
      const double denom = uNext - uCurr;
      const double frac = (std::abs(denom) > 1e-15) ? std::clamp((uCapture - uCurr) / denom, 0.0, 1.0) : 1.0;
      orbit.outcome = RayOutcome::Captured;
      orbit.endAngle = angleCurr + frac * h;
      orbit.uEnd = uCapture;
      orbit.uDerivEnd = vCurr + frac * (vNext - vCurr);
      if (stillIncreasing)
      {
        orbit.periapsisIdx = orbit.u.size() - 1;
      }
      orbit.uMax = orbit.u[orbit.periapsisIdx];
      return orbit;
    }

    // 2. 外側境界（u <= 1 / R_max）への脱出判定（r = 1/u 計算より前に判定しゼロ除算を防止）
    if (uNext <= uMin && vNext < 0.0)
    {
      const double denom = uCurr - uNext;
      const double frac = (std::abs(denom) > 1e-15) ? std::clamp((uCurr - uMin) / denom, 0.0, 1.0) : 1.0;
      orbit.outcome = RayOutcome::Escaped;
      orbit.endAngle = angleCurr + frac * h;
      orbit.uEnd = uMin;
      orbit.uDerivEnd = vCurr + frac * (vNext - vCurr);
      if (stillIncreasing)
      {
        orbit.periapsisIdx = orbit.u.size() - 1;
      }
      orbit.uMax = orbit.u[orbit.periapsisIdx];
      return orbit;
    }

    orbit.u.push_back(uNext);

    // 内向き単調増加区間 [0, periapsisIdx] の終端を確定する
    if (stillIncreasing)
    {
      if (vNext <= 0.0 || uNext < uCurr)
      {
        orbit.periapsisIdx = orbit.u.size() - 2;
        stillIncreasing = false;
      }
      else
      {
        orbit.periapsisIdx = orbit.u.size() - 1;
      }
    }

    uCurr = uNext;
    vCurr = vNext;
    angleCurr = angleNext;
  }

  // 3. 軌道角上限による打ち切り
  orbit.outcome = RayOutcome::Truncated;
  orbit.endAngle = angleCurr;
  orbit.uEnd = uCurr;
  orbit.uDerivEnd = vCurr;
  orbit.uMax = orbit.u[orbit.periapsisIdx];
  return orbit;
}

bool GeodesicTable::findBracket(double b, size_t &loIdx, size_t &hiIdx, double &t) const
{
  if (orbits_.size() < 2 || b < bMin_ || b > effectiveBMax_)
  {
    return false;
  }

  // 昇順ソート済みの orbits_ から b 以上となる最初の要素を二分探索し、挟み込む2軌道と線形補間係数 t を得る
  const auto it = std::lower_bound(
      orbits_.begin(),
      orbits_.end(),
      b,
      [](const StandardOrbit &orb, double val)
      { return orb.b < val; });

  if (it == orbits_.begin())
  {
    loIdx = 0;
    hiIdx = 1;
  }
  else if (it == orbits_.end())
  {
    loIdx = orbits_.size() - 2;
    hiIdx = orbits_.size() - 1;
  }
  else
  {
    hiIdx = static_cast<size_t>(it - orbits_.begin());
    loIdx = hiIdx - 1;
  }

  const double bLo = orbits_[loIdx].b;
  const double bHi = orbits_[hiIdx].b;
  const double denom = bHi - bLo;
  t = (denom > 1e-15) ? std::clamp((b - bLo) / denom, 0.0, 1.0) : 0.0;
  return true;
}

} // namespace bh
