#include "bh/physics/GeodesicTable.h"

#include <algorithm>
#include <cmath>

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

bool StandardOrbit::findStartPhi(double uCam, double &phiStart) const
{
  // 内向き区間 [0, periapsisIdx] は u が単調増加（r が単調減少）しているため、
  // uCam が [u(0), u_max] の範囲外ならこの軌道はカメラ半径に到達しない
  if (u.empty() || uCam < u.front() || uCam > uMax)
  {
    return false;
  }

  if (uCam == u.front())
  {
    phiStart = 0.0;
    return true;
  }

  // 単調増加区間 [0, periapsisIdx] に対して二分探索し、隣接2点間で逆線形補間を行う
  const auto beginIt = u.begin();
  const auto endIt = u.begin() + static_cast<std::ptrdiff_t>(periapsisIdx) + 1;
  const auto it = std::lower_bound(beginIt, endIt, uCam);

  if (it == beginIt)
  {
    phiStart = 0.0;
    return true;
  }
  if (it == endIt)
  {
    phiStart = static_cast<double>(periapsisIdx) * dPhi;
    return true;
  }

  const size_t hi = static_cast<size_t>(it - beginIt);
  const size_t lo = hi - 1;
  const double uLo = u[lo];
  const double uHi = u[hi];
  const double denom = uHi - uLo;
  const double frac = (denom > 1e-15) ? ((uCam - uLo) / denom) : 0.0;
  phiStart = (static_cast<double>(lo) + std::clamp(frac, 0.0, 1.0)) * dPhi;
  return true;
}

double StandardOrbit::sampleUAtPhi(double targetPhi) const
{
  if (u.empty())
  {
    return 0.0;
  }
  if (targetPhi <= 0.0)
  {
    return u.front();
  }
  if (targetPhi >= phiEnd)
  {
    return uEnd;
  }

  // phi_i = i * dPhi の等間隔グリッドであるため、配列インデックスを O(1) で直接算出できる
  const size_t idx = static_cast<size_t>(targetPhi / dPhi);
  if (idx + 1 < u.size())
  {
    const double phi0 = static_cast<double>(idx) * dPhi;
    const double frac = (targetPhi - phi0) / dPhi;
    return u[idx] + frac * (u[idx + 1] - u[idx]);
  }

  // 末尾の端数区間 [(u.size() - 1) * dPhi, phiEnd]
  // ステップ境界と終端が極めて近い場合はゼロ除算を避けて uEnd を直接返す
  const double lastPhi = static_cast<double>(u.size() - 1) * dPhi;
  const double segLen = phiEnd - lastPhi;
  if (segLen <= 1e-15)
  {
    return uEnd;
  }
  const double frac = std::clamp((targetPhi - lastPhi) / segLen, 0.0, 1.0);
  return u.back() + frac * (uEnd - u.back());
}

GeodesicTable::GeodesicTable(const SceneConfig &scene, const TableConfig &tableConfig)
    : scene_(scene),
      tableConfig_(tableConfig),
      bMin_(tableConfig.bMin),
      bCritical_(constants::kCriticalImpactFactor * scene.rBH)
{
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

  // 1. [bMin, effectiveBMax] の等間隔サンプル
  const int nUniform = std::max(2, tableConfig_.uniformSamples);
  for (int i = 0; i < nUniform; ++i)
  {
    const double ratio = static_cast<double>(i) / static_cast<double>(nUniform - 1);
    bValues.push_back(bMin_ + ratio * (effectiveBMax_ - bMin_));
  }

  // 2. 臨界衝突パラメータ b_c 両側近傍の対数間隔サンプル
  const int nCrit = std::max(0, tableConfig_.criticalSamplesPerSide);
  if (nCrit > 1 && tableConfig_.criticalMaxDelta > tableConfig_.criticalMinDelta)
  {
    const double logMin = std::log10(tableConfig_.criticalMinDelta);
    const double logMax = std::log10(tableConfig_.criticalMaxDelta);
    for (int i = 0; i < nCrit; ++i)
    {
      const double ratio = static_cast<double>(i) / static_cast<double>(nCrit - 1);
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
  // 軌道内は等間隔 dPhi を維持して O(1) 参照と空間解像度を両立する
  orbit.dPhi = std::min(tableConfig_.stepPhi, tableConfig_.maxDeltaU * b);

  // 保存量エネルギー・角運動量の関係 (du/dphi)^2 = 1/b^2 - u^2 + r_g * u^3 より内向き初期速度 v0 >= 0 を算出
  const double u0 = uMin;
  const double v0Sq = std::max(0.0, 1.0 / (b * b) - u0 * u0 + rG * u0 * u0 * u0);
  const double v0 = std::sqrt(v0Sq);
  orbit.duDphiStart = v0;

  const size_t approxSteps = static_cast<size_t>(tableConfig_.maxPhi / orbit.dPhi) + 2;
  orbit.u.reserve(std::min<size_t>(approxSteps, 16384));
  orbit.u.push_back(u0);

  double uCurr = u0;
  double vCurr = v0;
  double phiCurr = 0.0;
  bool stillIncreasing = true;
  orbit.periapsisIdx = 0;

  const double h = orbit.dPhi;
  while (phiCurr < tableConfig_.maxPhi)
  {
    // 4次ルンゲ＝クッタ法（RK4）により角度 h = dPhi だけ状態を進める
    const UDeriv k1 = evalGeodesicODE(uCurr, vCurr, rG);
    const UDeriv k2 = evalGeodesicODE(uCurr + 0.5 * h * k1.du, vCurr + 0.5 * h * k1.dv, rG);
    const UDeriv k3 = evalGeodesicODE(uCurr + 0.5 * h * k2.du, vCurr + 0.5 * h * k2.dv, rG);
    const UDeriv k4 = evalGeodesicODE(uCurr + h * k3.du, vCurr + h * k3.dv, rG);

    const double uNext = uCurr + (h / 6.0) * (k1.du + 2.0 * k2.du + 2.0 * k3.du + k4.du);
    const double vNext = vCurr + (h / 6.0) * (k1.dv + 2.0 * k2.dv + 2.0 * k3.dv + k4.dv);
    const double phiNext = phiCurr + h;

    // 1. 事象の地平面（u >= 1 / r_g）への捕獲判定
    if (uNext >= uCapture)
    {
      const double denom = uNext - uCurr;
      const double frac = (std::abs(denom) > 1e-15) ? std::clamp((uCapture - uCurr) / denom, 0.0, 1.0) : 1.0;
      orbit.outcome = RayOutcome::Captured;
      orbit.phiEnd = phiCurr + frac * h;
      orbit.uEnd = uCapture;
      orbit.duDphiEnd = vCurr + frac * (vNext - vCurr);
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
      orbit.phiEnd = phiCurr + frac * h;
      orbit.uEnd = uMin;
      orbit.duDphiEnd = vCurr + frac * (vNext - vCurr);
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
    phiCurr = phiNext;
  }

  // 3. 掃引角上限による打ち切り
  orbit.outcome = RayOutcome::Truncated;
  orbit.phiEnd = phiCurr;
  orbit.uEnd = uCurr;
  orbit.duDphiEnd = vCurr;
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
