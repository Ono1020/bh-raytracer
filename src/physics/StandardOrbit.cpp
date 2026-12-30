#include "bh/physics/StandardOrbit.h"

#include <algorithm>
#include <cstddef>

namespace bh
{

bool StandardOrbit::findStartAngle(double uCam, double &startAngle) const
{
  // 内向き区間 [0, periapsisIdx] は u が単調増加（r が単調減少）しているため、
  // uCam が [u(0), u_max] の範囲外ならこの軌道はカメラ半径に到達しない
  if (u.empty() || uCam < u.front() || uCam > uMax)
  {
    return false;
  }

  if (uCam == u.front())
  {
    startAngle = 0.0;
    return true;
  }

  // 単調増加区間 [0, periapsisIdx] に対して二分探索し、隣接2点間で逆線形補間を行う
  const auto beginIt = u.begin();
  const auto endIt = u.begin() + static_cast<std::ptrdiff_t>(periapsisIdx) + 1;
  const auto it = std::lower_bound(beginIt, endIt, uCam);

  if (it == beginIt)
  {
    startAngle = 0.0;
    return true;
  }
  if (it == endIt)
  {
    startAngle = static_cast<double>(periapsisIdx) * angleStep;
    return true;
  }

  const size_t hi = static_cast<size_t>(it - beginIt);
  const size_t lo = hi - 1;
  const double uLo = u[lo];
  const double uHi = u[hi];
  const double denom = uHi - uLo;
  const double frac = (denom > 1e-15) ? ((uCam - uLo) / denom) : 0.0;
  startAngle = (static_cast<double>(lo) + std::clamp(frac, 0.0, 1.0)) * angleStep;
  return true;
}

double StandardOrbit::sampleUAtAngle(double orbitAngle) const
{
  if (u.empty())
  {
    return 0.0;
  }
  if (orbitAngle <= 0.0)
  {
    return u.front();
  }
  if (orbitAngle >= endAngle)
  {
    return uEnd;
  }

  // orbitAngle_i = i * angleStep の等間隔グリッドであるため、配列インデックスを O(1) で直接算出できる
  const size_t idx = static_cast<size_t>(orbitAngle / angleStep);
  if (idx + 1 < u.size())
  {
    const double angle0 = static_cast<double>(idx) * angleStep;
    const double frac = (orbitAngle - angle0) / angleStep;
    return u[idx] + frac * (u[idx + 1] - u[idx]);
  }

  // 末尾の端数区間 [(u.size() - 1) * angleStep, endAngle]
  // ステップ境界と終端が極めて近い場合はゼロ除算を避けて uEnd を直接返す
  const double lastAngle = static_cast<double>(u.size() - 1) * angleStep;
  const double segLen = endAngle - lastAngle;
  if (segLen <= 1e-15)
  {
    return uEnd;
  }
  const double frac = std::clamp((orbitAngle - lastAngle) / segLen, 0.0, 1.0);
  return u.back() + frac * (uEnd - u.back());
}

} // namespace bh
