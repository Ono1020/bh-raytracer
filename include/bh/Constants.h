#pragma once

// =============================================================================
// 数学・物理の不変定数
// =============================================================================

namespace bh::constants {

/// 円周率
inline constexpr double kPi = 3.14159265358979323846;

/// 臨界衝突パラメータ係数 b_c / r_g = 3 * sqrt(3) / 2
inline constexpr double kCriticalImpactFactor = 2.598076211353316;

}  // namespace bh::constants
