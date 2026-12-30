#pragma once

#include <cstddef>
#include <vector>

namespace bh
{

/**
 * @brief 標準軌道の終端結末。
 */
enum class RayOutcome
{
  /// 事象の地平面（r = rBH）へ捕獲された
  Captured,
  /// 外側境界（r = worldSize）へ脱出した
  Escaped,
  /// 最大軌道角（maxOrbitAngle）に到達したため計算を打ち切った
  Truncated
};

/**
 * @brief 特定の衝突パラメータ b に対する標準軌道データ（R_max から内向きに積分）。
 *
 * 角度刻みは軌道ごとに等間隔 angleStep とし、角度配列を持たず u = 1/r のみを保持することで
 * O(1) のテーブル参照を可能にする。
 */
struct StandardOrbit
{
  /// この軌道の衝突パラメータ b = |L| / E
  double b = 0.0;

  /// この軌道サンプルの等間隔角度刻み幅（rad）
  double angleStep = 0.002;

  /// 標準軌道（R_max から内向き積分）の終端結末
  RayOutcome outcome = RayOutcome::Captured;

  /// orbitAngle = i * angleStep における u = 1/r のサンプル列
  std::vector<double> u;

  /// u が単調増加する内向き区間 [0, periapsisIdx] の終端インデックス（最接近点）
  size_t periapsisIdx = 0;

  /// 最接近点における u の最大値（u[periapsisIdx] = 1 / r_p）
  double uMax = 0.0;

  /// 軌道終端での総掃引角（rad）
  double endAngle = 0.0;

  /// 軌道終端での逆半径 u_end = 1 / r_end
  double uEnd = 0.0;

  /// 軌道終端での u の1階微分（軌道角に対する変化率）
  double uDerivEnd = 0.0;

  /// 軌道始点（orbitAngle = 0, r = R_max）における内向きの u の1階微分 (>= 0)
  double uDerivStart = 0.0;

  /**
   * @brief 内向き単調増加区間 [0, periapsisIdx] において u(startAngle) = uCam となる開始角を求める。
   *
   * @param uCam カメラ半径の逆数 1 / r_cam
   * @param startAngle 求められた開始角（出力、rad）
   * @return uCam がこの軌道で到達可能なら true
   */
  bool findStartAngle(double uCam, double &startAngle) const;

  /**
   * @brief 任意の軌道角 orbitAngle における u = 1/r を O(1) 線形補間で評価する。
   *
   * @param orbitAngle 参照したい標準軌道上の角度（rad）
   * @return 補間された u = 1 / r
   */
  double sampleUAtAngle(double orbitAngle) const;
};

} // namespace bh
