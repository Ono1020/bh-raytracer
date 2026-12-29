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
  /// 最大掃引角（maxPhi）に到達したため計算を打ち切った
  Truncated
};

/**
 * @brief 特定の衝突パラメータ b に対する標準軌道データ（R_max から内向きに積分）。
 *
 * 角度刻みは軌道ごとに等間隔 dPhi とし、phi 配列を持たず u = 1/r のみを保持することで
 * O(1) のテーブル参照を可能にする。
 */
struct StandardOrbit
{
  /// この軌道の衝突パラメータ b = |L| / E
  double b = 0.0;

  /// この軌道サンプルの等間隔角度刻み幅（rad）
  double dPhi = 0.002;

  /// 標準軌道（R_max から内向き積分）の終端結末
  RayOutcome outcome = RayOutcome::Captured;

  /// phi = i * dPhi における u = 1/r のサンプル列
  std::vector<double> u;

  /// u が単調増加する内向き区間 [0, periapsisIdx] の終端インデックス（最接近点）
  size_t periapsisIdx = 0;

  /// 最接近点における u の最大値（u[periapsisIdx] = 1 / r_p）
  double uMax = 0.0;

  /// 軌道終端での総掃引角 phi_end（rad）
  double phiEnd = 0.0;

  /// 軌道終端での逆半径 u_end = 1 / r_end
  double uEnd = 0.0;

  /// 軌道終端での傾き du / dphi
  double duDphiEnd = 0.0;

  /// 軌道始点（phi = 0, r = R_max）における内向き傾き du / dphi (>= 0)
  double duDphiStart = 0.0;

  /**
   * @brief 内向き単調増加区間 [0, periapsisIdx] において u(phi_start) = uCam となる開始位相を求める。
   *
   * @param uCam カメラ半径の逆数 1 / r_cam
   * @param phiStart 求められた開始位相（出力）
   * @return uCam がこの軌道で到達可能なら true
   */
  bool findStartPhi(double uCam, double &phiStart) const;

  /**
   * @brief 任意の掃引角 targetPhi における u = 1/r を O(1) 線形補間で評価する。
   *
   * @param targetPhi 参照したい標準軌道上の掃引角（rad）
   * @return 補間された u = 1 / r
   */
  double sampleUAtPhi(double targetPhi) const;
};

} // namespace bh
