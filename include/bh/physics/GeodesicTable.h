#pragma once

#include <cstddef>
#include <vector>

#include "bh/Config.h"

namespace bh
{

/**
 * @brief 標準軌道の終端結末。
 */
enum class RayOutcome
{
  Captured, ///< 事象の地平面（r = rBH）へ捕獲
  Escaped,  ///< 外側境界（r = worldSize）へ脱出
  Truncated ///< 最大掃引角（maxPhi）で打ち切り
};

/**
 * @brief 特定の衝突パラメータ b に対する標準軌道データ（R_max から内向きに積分）。
 *
 * 角度刻みは軌道ごとに等間隔 dPhi とし、phi 配列を持たず u = 1/r のみを保持することで
 * O(1) のテーブル参照を可能にする。
 */
struct StandardOrbit
{
  double b = 0.0;
  double dPhi = 0.002;
  RayOutcome outcome = RayOutcome::Captured;

  /// phi = i * dPhi における u = 1/r のサンプル列
  std::vector<double> u;

  /// u が単調増加する内向き区間 [0, periapsisIdx] の終端インデックス（最接近点）
  size_t periapsisIdx = 0;

  /// 最接近点における u の最大値（u[periapsisIdx] = 1 / r_p）
  double uMax = 0.0;

  /// 軌道終端の掃引角・逆半径・傾き du/dphi
  double phiEnd = 0.0;
  double uEnd = 0.0;
  double duDphiEnd = 0.0;

  /// 軌道始点（phi = 0, r = R_max）における内向き傾き du/dphi (>= 0)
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
   */
  double sampleUAtPhi(double targetPhi) const;
};

/**
 * @brief 上限半径 R_max から内向きに積分した標準軌道を衝突パラメータ b で引く事前計算テーブル。
 */
class GeodesicTable
{
public:
  GeodesicTable(
      const SceneConfig &scene = SceneConfig{},
      const TableConfig &tableConfig = TableConfig{});

  /// 衝突パラメータ b を挟む隣接2軌道のインデックスと補間係数 t in [0, 1] を求める（範囲外は false）
  bool findBracket(double b, size_t &loIdx, size_t &hiIdx, double &t) const;

  size_t size() const { return orbits_.size(); }
  const StandardOrbit &orbit(size_t idx) const { return orbits_[idx]; }

  double bMin() const { return bMin_; }
  double bMax() const { return effectiveBMax_; }
  double bCritical() const { return bCritical_; }
  double rMax() const { return scene_.worldSize; }
  const SceneConfig &scene() const { return scene_; }
  const TableConfig &tableConfig() const { return tableConfig_; }

private:
  /// b サンプル列を生成し、OpenMP 並列で全標準軌道を数値積分してテーブルを構築する
  void build();

  /// 単一の衝突パラメータ b について R_max から内向きに RK4 積分を実行する
  StandardOrbit integrateOrbit(double b) const;

  SceneConfig scene_;
  TableConfig tableConfig_;
  double bMin_ = 0.05;
  double effectiveBMax_ = 20.0;
  double bCritical_ = 2.598076211353316;
  std::vector<StandardOrbit> orbits_;
};

} // namespace bh
