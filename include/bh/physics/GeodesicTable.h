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

/**
 * @brief 上限半径 R_max から内向きに積分した標準軌道を衝突パラメータ b で引く事前計算テーブル。
 */
class GeodesicTable
{
public:
  /**
   * @brief シーン設定とテーブル設定に基づき標準軌道表を構築する。
   *
   * @param scene ブラックホール半径・外側境界半径を含むシーン設定
   * @param tableConfig サンプル数・b 範囲・刻み幅を含むテーブル設定
   */
  GeodesicTable(
      const SceneConfig &scene = SceneConfig{},
      const TableConfig &tableConfig = TableConfig{});

  /**
   * @brief 衝突パラメータ b を挟む隣接2軌道のインデックスと補間係数 t を求める。
   *
   * @param b 検索対象の衝突パラメータ
   * @param loIdx 下側軌道のインデックス（出力）
   * @param hiIdx 上側軌道のインデックス（出力）
   * @param t 線形補間係数 [0, 1]（出力）
   * @return b が [bMin, bMax] の範囲内なら true
   */
  bool findBracket(double b, size_t &loIdx, size_t &hiIdx, double &t) const;

  /// 収録されている標準軌道の総数を返す
  size_t size() const { return orbits_.size(); }

  /// 指定インデックス idx の標準軌道データへの参照を返す
  const StandardOrbit &orbit(size_t idx) const { return orbits_[idx]; }

  /// テーブル収録の衝突パラメータ下限 b_min を返す
  double bMin() const { return bMin_; }

  /// テーブル収録の実効衝突パラメータ上限 b_max を返す
  double bMax() const { return effectiveBMax_; }

  /// 臨界衝突パラメータ b_c = (3 * sqrt(3) / 2) * r_g を返す
  double bCritical() const { return bCritical_; }

  /// 標準軌道の開始上限半径 R_max (= scene_.worldSize) を返す
  double rMax() const { return scene_.worldSize; }

  /// テーブル構築に使用したシーン設定を返す
  const SceneConfig &scene() const { return scene_; }

  /// テーブル構築に使用したテーブル設定を返す
  const TableConfig &tableConfig() const { return tableConfig_; }

private:
  /// b サンプル列を生成し、OpenMP 並列で全標準軌道を数値積分してテーブルを構築する
  void build();

  /// 単一の衝突パラメータ b について R_max から内向きに RK4 積分を実行する
  StandardOrbit integrateOrbit(double b) const;

  /// テーブル構築時のシーン設定
  SceneConfig scene_;

  /// テーブル構築時のサンプリング・刻み設定
  TableConfig tableConfig_;

  /// 収録する衝突パラメータの下限
  double bMin_ = 0.05;

  /// 境界安全マージンを考慮した実効衝突パラメータ上限
  double effectiveBMax_ = 20.0;

  /// 臨界衝突パラメータ b_c
  double bCritical_ = 2.598076211353316;

  /// 衝突パラメータ b の昇順に並んだ標準軌道配列
  std::vector<StandardOrbit> orbits_;
};

} // namespace bh
