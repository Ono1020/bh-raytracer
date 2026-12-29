#pragma once

#include <cstddef>
#include <vector>

#include "bh/Config.h"
#include "bh/physics/StandardOrbit.h"

namespace bh
{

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
