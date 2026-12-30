#pragma once

#include "bh/math/Vec3.h"
#include "bh/physics/EvaluatedTrajectory.h"
#include "bh/physics/GeodesicTable.h"

namespace bh
{

/**
 * @brief 光線始点と方向から衝突パラメータ b・軌道面基底を計算し、
 * 軌道表 / 弱場1次摂動解 / RK4フォールバックを振り分ける軌跡評価器。
 */
class TrajectoryEvaluator
{
public:
  /// 事前計算済みの標準軌道表を受け取って評価器を構築する
  explicit TrajectoryEvaluator(const GeodesicTable &table);

  /**
   * @brief 光線始点 pos と単位方向 dir から軌跡を評価し、モデル非依存のハンドルを返す。
   *
   * @param pos 光線の開始3D座標（カメラまたはピンホール位置）
   * @param dir 光線の初期進行方向（単位ベクトル）
   * @return 評価済み軌跡ハンドル
   */
  EvaluatedTrajectory evaluate(const Vec3 &pos, const Vec3 &dir) const;

  /// 参照している標準軌道表への const 参照を返す
  const GeodesicTable &table() const { return table_; }

private:
  /// 参照する事前計算済み標準軌道表
  const GeodesicTable &table_;
};

} // namespace bh
