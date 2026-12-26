#pragma once

#include "bh/Config.h"
#include "bh/math/Vec3.h"
#include "bh/physics/GeodesicTable.h"
#include "bh/physics/TrajectoryEvaluator.h"

namespace bh
{

/**
 * @brief 1本の光線に対する交差判定・シェーディング結果。
 */
struct TraceResult
{
  Vec3 color{0.0, 0.0, 0.0};
  bool hitDisk = false;

  /// 降着円盤ヒット時の 3D 空間座標（将来の円盤UV・テクスチャ参照用）
  Vec3 hitPosition{0.0, 0.0, 0.0};

  /// 計算領域外へ脱出した際の最終進行方向単位ベクトル（将来の背景スカイボックス用）
  Vec3 escapeDir{0.0, 0.0, 0.0};

  TrajectoryModel model = TrajectoryModel::Table;
  RayOutcome outcome = RayOutcome::Captured;
};

/**
 * @brief 軌跡評価層（TrajectoryEvaluator）を用いてシーンとの交差判定・シェーディングを行うトレーサー。
 */
class SceneTracer
{
public:
  SceneTracer(
      const GeodesicTable &table,
      const IntegratorConfig &fallbackIntegrator = IntegratorConfig{});

  TraceResult trace(const Vec3 &pos, const Vec3 &dir) const;

private:
  TraceResult traceWithFallback(const Vec3 &pos, const Vec3 &dir) const;

  const GeodesicTable &table_;
  TrajectoryEvaluator evaluator_;
  IntegratorConfig fallbackIntegrator_;
};

} // namespace bh
