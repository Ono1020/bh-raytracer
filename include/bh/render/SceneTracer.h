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
 * @brief 軌跡評価層（TrajectoryEvaluator）と交差判定・シェーディング層を分離したトレーサー。
 *
 * 軌跡の計算方法（軌道表 / 弱場近似 / RK4フォールバック）を隠蔽し、
 * 降着円盤との交差判定・ヒット位置（将来のUV計算用）・脱出方向ベクトル（将来の背景参照用）を統合する。
 */
class SceneTracer
{
public:
  SceneTracer(
      const GeodesicTable &table,
      const IntegratorConfig &fallbackIntegrator = IntegratorConfig{});

  /// 光線 (pos, dir) を追跡し、交差判定・シェーディング結果を返す
  TraceResult trace(const Vec3 &pos, const Vec3 &dir) const;

private:
  /// 軌道表・弱場近似の適用範囲外となった光線を既存の RK4 積分（bh::Ray）へフォールバックする
  TraceResult traceWithFallback(const Vec3 &pos, const Vec3 &dir) const;

  const GeodesicTable &table_;
  TrajectoryEvaluator evaluator_;
  IntegratorConfig fallbackIntegrator_;
};

} // namespace bh
