#pragma once

#include "bh/Config.h"
#include "bh/math/Vec3.h"
#include "bh/physics/EvaluatedTrajectory.h"
#include "bh/physics/GeodesicTable.h"
#include "bh/physics/StandardOrbit.h"
#include "bh/physics/TrajectoryEvaluator.h"

namespace bh
{

/**
 * @brief 1本の光線に対する交差判定・シェーディング結果。
 */
struct TraceResult
{
  /// 最終的にシェーディングされた RGB ピクセル色（各チャンネル 0.0〜255.0）
  Vec3 color{0.0, 0.0, 0.0};

  /// 降着円盤と交差した場合は true
  bool hitDisk = false;

  /// 降着円盤ヒット時の 3D 空間座標（将来の円盤UV・テクスチャ参照用）
  Vec3 hitPosition{0.0, 0.0, 0.0};

  /// 計算領域外へ脱出した際の最終進行方向単位ベクトル（将来の背景スカイボックス用）
  Vec3 escapeDir{0.0, 0.0, 0.0};

  /// 軌跡評価に実際に使用された計算モデル（Table / WeakField / Fallback）
  TrajectoryModel model = TrajectoryModel::Table;

  /// 光線の終端結末（Captured / Escaped / Truncated）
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
  /**
   * @brief 標準軌道表とフォールバック用積分設定を指定してトレーサーを構築する。
   *
   * @param table 事前計算済みの標準軌道表
   * @param fallbackIntegrator フォールバック時に bh::Ray へ渡す RK4 設定
   */
  SceneTracer(
      const GeodesicTable &table,
      const IntegratorConfig &fallbackIntegrator = IntegratorConfig{});

  /**
   * @brief 光線 (pos, dir) を追跡し、交差判定・シェーディング結果を返す。
   *
   * @param pos 光線の開始3D座標
   * @param dir 光線の初期進行方向（単位ベクトル）
   * @return ヒット判定・色・モデル種別・脱出方向を含む結果構造体
   */
  TraceResult trace(const Vec3 &pos, const Vec3 &dir) const;

private:
  /// 軌道表・弱場近似の適用範囲外となった光線を既存の RK4 積分（bh::Ray）へフォールバックする
  TraceResult traceWithFallback(const Vec3 &pos, const Vec3 &dir) const;

  /// 参照する標準軌道表
  const GeodesicTable &table_;

  /// 衝突パラメータ計算および軌道モデル振り分けを行う評価器
  TrajectoryEvaluator evaluator_;

  /// RK4 フォールバック時に使用する数値積分設定
  IntegratorConfig fallbackIntegrator_;
};

} // namespace bh
