#pragma once

#include "bh/math/Vec3.h"
#include "bh/physics/GeodesicTable.h"

namespace bh
{

/**
 * @brief 軌跡評価に使用された計算モデル。
 */
enum class TrajectoryModel
{
  Table,     ///< 標準軌道表の補間（または臨界近傍の単一軌道参照）
  WeakField, ///< b > b_max に対する一般相対論の1次摂動解（弱場近似）
  Fallback   ///< 適用範囲外のため従来の RK4 積分へフォールバック
};

/**
 * @brief 1本の光線に対して評価済みとなった軌跡の軽量ハンドル（ヒープ確保なし）。
 *
 * 将来の降着円盤テクスチャ（UV座標）・惑星交差判定・天球背景参照のために、
 * 任意の進行角 psi における u(psi) / 3D位置 / 脱出方向ベクトルをモデル非依存で提供する。
 */
class EvaluatedTrajectory
{
public:
  EvaluatedTrajectory() = default;

  static EvaluatedTrajectory makeFallback()
  {
    return EvaluatedTrajectory();
  }

  /// 軌道表補間用のハンドルを生成する（useSingle=true の場合は b_c 跨ぎ対策として最近傍1軌道のみ使用）
  static EvaluatedTrajectory makeTable(
      const StandardOrbit *lo,
      const StandardOrbit *hi,
      double t,
      bool useSingle,
      bool reverseRead,
      double phiStartLo,
      double phiStartHi,
      const Vec3 &e1,
      const Vec3 &e2);

  /// 弱場1次摂動解（b > b_max）用のハンドルを生成する
  static EvaluatedTrajectory makeWeakField(
      double b,
      double rG,
      double uMin,
      double thetaStart,
      double thetaEnd,
      const Vec3 &e1,
      const Vec3 &e2);

  bool isValid() const { return model_ != TrajectoryModel::Fallback; }
  TrajectoryModel model() const { return model_; }
  RayOutcome outcome() const { return outcome_; }
  double psiEnd() const { return psiEnd_; }
  const Vec3 &e1() const { return e1_; }
  const Vec3 &e2() const { return e2_; }

  /// カメラからの進行角 psi (0 <= psi <= psiEnd) における u = 1/r を評価する
  bool evalU(double psi, double &outU) const;

  /// カメラからの進行角 psi における 3D 空間座標 p(psi) を評価する
  bool evalPosition(double psi, Vec3 &outPos) const;

  /// Escaped 時の最終的な 3D 脱出方向単位ベクトル d_out を復元する
  Vec3 escapeDirection() const;

private:
  TrajectoryModel model_ = TrajectoryModel::Fallback;
  RayOutcome outcome_ = RayOutcome::Captured;
  Vec3 e1_{0.0, 0.0, 0.0};
  Vec3 e2_{0.0, 0.0, 0.0};
  double psiEnd_ = 0.0;
  double uEnd_ = 0.0;
  double duDpsiEnd_ = 0.0;

  // Table モード用
  const StandardOrbit *lo_ = nullptr;
  const StandardOrbit *hi_ = nullptr;
  double t_ = 0.0;
  bool useSingle_ = false;
  bool reverseRead_ = false;
  double phiStartLo_ = 0.0;
  double phiStartHi_ = 0.0;
  double psiEndLo_ = 0.0;
  double psiEndHi_ = 0.0;

  // WeakField モード用
  double wfB_ = 0.0;
  double wfRG_ = 1.0;
  double wfThetaStart_ = 0.0;
};

/**
 * @brief 光線始点と方向から衝突パラメータ b・軌道面基底を計算し、
 * 軌道表 / 弱場1次摂動解 / RK4フォールバックを振り分ける軌跡評価器。
 */
class TrajectoryEvaluator
{
public:
  explicit TrajectoryEvaluator(const GeodesicTable &table);

  /// 光線始点 pos と単位方向 dir から軌跡を評価し、モデル非依存のハンドルを返す
  EvaluatedTrajectory evaluate(const Vec3 &pos, const Vec3 &dir) const;

  const GeodesicTable &table() const { return table_; }

private:
  const GeodesicTable &table_;
};

} // namespace bh
