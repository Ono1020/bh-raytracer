#pragma once

#include "bh/math/Vec3.h"
#include "bh/physics/StandardOrbit.h"

namespace bh
{

/**
 * @brief 軌跡評価に使用された計算モデル。
 */
enum class TrajectoryModel
{
  /// 標準軌道表の補間（または臨界近傍の単一軌道参照）
  Table,
  /// b > b_max に対する一般相対論の1次摂動解（弱場近似）
  WeakField,
  /// 適用範囲外のため従来の RK4 積分へフォールバック
  Fallback
};

/**
 * @brief 1本の光線に対して評価済みとなった軌跡の軽量ハンドル（ヒープ確保なし）。
 *
 * 将来の降着円盤テクスチャ（UV座標）・惑星交差判定・天球背景参照のために、
 * 任意の進行角 travelAngle における u(travelAngle) / 3D位置 / 脱出方向ベクトルをモデル非依存で提供する。
 */
class EvaluatedTrajectory
{
public:
  /// デフォルトでは Fallback 状態のハンドルを生成する
  EvaluatedTrajectory() = default;

  /// RK4 フォールバックが必要なことを示すハンドルを生成する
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
      double startAngleLo,
      double startAngleHi,
      const Vec3 &e1,
      const Vec3 &e2);

  /// 弱場1次摂動解（b > b_max）用のハンドルを生成する
  static EvaluatedTrajectory makeWeakField(
      double b,
      double rG,
      double uMin,
      double anomalyStart,
      double anomalyEnd,
      const Vec3 &e1,
      const Vec3 &e2);

  /// 軌道表または弱場近似で評価できたか（Fallback でなければ true）を返す
  bool isValid() const { return model_ != TrajectoryModel::Fallback; }

  /// 採用された軌跡評価モデル（Table / WeakField / Fallback）を返す
  TrajectoryModel model() const { return model_; }

  /// 光線の最終結末（Captured / Escaped / Truncated）を返す
  RayOutcome outcome() const { return outcome_; }

  /// カメラ位置（travelAngle = 0）から軌道終端までの最大進行角（rad）を返す
  double maxTravelAngle() const { return maxTravelAngle_; }

  /// 軌道面内の正規直交基底 e1（カメラ位置の単位方向ベクトル）を返す
  const Vec3 &e1() const { return e1_; }

  /// 軌道面内の正規直交基底 e2（e1 に直交し光線の進行方向側を向く単位ベクトル）を返す
  const Vec3 &e2() const { return e2_; }

  /**
   * @brief カメラからの進行角 travelAngle (0 <= travelAngle <= maxTravelAngle) における u = 1/r を評価する。
   *
   * @param travelAngle カメラ起点の進行角（rad）
   * @param outU 評価された逆半径 u = 1/r（出力）
   * @return 進行角が有効範囲内なら true
   */
  bool evalU(double travelAngle, double &outU) const;

  /**
   * @brief 既知の逆半径 u (> 0) と進行角 travelAngle から 3D 空間座標を計算する。
   *
   * すでに evalU() で u を取得済みの場合に、evalU() の2重呼び出しを避けるために使用する。
   *
   * @param travelAngle カメラ起点の進行角（rad）
   * @param u 既知の逆半径 u = 1/r（u > 0）
   * @return 3D 空間座標
   */
  Vec3 positionFromU(double travelAngle, double u) const;

  /**
   * @brief カメラからの進行角 travelAngle における 3D 空間座標 p(travelAngle) を評価する。
   *
   * @param travelAngle カメラ起点の進行角（rad）
   * @param outPos 3D 空間座標（出力）
   * @return 進行角が有効範囲内なら true
   */
  bool evalPosition(double travelAngle, Vec3 &outPos) const;

  /// Escaped 時の最終的な 3D 脱出方向単位ベクトル d_out を復元する
  Vec3 escapeDirection() const;

private:
  /// 採用された計算モデル
  TrajectoryModel model_ = TrajectoryModel::Fallback;

  /// 光線の終端結末
  RayOutcome outcome_ = RayOutcome::Captured;

  /// 軌道面基底 e1（カメラ位置の単位方向）
  Vec3 e1_{0.0, 0.0, 0.0};

  /// 軌道面基底 e2（e1 に直交する進行側の単位方向）
  Vec3 e2_{0.0, 0.0, 0.0};

  /// カメラ起点の最大進行角（rad）
  double maxTravelAngle_ = 0.0;

  /// 終端での逆半径 u_end = 1 / r_end
  double uEnd_ = 0.0;

  /// 終端での進行角に対する u の1階微分
  double uDerivEnd_ = 0.0;

  // --- Table モード用 ---
  /// b を下側から挟む標準軌道
  const StandardOrbit *lo_ = nullptr;

  /// b を上側から挟む標準軌道
  const StandardOrbit *hi_ = nullptr;

  /// b 方向の線形補間係数 [0, 1]
  double t_ = 0.0;

  /// b_c 跨ぎで結末不一致のとき最近傍1軌道のみ参照するフラグ
  bool useSingle_ = false;

  /// 外向き光線につき標準軌道を逆向きに読むフラグ
  bool reverseRead_ = false;

  /// lo 軌道におけるカメラ半径の開始角（rad）
  double startAngleLo_ = 0.0;

  /// hi 軌道におけるカメラ半径の開始角（rad）
  double startAngleHi_ = 0.0;

  /// lo 軌道の終端までの進行角（rad）
  double maxTravelAngleLo_ = 0.0;

  /// hi 軌道の終端までの進行角（rad）
  double maxTravelAngleHi_ = 0.0;

  // --- WeakField モード用 ---
  /// 弱場近似で使用する衝突パラメータ b
  double wfB_ = 0.0;

  /// 弱場近似で使用するシュワルツシルト半径 r_g
  double wfRG_ = 1.0;

  /// 弱場近似の最接近点起点におけるカメラ位置の開始角（rad）
  double wfAnomalyStart_ = 0.0;
};

} // namespace bh
