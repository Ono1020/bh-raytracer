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
 * 任意の進行角 psi における u(psi) / 3D位置 / 脱出方向ベクトルをモデル非依存で提供する。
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

  /// 軌道表または弱場近似で評価できたか（Fallback でなければ true）を返す
  bool isValid() const { return model_ != TrajectoryModel::Fallback; }

  /// 採用された軌跡評価モデル（Table / WeakField / Fallback）を返す
  TrajectoryModel model() const { return model_; }

  /// 光線の最終結末（Captured / Escaped / Truncated）を返す
  RayOutcome outcome() const { return outcome_; }

  /// カメラ位置（psi = 0）から軌道終端までの進行角 psi_end（rad）を返す
  double psiEnd() const { return psiEnd_; }

  /// 軌道面内の正規直交基底 e1（カメラ位置の単位方向ベクトル）を返す
  const Vec3 &e1() const { return e1_; }

  /// 軌道面内の正規直交基底 e2（e1 に直交し光線の進行方向側を向く単位ベクトル）を返す
  const Vec3 &e2() const { return e2_; }

  /**
   * @brief カメラからの進行角 psi (0 <= psi <= psiEnd) における u = 1/r を評価する。
   *
   * @param psi カメラ起点の進行角（rad）
   * @param outU 評価された逆半径 u = 1/r（出力）
   * @return 進行角が有効範囲内なら true
   */
  bool evalU(double psi, double &outU) const;

  /**
   * @brief カメラからの進行角 psi における 3D 空間座標 p(psi) を評価する。
   *
   * @param psi カメラ起点の進行角（rad）
   * @param outPos 3D 空間座標（出力）
   * @return 進行角が有効範囲内なら true
   */
  bool evalPosition(double psi, Vec3 &outPos) const;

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

  /// カメラ起点の最大進行角 psi_end（rad）
  double psiEnd_ = 0.0;

  /// 終端での逆半径 u_end = 1 / r_end
  double uEnd_ = 0.0;

  /// 終端での進行角微分 du / dpsi
  double duDpsiEnd_ = 0.0;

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

  /// lo 軌道におけるカメラ半径の開始位相（rad）
  double phiStartLo_ = 0.0;

  /// hi 軌道におけるカメラ半径の開始位相（rad）
  double phiStartHi_ = 0.0;

  /// lo 軌道の終端までの進行角（rad）
  double psiEndLo_ = 0.0;

  /// hi 軌道の終端までの進行角（rad）
  double psiEndHi_ = 0.0;

  // --- WeakField モード用 ---
  /// 弱場近似で使用する衝突パラメータ b
  double wfB_ = 0.0;

  /// 弱場近似で使用するシュワルツシルト半径 r_g
  double wfRG_ = 1.0;

  /// 弱場近似の摂動解におけるカメラ位置の開始角 theta_start（rad）
  double wfThetaStart_ = 0.0;
};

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
