#pragma once

#include "bh/Constants.h"
#include "bh/math/Vec3.h"

namespace bh {

/**
 * @brief ブラックホール時空と降着円盤・計算領域のシーン設定。
 *
 * 単位系は幾何学単位系（c = 1, G = 1）を想定。
 */
struct SceneConfig {
  /// シュワルツシルト半径 r_g = 2GM/c^2（基準長）
  double rBH = 1.0;

  /// 計算領域の外側境界半径（この半径を超えた光線は無限遠へ脱出したとみなす）
  double worldSize = 30.0;

  /// 降着円盤の内径（既定の rBH = 1.0 における ISCO 3.0 * rBH。rBH
  /// を変更する場合は必要に応じて調整すること）
  double rAccretionIn = 3.0;

  /// 降着円盤の外径
  double rAccretionOut = 8.0;

  /// 降着円盤の半厚み（赤道面 z = 0 からの許容高さ |z| < thicknessTheta）
  double thicknessTheta = 0.05;
};

/**
 * @brief 測地線数値積分（RK4）のパラメータ設定。
 */
struct IntegratorConfig {
  /// アフィンパラメータの刻み幅
  double dLambda = 0.01;

  /// 無限ループ防止用の最大ステップ数
  int maxRk4Steps = 200000;
};

/**
 * @brief ピンホールカメラおよび出力画像の解像度設定。
 */
struct CameraConfig {
  /// カメラの基準位置（ピンホール位置はここから focalLength * cameraDir だけ後方）
  Vec3 position{0.0, -10.0, 1.0};

  /// カメラの注視点（視線ベクトルの向き先）
  Vec3 lookAt{0.0, 0.0, 0.0};

  /// 視線軸まわりのカメラロール角（度単位。0.0 のとき基準上方向を +Z、真上/真下視線時は +Y とする）
  double rollDeg = 0.0;

  /// ピンホールから投影スクリーンまでの焦点距離
  double focalLength = 2.0;

  /// 水平方向の画角（度単位）
  double fovDeg = 60.0;

  /// 出力画像の横解像度（ピクセル数）
  int imageWidth = 1000;

  /// 出力画像の縦解像度（ピクセル数）
  int imageHeight = 1000;
};

/**
 * @brief 標準軌道表（GeodesicTable）の構築パラメータ設定。
 */
struct TableConfig {
  /// 軌道表に収録する衝突パラメータの下限（これ未満は RK4 フォールバック）
  double bMin = 0.05;

  /// 軌道表に収録する衝突パラメータの上限（これを超える b
  /// は弱場1次摂動解で評価）
  double bMax = 20.0;

  /// [bMin, effectiveBMax] 間の等間隔サンプル数
  int uniformSamples = 600;

  /// 臨界衝突パラメータ b_c の片側あたりの対数間隔サンプル数
  int criticalSamplesPerSide = 120;

  /// b_c 近傍対数サンプルの最小オフセット |b - b_c|
  double criticalMinDelta = 1e-9;

  /// b_c 近傍対数サンプルの最大オフセット |b - b_c|
  double criticalMaxDelta = 0.5;

  /// 軌道積分の打ち切り上限角（rad）
  double maxOrbitAngle = 8.0 * constants::kPi;

  /// 軌道ごとの角度刻み幅上限（rad）
  double maxAngleStep = 0.002;

  /// 小 b 領域で 1 ステップあたりの Δu を抑えるための刻み幅係数 (angleStep <=
  /// maxDeltaU * b)
  double maxDeltaU = 0.002;

  /// effectiveBMax を境界値 R_max / sqrt(1 - r_g / R_max) から離す安全マージン
  double bMaxMargin = 1e-4;
};

/// SceneConfig の基本的な物理・幾何条件が妥当かコンパイル時／実行時に判定する
constexpr bool isValid(const SceneConfig &cfg)
{
  return cfg.rBH > 0.0 &&
         cfg.worldSize > 1.5 * cfg.rBH &&
         cfg.rAccretionIn > cfg.rBH &&
         cfg.rAccretionOut >= cfg.rAccretionIn &&
         cfg.rAccretionOut < cfg.worldSize &&
         cfg.thicknessTheta > 0.0;
}

/// IntegratorConfig の数値積分設定が妥当かコンパイル時／実行時に判定する
constexpr bool isValid(const IntegratorConfig &cfg)
{
  return cfg.dLambda > 0.0 && cfg.maxRk4Steps > 0;
}

/// CameraConfig の投影・解像度設定が妥当かコンパイル時／実行時に判定する
constexpr bool isValid(const CameraConfig &cfg)
{
  return cfg.focalLength > 0.0 &&
         cfg.fovDeg > 0.0 &&
         cfg.fovDeg < 180.0 &&
         cfg.imageWidth > 0 &&
         cfg.imageHeight > 0 &&
         (cfg.lookAt - cfg.position).length_squared() > 0.0 &&
         (cfg.rollDeg == cfg.rollDeg);
}

/// TableConfig の軌道表構築設定が妥当かコンパイル時／実行時に判定する
constexpr bool isValid(const TableConfig &cfg)
{
  const bool critOk =
      (cfg.criticalSamplesPerSide == 0) ||
      (cfg.criticalMinDelta > 0.0 && cfg.criticalMaxDelta > cfg.criticalMinDelta);

  return cfg.bMin > 0.0 &&
         cfg.bMax > cfg.bMin &&
         cfg.uniformSamples >= 2 &&
         cfg.criticalSamplesPerSide >= 0 &&
         critOk &&
         cfg.maxOrbitAngle > 0.0 &&
         cfg.maxAngleStep > 0.0 &&
         cfg.maxDeltaU > 0.0 &&
         cfg.bMaxMargin >= 0.0;
}

// デフォルト設定の整合性をコンパイル時に保証する
static_assert(isValid(SceneConfig{}), "Default SceneConfig is invalid");
static_assert(isValid(IntegratorConfig{}), "Default IntegratorConfig is invalid");
static_assert(isValid(CameraConfig{}), "Default CameraConfig is invalid");
static_assert(isValid(TableConfig{}), "Default TableConfig is invalid");

}  // namespace bh
