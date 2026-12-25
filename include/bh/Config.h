#pragma once

#include "bh/math/Vec3.h"

namespace bh
{

/**
 * @brief ブラックホール時空と降着円盤・計算領域のシーン設定。
 *
 * 単位系は幾何学単位系（c = 1, G = 1）を想定。
 */
struct SceneConfig
{
  /// シュワルツシルト半径 r_g = 2GM/c^2（基準長）
  double rBH = 1.0;

  /// 計算領域の外側境界半径（この半径を超えた光線は無限遠へ脱出したとみなす）
  double worldSize = 30.0;

  /// 降着円盤の内径（既定の rBH = 1.0 における ISCO 3.0 * rBH。rBH を変更する場合は必要に応じて調整すること）
  double rAccretionIn = 3.0;

  /// 降着円盤の外径
  double rAccretionOut = 8.0;

  /// 降着円盤の半厚み（赤道面 z = 0 からの許容高さ |z| < thicknessTheta）
  double thicknessTheta = 0.05;
};

/**
 * @brief 測地線数値積分（RK4）のパラメータ設定。
 */
struct IntegratorConfig
{
  /// アフィンパラメータの刻み幅
  double dLambda = 0.01;

  /// 無限ループ防止用の最大ステップ数
  int maxRk4Steps = 200000;
};

/**
 * @brief ピンホールカメラおよび出力画像の解像度設定。
 */
struct CameraConfig
{
  Vec3 position{0.0, -10.0, 1.0};
  Vec3 lookAt{0.0, 0.0, 0.0};
  Vec3 vup{0.0, 0.0, 1.0};
  double focalLength = 2.0;
  double fovDeg = 60.0;
  int imageWidth = 1000;
  int imageHeight = 1000;
};

} // namespace bh
