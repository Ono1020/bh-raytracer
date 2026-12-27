#pragma once

#include "bh/Config.h"
#include "bh/math/Vec3.h"

namespace bh
{

/**
 * @brief シュヴァルツシルト時空における零測地線（光線）をRK4で追跡するクラス。
 *
 * 球座標 (r, theta, phi) 上でアフィンパラメータ lambda に沿って光線を追跡し、
 * 降着円盤・事象の地平面・外側境界との交差を判定して色を求める。
 */
class Ray
{
public:
  /// 未追跡状態の光線を生成するデフォルトコンストラクタ
  Ray();

  /**
   * @brief 初期位置と方向から光線を生成し、球座標微分と保存エネルギー E を初期化する。
   *
   * @param pos 光線の初期直交座標 (x, y, z)
   * @param dir 光線の初期進行方向（単位ベクトル）
   * @param scene ブラックホール・降着円盤・領域境界のシーン設定
   * @param integrator RK4 積分の刻み幅・最大ステップ数設定
   */
  Ray(
      const Vec3 &pos,
      const Vec3 &dir,
      const SceneConfig &scene = SceneConfig{},
      const IntegratorConfig &integrator = IntegratorConfig{});

  /// 衝突または境界脱出（あるいは最大ステップ到達）まで光線を追跡する
  void mainLoop();

  /// 最終的に決定されたRGB色（0.0〜255.0）を返す
  const Vec3 &color() const { return color_; }

private:
  /**
   * @brief 球座標測地線方程式の1階・2階微分（RK4の傾き計算用）。
   */
  struct GeodesicDeriv
  {
    /// 動径の1階微分 dr / dlambda
    double dr;
    /// 極角の1階微分 dtheta / dlambda
    double dtheta;
    /// 方位角の1階微分 dphi / dlambda
    double dphi;
    /// 動径の2階微分 d^2r / dlambda^2
    double d2r;
    /// 極角の2階微分 d^2theta / dlambda^2
    double d2theta;
    /// 方位角の2階微分 d^2phi / dlambda^2
    double d2phi;
  };

  /// 現在の (r, theta, dr, dtheta, dphi) から測地線方程式の右辺（1階・2階微分）を評価する
  /// ※ シュヴァルツシルト時空は球対称（軸対称）なため、右辺は phi に陽に依存しない
  GeodesicDeriv calcdd2(
      double cr, double ctheta,
      double cdr, double cdtheta, double cdphi) const;

  /// 直交座標 pos_ から球座標 (r_, theta_, phi_) を更新する
  void polarCoordinateTransformer();

  /// 降着円盤・計算領域外・事象の地平面との衝突を判定し、終了なら color_ を設定して true を返す
  bool judgeCollision();

  /// RK4 により1ステップ（integrator_.dLambda）だけ光線状態を進め、直交座標 pos_ を更新する
  void update();

  /// 使用するブラックホール・降着円盤のシーン設定
  SceneConfig scene_;

  /// 使用する RK4 数値積分の設定
  IntegratorConfig integrator_;

  /// 現在の直交座標 (x, y, z)
  Vec3 pos_;

  /// 初期光線方向ベクトル（単位ベクトル）
  Vec3 posDir_;

  /// 判定されたピクセル色 (R, G, B: 各 0.0〜255.0)
  Vec3 color_;

  /// 現在の球座標: 動径 r
  double r_;

  /// 現在の球座標: 極角 theta（z軸からの角度）
  double theta_;

  /// 現在の球座標: 方位角 phi（xy平面内の角度）
  double phi_;

  /// 現在の動径微分 dr / dlambda
  double dr_;

  /// 現在の極角微分 dtheta / dlambda
  double dtheta_;

  /// 現在の方位角微分 dphi / dlambda
  double dphi_;

  /// 保存エネルギー E = f(r) * c * (dt / dlambda)
  double E_;

  /// 現在の計量係数 f(r) = 1 - rBH / r
  double f_;

  /// 現在の時間座標微分 c * (dt / dlambda) = E / f(r)
  double cdt_;
};

} // namespace bh
