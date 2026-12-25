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
  Ray();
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
    double dr, dtheta, dphi;
    double d2r, d2theta, d2phi;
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

  SceneConfig scene_;
  IntegratorConfig integrator_;

  Vec3 pos_;    ///< 現在の直交座標 (x, y, z)
  Vec3 posDir_; ///< 初期光線方向ベクトル（単位ベクトル）
  Vec3 color_;  ///< 判定されたピクセル色 (R, G, B)

  double r_;      ///< 動径座標 r
  double theta_;  ///< 極角 theta（z軸からの角度）
  double phi_;    ///< 方位角 phi（xy平面内の角度）
  double dr_;     ///< dr / dlambda
  double dtheta_; ///< dtheta / dlambda
  double dphi_;   ///< dphi / dlambda

  double E_;   ///< 保存エネルギー E = f(r) * c * (dt / dlambda)
  double f_;   ///< 計量係数 f(r) = 1 - rBH / r
  double cdt_; ///< c * (dt / dlambda) = E / f(r)
};

} // namespace bh
