#include "bh/physics/Ray.h"

#include <cassert>
#include <cmath>
#include <iostream>

namespace bh
{

Ray::Ray()
    : scene_{},
      integrator_{},
      pos_(0.0, 0.0, 0.0),
      posDir_(0.0, 0.0, 0.0),
      color_(0.0, 0.0, 0.0),
      r_(0.0),
      theta_(0.0),
      phi_(0.0),
      dr_(0.0),
      dtheta_(0.0),
      dphi_(0.0),
      E_(0.0),
      f_(1.0),
      cdt_(0.0)
{
}

Ray::Ray(
    const Vec3 &argPos,
    const Vec3 &dir,
    const SceneConfig &scene,
    const IntegratorConfig &integrator)
    : scene_(scene),
      integrator_(integrator),
      pos_(argPos),
      posDir_(dir),
      color_(0.0, 0.0, 0.0),
      r_(0.0),
      theta_(0.0),
      phi_(0.0),
      dr_(0.0),
      dtheta_(0.0),
      dphi_(0.0),
      E_(0.0),
      f_(1.0),
      cdt_(0.0)
{
  assert(isValid(scene_) && isValid(integrator_));
  polarCoordinateTransformer();

  // 直交座標の方向ベクトル dir を球座標の正規直交基底 (e_r, e_theta, e_phi) へ射影し、
  // 座標微分 (dr, dtheta, dphi) の初期値を設定する
  dr_ = std::sin(theta_) * std::cos(phi_) * posDir_.e[0] +
        std::sin(theta_) * std::sin(phi_) * posDir_.e[1] +
        std::cos(theta_) * posDir_.e[2];
  dtheta_ = (std::cos(theta_) * std::cos(phi_) * posDir_.e[0] +
             std::cos(theta_) * std::sin(phi_) * posDir_.e[1] -
             std::sin(theta_) * posDir_.e[2]) /
            r_;
  dphi_ = (-std::sin(phi_) * posDir_.e[0] + std::cos(phi_) * posDir_.e[1]) /
          (r_ * std::sin(theta_));

  // 零測地線条件 ds^2 = 0 より c*(dt/dlambda) を求め、保存エネルギー E = f * c*(dt/dlambda) を算出
  // ds^2 = -f*(c*dt)^2 + dr^2/f + r^2*(dtheta^2 + sin^2(theta)*dphi^2) = 0
  const double f = 1.0 - scene_.rBH / r_;
  const double cdt = std::sqrt(
      (dr_ * dr_) / (f * f) +
      (r_ * r_) / f * (dtheta_ * dtheta_ + std::sin(theta_) * std::sin(theta_) * dphi_ * dphi_));
  E_ = f * cdt;
}

void Ray::mainLoop()
{
  int steps = 0;
  while (!this->judgeCollision())
  {
    if (steps >= integrator_.maxRk4Steps)
    {
      // 臨界軌道や極近傍などで停止しない場合、安全のため黒（影）として打ち切る
      color_ = Vec3(0.0, 0.0, 0.0);
      return;
    }
    this->update();
    ++steps;
  }
}

void Ray::update()
{
  // 注意: 既存ベースラインとの数値互換性のため、f_ と cdt_ はステップ開始時の r_ で評価した値を
  // RK4 の k1〜k4 全体で固定して使用する
  f_ = 1.0 - scene_.rBH / r_;
  cdt_ = E_ / f_;

  const double dtStep = integrator_.dLambda;

  // 4次ルンゲ＝クッタ法（RK4）による測地線積分
  const GeodesicDeriv k1 = calcdd2(r_, theta_, dr_, dtheta_, dphi_);
  const GeodesicDeriv k2 = calcdd2(
      r_ + 0.5 * dtStep * k1.dr,
      theta_ + 0.5 * dtStep * k1.dtheta,
      dr_ + 0.5 * dtStep * k1.d2r,
      dtheta_ + 0.5 * dtStep * k1.d2theta,
      dphi_ + 0.5 * dtStep * k1.d2phi);
  const GeodesicDeriv k3 = calcdd2(
      r_ + 0.5 * dtStep * k2.dr,
      theta_ + 0.5 * dtStep * k2.dtheta,
      dr_ + 0.5 * dtStep * k2.d2r,
      dtheta_ + 0.5 * dtStep * k2.d2theta,
      dphi_ + 0.5 * dtStep * k2.d2phi);
  const GeodesicDeriv k4 = calcdd2(
      r_ + dtStep * k3.dr,
      theta_ + dtStep * k3.dtheta,
      dr_ + dtStep * k3.d2r,
      dtheta_ + dtStep * k3.d2theta,
      dphi_ + dtStep * k3.d2phi);

  r_ += (dtStep / 6.0) * (k1.dr + 2.0 * k2.dr + 2.0 * k3.dr + k4.dr);
  theta_ += (dtStep / 6.0) * (k1.dtheta + 2.0 * k2.dtheta + 2.0 * k3.dtheta + k4.dtheta);
  phi_ += (dtStep / 6.0) * (k1.dphi + 2.0 * k2.dphi + 2.0 * k3.dphi + k4.dphi);
  dr_ += (dtStep / 6.0) * (k1.d2r + 2.0 * k2.d2r + 2.0 * k3.d2r + k4.d2r);
  dtheta_ += (dtStep / 6.0) * (k1.d2theta + 2.0 * k2.d2theta + 2.0 * k3.d2theta + k4.d2theta);
  dphi_ += (dtStep / 6.0) * (k1.d2phi + 2.0 * k2.d2phi + 2.0 * k3.d2phi + k4.d2phi);

  // 球座標を直交座標へ変換して位置を更新
  pos_.e[0] = r_ * std::sin(theta_) * std::cos(phi_);
  pos_.e[1] = r_ * std::sin(theta_) * std::sin(phi_);
  pos_.e[2] = r_ * std::cos(theta_);
}

bool Ray::judgeCollision()
{
  // 1. 降着円盤（動径が [rAccretionIn, rAccretionOut] かつ赤道面からの高さ |z| < thicknessTheta）
  const bool rInRange = (r_ >= scene_.rAccretionIn && r_ <= scene_.rAccretionOut);
  const bool heightInRange = (std::abs(pos_.e[2]) < scene_.thicknessTheta);
  if (rInRange && heightInRange)
  {
    color_ = Vec3(255.0, 100.0, 0.0);
    return true;
  }

  // 2. 計算領域の外側境界に到達（脱出）
  if (r_ > scene_.worldSize)
  {
    color_ = Vec3(0.0, 0.0, 0.0);
    return true;
  }

  // 3. 事象の地平面内側へ捕獲、または数値発散
  if (r_ < scene_.rBH || std::isnan(r_))
  {
    color_ = Vec3(0.0, 0.0, 0.0);
    return true;
  }

  return false;
}

void Ray::polarCoordinateTransformer()
{
  r_ = pos_.length();
  if (r_ == 0.0)
  {
    std::cerr << "Error: r=0\n";
    return;
  }

  theta_ = std::acos(pos_.e[2] / r_);
  phi_ = std::atan2(pos_.e[1], pos_.e[0]);
}

Ray::GeodesicDeriv Ray::calcdd2(
    double cr, double ctheta,
    double cdr, double cdtheta, double cdphi) const
{
  GeodesicDeriv D{};

  D.dr = cdr;
  D.dtheta = cdtheta;
  D.dphi = cdphi;

  // シュヴァルツシルト計量のクリストッフェル記号に基づく測地線方程式
  // d^2 x^mu / dlambda^2 + Gamma^mu_{alpha beta} (dx^alpha/dlambda)(dx^beta/dlambda) = 0
  const double sinTheta = std::sin(ctheta);
  const double cosTheta = std::cos(ctheta);

  D.d2r = -(scene_.rBH / (2.0 * cr * cr)) * f_ * cdt_ * cdt_ +
          (scene_.rBH / (2.0 * cr * cr * f_)) * cdr * cdr +
          cr * f_ * (cdtheta * cdtheta + sinTheta * sinTheta * cdphi * cdphi);
  D.d2theta = -2.0 * cdr * cdtheta / cr + sinTheta * cosTheta * cdphi * cdphi;
  D.d2phi = -2.0 * cdr * cdphi / cr - 2.0 / std::tan(ctheta) * cdtheta * cdphi;

  return D;
}

} // namespace bh
