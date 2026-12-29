#pragma once

#include <cmath>
#include <iostream>

namespace bh
{

/**
 * @brief 3次元ベクトルおよびRGBカラーを表す軽量クラス。
 */
class Vec3
{
public:
  /// ベクトルの各成分 (x, y, z) または (R, G, B)
  double e[3];

  /// ゼロベクトル (0, 0, 0) で初期化する
  constexpr Vec3() : e{0.0, 0.0, 0.0} {}

  /// 指定した3成分 (e0, e1, e2) で初期化する
  constexpr Vec3(double e0, double e1, double e2) : e{e0, e1, e2} {}

  /// 第1成分（X座標またはRチャンネル）を返す
  constexpr double x() const { return e[0]; }

  /// 第2成分（Y座標またはGチャンネル）を返す
  constexpr double y() const { return e[1]; }

  /// 第3成分（Z座標またはBチャンネル）を返す
  constexpr double z() const { return e[2]; }

  /// 各成分の符号を反転したベクトルを返す
  constexpr Vec3 operator-() const { return Vec3(-e[0], -e[1], -e[2]); }

  /// インデックス i (0..2) の成分を読み取る
  constexpr double operator[](int i) const { return e[i]; }

  /// インデックス i (0..2) の成分への参照を返す
  double &operator[](int i) { return e[i]; }

  /// 別のベクトル v を要素ごとに加算する
  Vec3 &operator+=(const Vec3 &v)
  {
    e[0] += v.e[0];
    e[1] += v.e[1];
    e[2] += v.e[2];
    return *this;
  }

  /// スカラー倍 t を各成分に掛ける
  Vec3 &operator*=(double t)
  {
    e[0] *= t;
    e[1] *= t;
    e[2] *= t;
    return *this;
  }

  /// スカラー t で各成分を割る
  Vec3 &operator/=(double t)
  {
    return *this *= 1.0 / t;
  }

  /// デバッグ用に成分を標準出力へ表示する
  void displayInfo() const;

  /// ユークリッドノルム（ベクトルの長さ）を返す
  double length() const
  {
    return std::sqrt(length_squared());
  }

  /// ユークリッドノルムの2乗（平方根を取らない高速版）を返す
  constexpr double length_squared() const
  {
    return e[0] * e[0] + e[1] * e[1] + e[2] * e[2];
  }
};

// Vec3 ユーティリティ関数（ADL により bh::Vec3 に対してそのまま解決される）

/// ストリームへ "x y z" 形式で出力する
inline std::ostream &operator<<(std::ostream &out, const Vec3 &v)
{
  return out << v.e[0] << ' ' << v.e[1] << ' ' << v.e[2];
}

/// 2つのベクトルの要素ごとの和 u + v を返す
constexpr inline Vec3 operator+(const Vec3 &u, const Vec3 &v)
{
  return Vec3(u.e[0] + v.e[0], u.e[1] + v.e[1], u.e[2] + v.e[2]);
}

/// 2つのベクトルの要素ごとの差 u - v を返す
constexpr inline Vec3 operator-(const Vec3 &u, const Vec3 &v)
{
  return Vec3(u.e[0] - v.e[0], u.e[1] - v.e[1], u.e[2] - v.e[2]);
}

/// 2つのベクトルの要素ごとの積（アダマール積）を返す
constexpr inline Vec3 operator*(const Vec3 &u, const Vec3 &v)
{
  return Vec3(u.e[0] * v.e[0], u.e[1] * v.e[1], u.e[2] * v.e[2]);
}

/// スカラー t とベクトル v の積を返す
constexpr inline Vec3 operator*(double t, const Vec3 &v)
{
  return Vec3(t * v.e[0], t * v.e[1], t * v.e[2]);
}

/// ベクトル v とスカラー t の積を返す
constexpr inline Vec3 operator*(const Vec3 &v, double t)
{
  return t * v;
}

/// ベクトル v をスカラー t で割った商を返す
constexpr inline Vec3 operator/(const Vec3 &v, double t)
{
  return (1.0 / t) * v;
}

/// 2つのベクトル u, v の内積を返す
constexpr inline double dot(const Vec3 &u, const Vec3 &v)
{
  return u.e[0] * v.e[0] + u.e[1] * v.e[1] + u.e[2] * v.e[2];
}

/// 2つのベクトル u, v の外積（右手系）を返す
constexpr inline Vec3 cross(const Vec3 &u, const Vec3 &v)
{
  return Vec3(u.e[1] * v.e[2] - u.e[2] * v.e[1],
              u.e[2] * v.e[0] - u.e[0] * v.e[2],
              u.e[0] * v.e[1] - u.e[1] * v.e[0]);
}

/// ベクトル v を長さ1に正規化した単位ベクトルを返す
inline Vec3 unitVector(const Vec3 &v)
{
  return v / v.length();
}

} // namespace bh
