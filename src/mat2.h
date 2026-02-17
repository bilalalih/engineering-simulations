#pragma once
#include "vec2.h"

struct Mat2 {
  // Row structure
  // [ a b ]
  // [ c d ]
  double a = 1.0, b = 0.0;
  double c = 0.0, d = 1.0;

  Mat2() = default;
  Mat2(double a_, double b_, double c_, double d_) : a(a_), b(b_), c(c_), d(d_) {}

  Vec2 operator*(const Vec2& v) const;
  Mat2 operator*(const Mat2& m) const;

  static Mat2 rotation(double theta_rad);
};
