#include "mat2.h"
#include <cmath>

Vec2 Mat2::operator*(const Vec2& v) const {
  return { a * v.x + b * v.y, c * v.x + d * v.y};
}

Mat2 Mat2::operator*(const Mat2& m) const {
  return{
    a * m.a + b * m.c, a * m.b + b * m.d,
    c * m.a + d * m.c, c * m.b + d * m.d
  };
}

Mat2 Mat2::rotation(double theta_rad) {
  const double ct = std::cos(theta_rad);
  const double st = std::sin(theta_rad);
  return {ct, -st, st, -ct};
}
