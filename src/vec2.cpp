#include "vec2.h"
#include <cmath>

Vec2 Vec2::operator+(const Vec2& rhs) const {
  return {x + rhs.x, y + rhs.y};
}

Vec2 Vec2::operator-(const Vec2& rhs) const {
  return {x - rhs.x, y - rhs.y};
}

Vec2 Vec2::operator*(double s) const {
  return {x * s, y * s};
}


double Vec2::dot(const Vec2& rhs) const {
  return x * rhs.x + y * rhs.y;
}

double Vec2::norm2() const {
  return this->dot(*this);
}

std::ostream& operator<<(std::ostream& os, const Vec2& v) {
  os << "Vec2(" << v.x << "," << v.y << ")";
  return os;
}
