#pragma once
#include <iostream>

struct Vec2 {
  double x = 0.0;
  double y = 0.0;

  Vec2() = default;
  Vec2(double x_, double y_): x(x_), y(y_) {}

  Vec2 operator+(const Vec2& rhs) const;
  Vec2 operator-(const Vec2& rhs) const;
  Vec2 operator*(double s) const;

  double dot(const Vec2& rhs) const;
  double norm2() const;


};

std::ostream& operator<<(std::ostream& os, const Vec2& v);


