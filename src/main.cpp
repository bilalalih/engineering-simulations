#include "mat2.h"
#include "vec2.h"
#include <iostream>

int main() {
  Vec2 v{1.0, 0.0};
  Mat2 R = Mat2::rotation(3.14159265358979323846 / 4.0);
  Vec2 out = R * v;

  std::cout << "v = " << v << "\n";
  std::cout << "R(45deg)*v = " << out << "\n";

  return 0;
}
