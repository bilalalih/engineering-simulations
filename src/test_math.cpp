#include "vec2.h"
#include "mat2.h"
#include <cmath>
#include <iostream>

static bool approx(double x, double y, double eps = 1e-9) {
  return std::fabs(x - y) <= eps;
}

static int require(bool cond, const char* msg) {
  if(!cond){
    std::cerr << "FAIL: " << msg << "\n";
    return 1;
  }
  return 0;
}

int main() {
  int rc = 0;

  // Vec ops
  {
    Vec2 a{1.0, 2.0};
    Vec2 b{3.0, 5.0};

    Vec2 c = a + b;
    rc |= require(approx(c.x, 4.0) && approx(c.y, 7.0), "Vec2 add");

    Vec2 d = b - a;
    rc |= require(approx(d.x, 2.0) && approx(d.y, 3.0), "Vec2 sub");

    Vec2 e = a * 2.0;
    rc |= require(approx(e.x, 2.0) && approx(e.y, 4.0), "Vec2 scalar mul");

    rc |= require(approx(a.dot(b), 1.0*3.0 + 2.0*5.0), "Vec2 dot");
  }
  // Matrix mul
  {
    Mat2 A{1.0, 2.0, 3.0, 4.0};
    Mat2 B{5.0, 6.0, 7.0, 8.0};

    Mat2 C = A * B;
    rc |= require(approx(C.a, 19.0) && approx(C.b, 22.0) && approx(C.c, 43.0) && approx(C.d, 50.0) , "Mat2 matrix mul");
  }

  // Rotation: rotate (1, 0) by 90deg -> (0, 1)
  {
    const double pi = 3.14159265358979323846;
    Mat2 R = Mat2::rotation(pi / 2.0);
    Vec2 v{1.0, 0.0};
    Vec2 out = R * v;

    rc |= require(std::fabs(out.x) < 1e-9 && approx(out.y, 1.0, 1e-9), "Rotation 90deg");
  }

  if (rc == 0) {
    std::cout << "All math tests PASSED. \n";
    return 0;
  }
  return rc;
}
