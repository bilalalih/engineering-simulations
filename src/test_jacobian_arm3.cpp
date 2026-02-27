#include "arm3.h"
#include "jacobian3.h"
#include <iostream>
#include <cmath>
#include <algorithm>

static bool approx(double a, double b, double eps) {
  return std::fabs(a - b) <= eps;
}

int main() {
  Arm3 arm;
  arm.L1 = 1.0; arm.L2 = 0.7; arm.L3 = 0.4;

  // pick a nondegenerate configuration (avoid straight-line singularity)
  arm.th1 = 0.7;
  arm.th2 = -0.8;
  arm.th3 = 0.5;

  const J3 J = jacobian(arm);

  // Finite difference step
  const double h = 1e-6;

  const Vec2 p0 = arm.fk();

  // d/dth1
  Arm3 a1 = arm;
  a1.th1 += h;
  const Vec2 p1 = a1.fk();
  const double dx1 = (p1.x - p0.x) / h;
  const double dy1 = (p1.y - p0.y) / h;

  // d/dth2
  Arm3 a2 = arm;
  a2.th2 += h;
  const Vec2 p2 = a2.fk();
  const double dx2 = (p2.x - p0.x) / h;
  const double dy2 = (p2.y - p0.y) / h;

  // d/dth3
  Arm3 a3 = arm;
  a3.th3 += h;
  const Vec2 p3 = a3.fk();
  const double dx3 = (p3.x - p0.x) / h;
  const double dy3 = (p3.y - p0.y) / h;

  // Compare with analytic J
  // J = [dx/dth1 dx/dth2 dx/dth3;
  //      dy/dth1 dy/dth2 dy/dth3]
  const double eps = 1e-5; // should pass

  int fails = 0;

  auto check = [&](const char* name, double fd, double an){
    const bool ok = approx(fd, an, eps);
    if (!ok) {
      std::cerr << "FAIL " << name << " fd=" << fd << " an=" << an
                     << " |diff|=" << std::fabs(fd - an) << "\n";
      ++fails;
    }
  };

  check("J11", dx1, J.j11);
  check("J21", dy1, J.j21);

  check("J12", dx2, J.j12);
  check("J22", dy2, J.j22);

  check("J13", dx3, J.j13);
  check("J23", dy3, J.j23);

  if (fails == 0) {
    std::cout << "Jacobian Arm3 finite-difference test PASSED. \n";
    return 0;
  }

  std::cerr << "Jacobian Arm3 finite-difference test FAILED. fails=" << fails << "\n";
  return 1;
}
