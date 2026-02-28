#include "arm3.h"
#include "jacobian3.h"
#include <iostream>
#include <cmath>
#include <algorithm>

static double norm2(double x, double y){ return x*x + y*y; }
static double norm3(double m, double n, double p){ return std::sqrt(m*m + n*n + p*p); }

int main() {
  Arm3 arm;
  arm.L1 = 1.0; arm.L2 = 0.7; arm.L3 = 0.4;

  // Near singular: almost fully stretched along x-axis
  // (not exactly singular to avoid pure numerical pathologies)
  arm.th1 = 0.01;
  arm.th2 = -0.01;
  arm.th3 = 0.01;

  const J3 J = jacobian(arm);

  // Task velocity that tries to move "up" (often hard near search)
  const double vx_des = 0.2;
  const double vy_des = 0.0;

  const double vmag = std::sqrt(norm2(vx_des, vy_des));

  auto run_lambda = [&](double lambda) {
    // A = J J^T + λ^2 I (2x2)
    const double a11 = J.j11*J.j11 + J.j12*J.j12 + J.j13*J.j13 + lambda*lambda;
    const double a12 = J.j11*J.j21 + J.j12*J.j22 + J.j13*J.j23;
    const double a21 = a12;
    const double a22 = J.j21*J.j21 + J.j22*J.j22 + J.j23*J.j23 + lambda*lambda;

    const double det = a11*a22 - a12*a21;
    const double inv11 = a22 / det;
    const double inv12 = -a12 / det;
    const double inv21 = -a21 / det;
    const double inv22 = a11 / det;

    // y = inv(A) * v
    const double y1 = inv11*vx_des + inv12 * vy_des;
    const double y2 = inv21*vx_des + inv22 * vy_des;

    // w = J^T * y
    const double w1 = J.j11*y1 + J.j21*y2;
    const double w2 = J.j12*y1 + J.j22*y2;
    const double w3 = J.j13*y1 + J.j23*y2;

    // v_hat = J * w
    const double vx_hat = J.j11*w1 + J.j12*w2 + J.j13*w3;
    const double vy_hat = J.j21*w1 + J.j22*w2 + J.j23*w3;

    const double ex = vx_des - vx_hat;
    const double ey = vy_des - vy_hat;
    const double emag = std::sqrt(norm2(ex, ey));
    const double rel = (vmag > 1e-12) ? (emag / vmag): emag;
    const double wnorm = norm3(w1, w2, w3);

    std::cout << lambda << "," << rel << "," << wnorm << "," << vx_hat << "," << vy_hat << "\n";
  };

  std::cout << "lambda,rel,wnorm,vx_hat,vy_hat\n ";
  run_lambda(0.0);
  run_lambda(0.01);
  run_lambda(0.05);
  run_lambda(0.12);
  run_lambda(0.25);
  run_lambda(0.50);

  return 0;
}

