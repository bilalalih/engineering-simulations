#include "arm3.h"
#include "jacobian3.h"
#include <iostream>
#include <cmath>
#include <algorithm>

// Multiply v = J * w (J is 2x3, w is 3x1)
static void J_times_w(const J3& J, double w1, double w2, double w3, double& vx, double& vy) {
  vx = J.j11*w1 + J.j12*w2 + J.j13*w3;
  vy = J.j21*w1 + J.j22*w2 + J.j23*w3;
}

static double norm2(double x, double y) { return x*x + y*y; }

int main() {
  Arm3 arm;
  arm.L1 = 1.0; arm.L2 = 0.7; arm.L3 = 0.4;

  // Non-singular-ish posture
  arm.th1 = 0.7;
  arm.th2 = -0.8;
  arm.th3 = 0.5;

  const J3 J = jacobian(arm);

  // choose a task velocity to test
  const double vx_des = 0.30;
  const double vy_des = -0.15;

  // DLS damping (match your controller typical value)
  const double lambda = 0.12;

  // Compute A = J J^T + λ^2 I (2x2)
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
  const double y1 = inv11*vx_des + inv12*vy_des;
  const double y2 = inv21*vx_des + inv22*vy_des;

  // w_task = J^T * y (3x1)
  const double w1 = J.j11*y1 + J.j21*y2;
  const double w2 = J.j12*y1 + J.j22*y2;
  const double w3 = J.j13*y1 + J.j23*y2;

  // Reconstruct velocity v_hat = J * w_task
  double vx_hat = 0.0; double vy_hat = 0.0;
  J_times_w(J, w1, w2, w3, vx_hat, vy_hat);

  const double ex = vx_des - vx_hat;
  const double ey = vy_des - vy_hat;

  const double vmag = std::sqrt(norm2(vx_des, vy_des));
  const double emag = std::sqrt(norm2(ex, ey));

  // Relative error metric
  const double rel = (vmag > 1e-12)? (emag / vmag) : emag;

  std::cout << "v_des=(" << vx_des << "," << vy_des << ")\n";
  std::cout << "v_hat=(" << vx_hat << "," << vy_hat << ")\n";
  std::cout << "err=(" << ex << "," << ey << ") |err|=" << emag << " rel=" << rel << "\n";

  // Pass condition: relative error should be small in a regular posture
  // With damping lambda=0.12, rel < ~0.15 is a reasonable engineering bound
  const double rel_max = 0.15;
  if (rel < rel_max) {
    std::cout << "DLS mapping test PASSED. \n";
    return 0;
  }
  std::cerr << "DLS mapping test FAILED. rel=" << rel << ">=" << rel_max << "\n";
  return 1;
}
