#include "sim_clock.h"
#include "csv_logger.h"
#include "arm2.h"
#include "jacobian2.h"
#include <iostream>
#include <cmath>
#include <algorithm>

static double norm2(double x, double y){
  return x*x + y*y;
}

int main() {
  SimClock clk(0.001);

  Arm2 arm;
  arm.L1 = 1.0;
  arm.L2 = 0.7;
  arm.th1 = 0.3;
  arm.th2 = 0.3;
  arm.w1 = 0.0;
  arm.w2 = 0.0;
  arm.b1 = 0.3;
  arm.b2 = 0.3;

  // Circle target
  const double cx = 1.1;
  const double cy = 0.2;
  const double R = 0.15;
  const double f = 0.25;
  const double w = 2.0 * 3.14159265358979323846 * f;

  // Initialize at t=0 circle target using IK (removes big transient)
  {
    const Vec2 target0{ cx + R * std::cos(0.0), cy + R * std::sin(0.0) };

    double th1d = 0.0, th2d = 0.0;
    // pick one branch; nearest-to-(current) selection also OK
    if (!arm.ik(target0, true, th1d, th2d)) {
        if (!arm.ik(target0, false, th1d, th2d)) {
            std::cerr << "Initial target unreachable.\n";
            return 1;
        }
    }

    arm.th1 = th1d;
    arm.th2 = th2d;
    arm.w1 = 0.0;
    arm.w2 = 0.0;
  }

  std::uint64_t sat1 = 0, sat2 = 0, N = 0;

  // Task space proportional gain (velocity command)
  const double k_task = 2.0; // increase for tighter tracking
  const double v_max = 0.6; // cap task velocity

  // Damping for pseudoinverse
  const double lambda = 0.25;

  // Joint velocity servo torque
  const double k_v = 10.0;

  // Torque saturation
  const double tau_lim = 80.0;

  CsvLogger log("arm2_taskspace.csv");
  log.write_header({"t", "th1", "th2", "w1", "w2", "x", "y", "xt", "yt", "ex", "ey", "err",
                  "w1d", "w2d", "tau1", "tau2"});

  double max_err = 0.0;

  while(clk.t < 10.0){
    const double xt = cx + R * std::cos(w * clk.t);
    const double yt = cy + R * std::sin(w * clk.t);

    const Vec2 ee = arm.fk();
    const double ex = xt - ee.x;
    const double ey = yt - ee.y;
    const double err = std::sqrt(norm2(ex, ey));
    max_err = std::max(max_err, err);

    // Desired task velocity v = k * e (capped)
    double vx = k_task * ex;
    double vy = k_task * ey;
    const double vmag = std::sqrt(norm2(vx, vy));
    if (vmag > v_max && vmag > 0.0){
      const double s = v_max / vmag;
      vx *= s;
      vy *= s;
    }

    // Jacobian
    const J2 J = jacobian(arm);


    // Damped least squares
    // w_d = J^T (J J^T + λ^2 I)^-1 v
    // Compute A = J J^T + λ^2 I (2x2), invert explicitly.
    const double a11 = J.j11*J.j11 + J.j12*J.j12 + lambda*lambda;
    const double a12 = J.j11*J.j21 + J.j12*J.j22;
    const double a21 = a12;
    const double a22 = J.j21*J.j21 + J.j22*J.j22 + lambda*lambda;
    const double det = a11*a22 - a12*a21;
    // det should be > 0 with damping still guard
    if(std::abs(det) < 1e-12) {
      std::cerr << "Determinant too small: " << det << "\n";
    }
    const double inv11 = a22 / det;
    const double inv12 = -a12 / det;
    const double inv21 = -a21 / det;
    const double inv22 = a11 / det;

    // y = inv(A) * v
    const double y1 = inv11*vx + inv12*vy;
    const double y2 = inv21*vx + inv22*vy;

    // w_d = J^T * y
    const double w1d = J.j11*y1 + J.j21*y2;
    const double w2d = J.j12*y1 + J.j22*y2;

    // Velocity servo torque (simple, stable)
    const double tau1 = k_v * (w1d - arm.w1);
    const double tau2 = k_v * (w2d - arm.w2);

    const double tau1s = std::clamp(tau1, -tau_lim, tau_lim);
    const double tau2s = std::clamp(tau2, -tau_lim, tau_lim);

    if (tau1s != tau1) ++sat1;
    if (tau2s != tau2) ++sat2;
    ++N;

    arm.step(tau1s, tau2s, clk.dt);
    log.write_row({clk.t, arm.th1, arm.th2, arm.w1, arm.w2, ee.x, ee.y, xt, yt, ex, ey, err,
                    w1d, w2d, tau1s, tau2s});
    clk.tick();
  }

  std::cout << "Done. Wrote arm2_taskspace.csv\n";
  std::cout << "max_err=" << max_err << "\n";
  std::cout << "sat1=" << (100.0 * sat1 / (double)N) << "% "
          << "sat2=" << (100.0 * sat2 / (double)N) << "%\n";
  return 0;
}
