#include "sim_clock.h"
#include "csv_logger.h"
#include "arm2.h"
#include "jacobian2.h"
#include <iostream>
#include <cmath>
#include <algorithm>

static double wrap_pi(double a) {
  const double pi = 3.14159265358979323846;
  const double two_pi = 2.0 * pi;
  a = fmod(a + pi, two_pi);
  if (a < 0) a += two_pi;
  return a - pi;
}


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
  double max_err = 0.0;
  double sum_err = 0.0;
  std::uint64_t cnt_err = 0;
  double max_err_steady = 0.0;


  // Task space PD
  const double k_task_p = 5.0;   // start here
  const double k_task_d = 0.3;   // start here
  const double v_max    = 1.0;   // allow slightly higher

  // Damping for pseudoinverse
  const double lambda = 0.20;

  // Joint velocity servo torque
  const double k_v = 14.0;

  // Torque saturation
  const double tau_lim = 80.0;

  const double th1_0 = 0.6; // preferred posture
  const double th2_0 = 0.6;
  const double k_ns = 0.0;  // nullspace strength (start 1.0-3.0)

  CsvLogger log("arm2_taskspace_ns.csv");
  log.write_header({"t", "th1", "th2", "w1", "w2", "x", "y", "xt", "yt", "err", "w1_task", "w2_task", "w1_ns",
    "w2_ns", "w1d", "w2d", "tau1", "tau2"});

  while(clk.t < 10.0) {
    const double xt = cx + R * std::cos(w * clk.t);
    const double yt = cy + R * std::sin(w * clk.t);

    const Vec2 ee = arm.fk();
    const double ex = xt - ee.x;
    const double ey = yt - ee.y;
    const double err = std::sqrt(norm2(ex, ey));
    max_err = std::max(max_err, err);

    // Jacobian
    const J2 J = jacobian(arm);

    const double vx_cur = J.j11 * arm.w1 + J.j12 * arm.w2;
    const double vy_cur = J.j21 * arm.w1 + J.j22 * arm.w2;

    double vx = k_task_p * ex - k_task_d * vx_cur;
    double vy = k_task_p * ey - k_task_d * vy_cur;

    const double vmag = std::sqrt(norm2(vx, vy));
    if (vmag > v_max && vmag > 0.0){
      const double s = v_max / vmag;
      vx *= s;
      vy *= s;
    }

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

    // w_task = J^T * y
    const double w1_task = J.j11*y1 + J.j21*y2;
    const double w2_task = J.j12*y1 + J.j22*y2;

    // Build J+ explicitly: Jplus = J^T * inv(A)
    // inv(A) = [inv11 inv12; inv21 inv22]
    const double jp11 = J.j11*inv11 + J.j21*inv21;
    const double jp12 = J.j11*inv12 + J.j21*inv22;
    const double jp21 = J.j12*inv11 + J.j22*inv21;
    const double jp22 = J.j12*inv12 + J.j22*inv22;

    // Compute M = Jplus * J (2x2)
    const double m11 = jp11*J.j11 + jp12*J.j21;
    const double m12 = jp11*J.j12 + jp12*J.j22;
    const double m21 = jp21*J.j11 + jp22*J.j21;
    const double m22 = jp12*J.j12 + jp22*J.j22;

    // P = I - M
    const double p11 = 1.0 - m11;
    const double p12 = 0.0 - m12;
    const double p21 = 0.0 - m21;
    const double p22 = 1.0 - m22;

    // Nullspace posture velocity: w_ns_raw = k_ns * (theta0 - thetha)
    const double e_th1 = wrap_pi(th1_0 - arm.th1);
    const double e_th2 = wrap_pi(th2_0 - arm.th2);

    const double w1_ns_raw = k_ns * e_th1;
    const double w2_ns_raw = k_ns * e_th2;

    // Project into nullspace w_ns = P * w_ns_raw
    const double w1_ns = p11*w1_ns_raw + p12*w2_ns_raw;
    const double w2_ns = p21*w1_ns_raw + p22*w2_ns_raw;

    // Total desired joint rates
    const double w1d = w1_task + w1_ns;
    const double w2d = w2_task + w2_ns;

    // Velocity servo torque (simple, stable)
    const double tau1 = k_v * (w1d - arm.w1);
    const double tau2 = k_v * (w2d - arm.w2);

    const double tau1s = std::clamp(tau1, -tau_lim, tau_lim);
    const double tau2s = std::clamp(tau2, -tau_lim, tau_lim);

    if (tau1s != tau1) ++sat1;
    if (tau2s != tau2) ++sat2;
    ++N;

    if (clk.t >= 2.0) {
      sum_err += err;
      ++cnt_err;
      if (err > max_err_steady) max_err_steady = err;
    }

    arm.step(tau1s, tau2s, clk.dt);
    log.write_row({clk.t, arm.th1, arm.th2, arm.w1, arm.w2, ee.x, ee.y, xt, yt, err,
                    w1_task, w2_task, w1_ns, w2_ns, w1d, w2d, tau1s, tau2s});
    clk.tick();
  }

  std::cout << "Done. Wrote arm2_taskspace.csv\n";
  std::cout << "max_err=" << max_err << "\n";
  std::cout << "mean_err_steady=" << (sum_err / (double)cnt_err) << "\n";
  std::cout << "max_err_steady=" << max_err_steady << "\n";
  std::cout << "sat1=" << (100.0 * sat1 / (double)N) << "% "
          << "sat2=" << (100.0 * sat2 / (double)N) << "%\n";
  return 0;
}
