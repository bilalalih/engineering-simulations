#include "sim_clock.h"
#include "csv_logger.h"
#include "arm3.h"
#include "arm2.h"
#include "jacobian3.h"
#include <iostream>
#include <cmath>
#include <algorithm>
#include <cstdint>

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

  Arm3 arm;
  arm.L1 = 1.0, arm.L2 = 0.7, arm.L3 = 0.4;
  arm.th1 = 0.6, arm.th2 = -0.4, arm.th3 = 0.2;
  arm.w1 = arm.w2 = arm.w3 = 0.0;
  arm.b1 = arm.b2 = arm.b3 = 0.3;

  // Circle target
  const double cx = 1.95, cy = 0.00, R = 0.12;
  const double f = 0.25;
  const double w = 2.0 * 3.14159265358979323846 * f;

  // Initialize near target at t=0 using Arm2 IK on equivalent 2-link (L1, L2 + L3)
  {
    const Vec2 target0{ cx + R * std::cos(0.0), cy + R * std::sin(0.0) }; // at t=0: cos=1, sin=0

    Arm2 a2;
    a2.L1 = arm.L1;
    a2.L2 = arm.L2 + arm.L3;
    double th1d = 0.0, th2d = 0.0;
    // pick one branch; nearest-to-(current) selection also OK
    if (!a2.ik(target0, true, th1d, th2d)) {
        if (!a2.ik(target0, false, th1d, th2d)) {
            std::cerr << "Initial target unreachable.\n";
            return 1;
        }
    }

    arm.th1 = th1d;
    arm.th2 = th2d;
    arm.th3 = 0.0;
    arm.w1 = arm.w2 = arm.w3 = 0.0;
  }


  // Task space PD -> desired end-effector velocity
  const double k_task_p = 5.0;
  const double k_task_d = 0.3;
  const double v_max    = 1.0;

  // Adaptive damping parameters
  const double lambda_min = 0.02; // baseline damping
  const double lambda_max = 0.40; // safety damping cap
  const double sigma0_sq = 0.02;  // threshold on sigma_min^2 where damping ramps up

  // Joint velocity servo (w_d -> tau)
  const double k_v = 14.0;

  // Nullspace posture target and gain
  const double th1_0 = 0.6, th2_0 = -0.4, th3_0 = 0.2;
  const double k_ns = 0.06; // nullspace posture bias

  const double k_w = 60.0;  // acceleration-level velocity tracking gain (try 40–120)

  // Torque saturation
  const double tau_lim = 80.0;

  CsvLogger log("arm3_taskspace_ns.csv");
  log.write_header({"t",
    "th1", "th2","th3",
    "w1", "w2","w3",
    "x", "y",
    "xt", "yt", "err",
    "lambda", "sigma_min_sq",
    "vx_cur", "vy_cur",
    "vxff", "vyff",
    "w1_task", "w2_task", "w3_task",
    "w1_ns","w2_ns", "w3_ns",
    "w1d", "w2d", "w3d",
    "tau1", "tau2", "tau3"});

  double max_err = 0.0;
  double sum_err_steady = 0.0;
  std::uint64_t cnt_steady = 0;
  double max_err_steady = 0.0;
  double sum_posture = 0.0;
  std::uint64_t cnt_posture = 0;

  std::uint64_t sat1 = 0, sat2 = 0, sat3 = 0, N = 0;

  double w1d_prev = 0.0, w2d_prev = 0.0, w3d_prev = 0.0;
  bool has_prev_wd = false;

  while(clk.t < 10.0) {
    const double xt = cx + R * std::cos(w * clk.t);
    const double yt = cy + R * std::sin(w * clk.t);

    // circle target velocity (feedforward)
    const double vxff = -R * w * std::sin(w * clk.t);
    const double vyff = R * w * std::cos(w * clk.t);

    const Vec2 ee = arm.fk();
    const double ex = xt - ee.x;
    const double ey = yt - ee.y;
    const double err = std::sqrt(norm2(ex, ey));
    max_err = std::max(max_err, err);

    // Gate
    const double err_on  = 0.10; // start enabling
    const double err_off = 0.20; // fully disable above this

    double g = 1.0;
    if (err >= err_off) g = 0.0;
    else if (err > err_on) g = (err_off - err) / (err_off - err_on); // linear ramp

    if (clk.t >= 2.0) {
      sum_err_steady += err;
      ++cnt_steady;
      max_err_steady = std::max(max_err_steady, err);
    }
    // Jacobian
    const J3 J = jacobian(arm);

    // Current end-effector velocity v_cur = J * w
    const double vx_cur = J.j11 * arm.w1 + J.j12 * arm.w2 + J.j13 * arm.w3;
    const double vy_cur = J.j21 * arm.w1 + J.j22 * arm.w2 + J.j23 * arm.w3;

    // Desired task velocity v = Kp*e - Kd*v_cur (capped)
    double vx = vxff + k_task_p * ex - k_task_d * (vx_cur - vyff);
    double vy = vyff + k_task_p * ey - k_task_d * (vy_cur - vyff);
    const double vmag = std::sqrt(norm2(vx, vy));
    if (vmag > v_max && vmag > 0.0){
      const double s = v_max / vmag;
      vx *= s;
      vy *= s;
    }

    // JJ^T (2x2) without damping
    const double jj11 = J.j11*J.j11 + J.j12*J.j12 + J.j13*J.j13;
    const double jj12 = J.j11*J.j21 + J.j12*J.j22 + J.j13*J.j23;
    const double jj21 = jj12;
    const double jj22 = J.j21*J.j21 + J.j22*J.j22 + J.j23*J.j23;

    // Eigenvalues of 2x2 SPD matrix JJ^T give sigma^2
    const double tr = jj11 + jj22;
    const double det = jj11*jj22 - jj12*jj21;
    // det guard
    if(std::abs(det) < 1e-12) {
      std::cerr << "Determinant too small: " << det << "\n";
    }
    // Numerical guard
    const double disc = std::max(0.0, tr*tr - 4.0*det);
    const double sqrt_disc = std::sqrt(disc);

    // sigma_min^2 = 0.5*(tr - sqrt(tr^2 - 4*det))
    const double sigma_min_sq = 0.5 * (tr - sqrt_disc);

    // Adaptive lambda: ramp up when sigma_min^2 drops below sigma0_sq
    double lambda = lambda_min;
    if(sigma_min_sq < sigma0_sq) {
      const double r = (sigma0_sq - sigma_min_sq) / sigma0_sq; // in [0, 1+] ideally
      const double lam = lambda_min + (lambda_max - lambda_min) * std::clamp(r, 0.0, 1.0);
      lambda = lam;
    }

    // A = JJ^T + λ^2 I
    const double a11 = jj11 + lambda*lambda;
    const double a12 = jj12;
    const double a21 = jj21;
    const double a22 = jj22 + lambda*lambda;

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
    const double w3_task = J.j13*y1 + J.j23*y2;

    // Build J+ explicitly: Jplus = J^T * inv(A)
    // inv(A) = [inv11 inv12; inv21 inv22]
    const double jp11 = J.j11*inv11 + J.j21*inv21;
    const double jp12 = J.j11*inv12 + J.j21*inv22;
    const double jp21 = J.j12*inv11 + J.j22*inv21;
    const double jp22 = J.j12*inv12 + J.j22*inv22;
    const double jp31 = J.j13*inv11 + J.j23*inv22;
    const double jp32 = J.j13*inv11 + J.j23*inv22;


    // Compute M = Jplus * J (3x3)
    const double m11 = jp11*J.j11 + jp12*J.j21;
    const double m12 = jp11*J.j12 + jp12*J.j22;
    const double m13 = jp11*J.j13 + jp12*J.j23;

    const double m21 = jp21*J.j11 + jp22*J.j21;
    const double m22 = jp12*J.j12 + jp22*J.j22;
    const double m23 = jp21*J.j11 + jp22*J.j23;

    const double m31 = jp31*J.j11 + jp32*J.j21;
    const double m32 = jp31*J.j12 + jp32*J.j22;
    const double m33 = jp31*J.j13 + jp32*J.j23;

    // P = I - M
    const double p11 = 1.0 - m11, p12 = 0.0 - m12, p13 = 0.0 - m13;
    const double p21 = 0.0 - m21, p22 = 1.0 - m22, p23 = 0.0 - m23;
    const double p31 = 0.0 - m31, p32 = 0.0 - m23, p33 = 1.0 - m33;

    // Nullspace posture velocity
    const double e1 = wrap_pi(th1_0 - arm.th1);
    const double e2 = wrap_pi(th2_0 - arm.th2);
    const double e3 = wrap_pi(th3_0 - arm.th3);
    const double posture_err = std::sqrt(e1*e1 + e2*e2 + e3*e3);

    sum_posture += posture_err;
    ++cnt_posture;

    const double w1_ns_raw = g * k_ns * e1;
    const double w2_ns_raw = g * k_ns * e2;
    const double w3_ns_raw = g * k_ns * e3;

    // Project into nullspace w_ns = P * w_ns_raw
    const double w1_ns = p11*w1_ns_raw + p12*w2_ns_raw + p13*w3_ns_raw;
    const double w2_ns = p21*w1_ns_raw + p22*w2_ns_raw + p23*w3_ns_raw;
    const double w3_ns = p31*w1_ns_raw + p32*w2_ns_raw + p33*w3_ns_raw;

    // Total desired joint rates
    const double w1d = w1_task + w1_ns;
    const double w2d = w2_task + w2_ns;
    const double w3d = w3_task + w3_ns;

    // Estimate desired joint accelerations (finite difference)
    double w1d_dot = 0.0, w2d_dot = 0.0, w3d_dot = 0.0;
    if (has_prev_wd){
      w1d_dot = (w1d - w1d_prev) / clk.dt;
      w2d_dot = (w2d - w2d_prev) / clk.dt;
      w3d_dot = (w3d - w3d_prev) / clk.dt;
    }

    // Acceleration command: wdot_cmd = wdot_d + k_w*(w_d - w)
    const double a1_cmd = w1d_dot + k_w * (w1d - arm.w1);
    const double a2_cmd = w2d_dot + k_w * (w2d - arm.w2);
    const double a3_cmd = w3d_dot + k_w * (w3d - arm.w3);

    // Computed torque: tau= a_cmd + b*w
    const double tau1 = a1_cmd + arm.b1 * arm.w1;
    const double tau2 = a2_cmd + arm.b2 * arm.w2;
    const double tau3 = a3_cmd + arm.b3 * arm.w3;

    // Update prev desired rates
    w1d_prev = w1d; w2d_prev = w2d; w3d_prev = w3d;
    has_prev_wd = true;

    const double tau1s = std::clamp(tau1, -tau_lim, tau_lim);
    const double tau2s = std::clamp(tau2, -tau_lim, tau_lim);
    const double tau3s = std::clamp(tau3, -tau_lim, tau_lim);

    if (tau1s != tau1) ++sat1;
    if (tau2s != tau2) ++sat2;
    if (tau3s != tau3) ++sat3;
    ++N;

    arm.step(tau1s, tau2s, tau3s, clk.dt);
    log.write_row({clk.t, arm.th1, arm.th2, arm.th3, arm.w1, arm.w2, arm.w3, ee.x, ee.y,
     xt, yt, err,
     lambda, sigma_min_sq,
     vx_cur, vy_cur,
     vxff, vyff,
                    w1_task, w2_task, w3_task,
                    w1_ns, w2_ns, w3_ns,
                    w1d, w2d, w3d,
                    tau1s, tau2s, tau3s});
    clk.tick();
  }

  std::cout << "Done. Wrote arm3_taskspace.csv\n";
  std::cout << "max_err=" << max_err << "\n";

  if (cnt_steady > 0) {
    std::cout << "mean_err_steady=" << (sum_err_steady / (double)cnt_steady) << "\n";
    std::cout << "max_err_steady=" << max_err_steady << "\n";
  }

  std::cout << "sat1=" << (100.0 * sat1 / (double)N) << "% "
            << "sat2=" << (100.0 * sat2 / (double)N) << "%"
          << "sat3=" << (100.0 * sat3 / (double)N) << "%\n";

  std::cout << "mean_posture_err_steady=" << (sum_posture / (double)cnt_posture) << "\n";

  return 0;
}
