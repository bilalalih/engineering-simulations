#include "sim_clock.h"
#include "arm3.h"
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

static double norm2(double x, double y) { return x*x + y*y; }
static double norm3(double a, double b, double c) { return std::sqrt(a*a + b*b + c*c); }

int main() {
  SimClock clk(0.001);

  Arm3 arm;
  arm.L1 = 1.0; arm.L2 = 0.7; arm.L3 = 0.4;
  arm.b1 = arm.b2 = arm.b3 = 0.3;

  // Model
  Arm3 model = arm;

  model.m1 *= 1.2;
  model.m2 *= 0.8;
  model.m3 *= 1.3;

  model.I1 *= 1.1;
  model.I2 *= 0.9;
  model.I3 *= 1.2;

  // Circle
  const double cx = 1.1, cy = 0.2, R = 0.15;
  const double f = 0.8;
  const double w = 2.0 * 3.14159265358979323846 * f;

  // Controller (match your best-performing setup)
  const double k_task_p = 5.0;
  const double k_task_d = 0.3;
  const double v_max    = 1.6;

  const double lambda = 0.15;

  // PD acceleration command terms
  const double k_w = 15.0;

  // Nullspace posture + gating (balanced)
  const double th1_0 = 0.6, th2_0 = -0.4, th3_0 = 0.2;
  const double k_ns = 0.06;
  const double err_on = 0.10;
  const double err_off = 0.20;

  // Torque limit
  const double tau_lim = 200.0;

  const double dist_amp = 0.2; // Nm-Equivalent in your unit plant
  const double dist_f = 6.0; // Hz

  // Initialize near t=0 circle target using Arm2-equivalent (L2+L3)
  {
    const double xt0 = cx + R;
    const double yt0 = cy;

    // Simple heuristic init close to target (good enough):
    // Put arm roughly pointing at target. This avoids a big transient
    const double ang = std::atan2(yt0, xt0);
    arm.th1 = ang;
    arm.th2 = 0.0;
    arm.th3 = 0.0;
    arm.w1 = arm.w2 = arm.w3 = 0.0;
  }

  double th1_d = arm.th1, th2_d = arm.th2, th3_d = arm.th3;
  // For computed torque derivative
  double w1d_prev = 0.0, w2d_prev = 0.0, w3d_prev = 0.0;
  bool has_prev_wd = false;

  // Metrics
  double max_err = 0.0;
  double sum_err_steady = 0.0;
  std::uint64_t cnt_steady = 0;
  double max_err_steady = 0.0;

  std::uint64_t sat1 = 0, sat2 = 0, sat3 = 0, N = 0;

  while (clk.t < 10.0){
    const double xt = cx + R * std::cos(w * clk.t);
    const double yt = cy + R * std::sin(w * clk.t);

    // Feedforward
    const double vxff = -R * w * std::sin(w * clk.t);
    const double vyff = R * w * std::cos(w * clk.t);

    const Vec2 ee = arm.fk();
    const double ex = xt - ee.x;
    const double ey = yt - ee.y;
    const double err = std::sqrt(norm2(ex, ey));

    max_err = std::max(max_err, err);
    if (clk.t >= 2.0) {
      sum_err_steady += err;
      ++cnt_steady;
      max_err_steady = std::max(max_err_steady, err);
    }

    const J3 J = jacobian(arm);

    // Current EE vel
    const double vx_cur = J.j11*arm.w1 + J.j12*arm.w2 + J.j13*arm.w3;
    const double vy_cur = J.j21*arm.w1 + J.j22*arm.w2 + J.j23*arm.w3;

    // task vel cmd with feedforward
    double vx = vxff + k_task_p * ex - k_task_d * (vx_cur - vxff);
    double vy = vyff + k_task_p * ey - k_task_d * (vy_cur - vyff);

    // cap
    const double vmag = std::sqrt(norm2(vx, vy));
    if (vmag > v_max && vmag > 0.0) {
      const double s = v_max / vmag;
      vx *= s; vy *= s;
    }

    // DLS score: w_task = J^T (JJ^T + λ^2 I)^-1 v
    const double a11 = J.j11*J.j11 + J.j12*J.j12 + J.j13*J.j13 + lambda*lambda;
    const double a12 = J.j11*J.j21 + J.j12*J.j22 + J.j13*J.j23;
    const double a21 = a12;
    const double a22 = J.j21*J.j21 + J.j22*J.j22 + J.j23*J.j23 + lambda*lambda;

    const double det = a11*a22 - a12*a21;

    const double inv11 = a22 / det;
    const double inv12 = -a12 / det;
    const double inv21 = -a21 / det;
    const double inv22 = a11 / det;

    const double y1 = inv11*vx + inv12*vy;
    const double y2 = inv21*vx + inv22*vy;

    const double w1_task = J.j11*y1 + J.j21*y2;
    const double w2_task = J.j12*y1 + J.j22*y2;
    const double w3_task = J.j13*y1 + J.j23*y2;

    // Jplus = J^T inv(A) (3x2)
    const double jp11 = J.j11*inv11 + J.j21*inv21;
    const double jp12 = J.j11*inv12 + J.j21*inv22;
    const double jp21 = J.j12*inv11 + J.j22*inv21;
    const double jp22 = J.j12*inv12 + J.j22*inv22;
    const double jp31 = J.j13*inv11 + J.j23*inv21;
    const double jp32 = J.j13*inv12 + J.j23*inv22;

    // M = Jplus*J (3x3), P = I - M
    const double m11 = jp11*J.j11 + jp12*J.j21;
    const double m12 = jp11*J.j12 + jp12*J.j22;
    const double m13 = jp11*J.j13 + jp12*J.j23;

    const double m21 = jp21*J.j11 + jp22*J.j21;
    const double m22 = jp21*J.j12 + jp22*J.j22;
    const double m23 = jp21*J.j13 + jp22*J.j23;

    const double m31 = jp31*J.j11 + jp32*J.j21;
    const double m32 = jp31*J.j12 + jp32*J.j22;
    const double m33 = jp31*J.j13 + jp32*J.j23;

    const double p11 = 1.0 - m11,  p12 = -m12,      p13 = -m13;
    const double p21 = -m21,       p22 = 1.0 - m22, p23 = -m23;
    const double p31 = -m31,       p32 = -m32,      p33 = 1.0 - m33;

    // soft gating
    double g = 1.0;
    if (err >= err_off) g = 0.0;
    else if (err > err_on) g = (err_off - err) / (err_off - err_on);

    const double e1_post = wrap_pi(th1_0 - arm.th1);
    const double e2_post = wrap_pi(th2_0 - arm.th2);
    const double e3_post = wrap_pi(th3_0 - arm.th3);

    const double w1_ns_raw = g * k_ns * e1_post;
    const double w2_ns_raw = g * k_ns * e2_post;
    const double w3_ns_raw = g * k_ns * e3_post;

    const double w1_ns = p11*w1_ns_raw + p12*w2_ns_raw + p13*w3_ns_raw;
    const double w2_ns = p21*w1_ns_raw + p22*w2_ns_raw + p23*w3_ns_raw;
    const double w3_ns = p31*w1_ns_raw + p32*w2_ns_raw + p33*w3_ns_raw;

    const double w1d = w1_task + w1_ns;
    const double w2d = w2_task + w2_ns;
    const double w3d = w3_task + w3_ns;

    const double ed1 = w1d - arm.w1;
    const double ed2 = w2d - arm.w2;
    const double ed3 = w3d - arm.w3;

    // computed torque for plant th'' = tau - b*w
    double w1d_dot = 0.0, w2d_dot = 0.0, w3d_dot = 0.0;
    if (has_prev_wd) {
      w1d_dot = (w1d - w1d_prev) / clk.dt;
      w2d_dot = (w2d - w2d_prev) / clk.dt;
      w3d_dot = (w3d - w3d_prev) / clk.dt;
    }

    const double a_lim = 50.0;

    w1d_dot = std::clamp(w1d_dot, -a_lim, a_lim);
    w2d_dot = std::clamp(w2d_dot, -a_lim, a_lim);
    w3d_dot = std::clamp(w3d_dot, -a_lim, a_lim);

    const double a1_cmd = w1d_dot + k_w * ed1;
    const double a2_cmd = w2d_dot + k_w * ed2;
    const double a3_cmd = w3d_dot + k_w * ed3;

    double M[3][3];
    model.inertia(M);

    double h[3];
    model.bias(h);

    const double tau1 = M[0][0] * a1_cmd + M[0][1] * a2_cmd + M[0][2] * a3_cmd + h[0] + arm.b1 * arm.w1;
    const double tau2 = M[1][0] * a1_cmd + M[1][1] * a2_cmd + M[1][2] * a3_cmd + h[1] + arm.b2 * arm.w2;
    const double tau3 = M[2][0] * a1_cmd + M[2][1] * a2_cmd + M[2][2] * a3_cmd + h[2] + arm.b3 * arm.w3;


    const double dist = dist_amp * std::sin(2.0 * 3.14159265358979323846 * dist_f * clk.t);

    const double tau1_raw = tau1;
    const double tau2_raw = tau2 + dist; // disturbance injected here
    const double tau3_raw = tau3;

    const double tau1s = std::clamp(tau1_raw, -tau_lim, tau_lim);
    const double tau2s = std::clamp(tau2_raw, -tau_lim, tau_lim);
    const double tau3s = std::clamp(tau3_raw, -tau_lim, tau_lim);

    if (tau1s != tau1_raw) ++sat1;
    if (tau2s != tau2_raw) ++sat2;
    if (tau3s != tau3_raw) ++sat3;
    ++N;

    arm.step(tau1s, tau2s, tau3s, clk.dt);

    w1d_prev = w1d; w2d_prev = w2d; w3d_prev = w3d;
    has_prev_wd = true;

    clk.tick();
  }

  const double mean_err_steady = (cnt_steady > 0) ? (sum_err_steady / (double)cnt_steady): 1e9;
  const double sat1_pct = 100.0 * sat1 / (double)N;
  const double sat2_pct = 100.0 * sat2 / (double)N;
  const double sat3_pct = 100.0 * sat3 / (double)N;

  std::cout << "mean_err_steady=" << mean_err_steady << "\n";
  std::cout << "max_err_steady=" <<  max_err_steady << "\n";
  std::cout << "dist_amp=" << dist_amp << " dist_f=" << dist_f << "\n";
  std::cout << "sat1=" << sat1_pct << "% sat2=" << sat2_pct << "% sat3=" << sat3_pct << "%\n";

  // Regression thresholds (loose but meaningful)
  const double TH_mean = 0.070; // should be <= ~0.043 in your best run
  const double TH_max = 0.140; // should be <= ~0.061 in your best run
  const double TH_sat = 3.0; // percent

  int fails = 0;
  if (!(mean_err_steady <= TH_mean)) {
    std::cerr << "FAIL mean_err_steady\n";
    ++fails;
  }
  if (!(max_err_steady <= TH_max)) {
    std::cerr << "FAIL max_err_steady\n";
    ++fails;
  }
  if (!(sat1_pct <= TH_sat && sat2_pct <= TH_sat && sat3_pct <= TH_sat)){
    std::cerr << "FAIL satuartion\n";
    ++fails;
  }

  if (fails == 0) {
    std::cout << "Regression circle test hard dist fast PASSED.\n";
    return 0;
  }

  std::cerr << "Regression circle test hard dist fast FAILED. fails=" << fails << "\n";
  return 1;
}
