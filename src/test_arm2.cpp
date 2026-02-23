#include "sim_clock.h"
#include "csv_logger.h"
#include "arm2.h"
#include <iostream>
#include <cmath>
#include <algorithm>

static double wrap_pi(double a) {
  const double pi = 3.14159265358979323846;
  while(a > pi) a -= 2.0 * pi;
  while(a < -pi) a += 2.0 * pi;
  return a;
}

static double ang_dist(double a, double b) {
  return wrap_pi(a - b);
}

static double ik_cost(double th1, double th2, double cur1, double cur2) {
  const double d1 = ang_dist(th1, cur1);
  const double d2 = ang_dist(th2, cur2);
  return d1*d1 + d2*d2;
}

int main() {
  SimClock clk(0.001);

  Arm2 arm;
  arm.L1 = 1.0;
  arm.L2 = 0.7;
  arm.th1 = 0.0;
  arm.th2 = 0.0;
  arm.w1 = 0.0;
  arm.w2 = 0.0;
  arm.b1 = 0.3;
  arm.b2 = 0.3;

  const double cx = 1.1;  // circle center
  const double cy = 0.2;
  const double R = 0.15;   // radius
  const double f = 0.25;   // Hz (circle frequency)
  const double w = 2.0 * 3.14159265358979323846 * f;

  const bool enable_forced_switch = true;
  const double switch_t0 = 4.0; // force other branch at 4s
  const double switch_t1 = 5.0; // stop forcing at 5s

  {
    const Vec2 target0{
    cx + R * std::cos(0.0),
    cy + R * std::sin(0.0)
    };
    double th1_up = 0.0, th2_up = 0.0;
    double th1_dn = 0.0, th2_dn = 0.0;
    const bool ok_up = arm.ik(target0, true, th1_up, th2_up);
    const bool ok_dn = arm.ik(target0, false, th1_dn, th2_dn);
    if (!ok_up && !ok_dn){
      std::cerr << "Initial target unreachable";
      return 1;
    }

    double th1d = th1_up, th2d = th2_up;
    if (ok_up && ok_dn) {
      auto wrap_pi = [](double a) {
        const double pi = 3.14159265358979323846;
        while (a > pi) a -= 2.0*pi;
        while (a < -pi) a += 2.0*pi;
        return a;
      };
      auto cost = [&](double t1, double t2) {
        const double d1 = wrap_pi(t1 - arm.th1);
        const double d2 = wrap_pi(t2 - arm.th2);
        return d1*d1 + d2*d2;
      };
      if (cost(th1_dn, th2_dn) < cost(th1_up, th2_up)){
        th1d = th1_dn;
        th2d = th2_dn;
      }
    } else if (ok_dn) {
      th1d = th1_dn;
      th2d = th2_dn;
    }

    arm.th1 = th1d;
    arm.th2 = th2d;
    arm.w1 = 0.0;
    arm.w2 = 0.0;
  }
  // Joint-space PD
  const double kp1 = 120.0, kd1 = 20.0;
  const double kp2 = 120.0, kd2 = 20.0;

  CsvLogger log("arm2_circle_branch.csv");
  log.write_header({"t","branch","th1","th2","w1","w2","th1d","th2d","tau1","tau2","x","y","xt","yt","ex","ey"});

  while (clk.t < 10.0) {
    const Vec2 target{
      cx + R * std::cos(w * clk.t),
      cy + R * std::sin(w * clk.t)
    };

    double th1_u = 0.0, th2_u = 0.0;
    double th1_d = 0.0, th2_d = 0.0;
    const bool ok_up = arm.ik(target, true, th1_u, th2_u);
    const bool ok_down = arm.ik(target, false, th1_d, th2_d);
    if(!ok_up && !ok_down) {
      // if unreachable due to numeric edge just skip torque for that step
      // (shouldn't happen if you chose reacheable circle)
      arm.step(0.0, 0.0, clk.dt);
      clk.tick();
      continue;
    }

    // choose nearest solution
    double th1d = 0.0, th2d = 0.0;
    int branch = 0;

    if(ok_up && ok_down) {
      const double cu = ik_cost(th1_u, th2_u, arm.th1, arm.th2);
      const double cd = ik_cost(th1_d, th2_d, arm.th1, arm.th2);
      if(cu <= cd) {
        th1d = th1_u; th2d = th2_u;
        branch = +1;
      } else {
        th1d = th1_d; th2d = th2_d;
        branch = -1;
      }
    } else if (ok_up) {
      th1d = th1_u;
      th2d = th2_u;
      branch = +1;
    } else {
      th1d = th1_d;
      th2d = th2_d;
      branch = -1;
    }

    if (enable_forced_switch && clk.t >= switch_t0 && clk.t < switch_t1){
      // Force the opposite branch if available
      if (branch == +1 && ok_down) {th1d = th1_d; th2d = th2_d; branch = -1;}
      else if (branch == -1 && ok_up) {th1d = th1_u; th2d = th2_u; branch = +1; }
    }

    const double e1 = wrap_pi(th1d - arm.th1);
    const double e2 = wrap_pi(th2d - arm.th2);

    const double tau_lim = 50.0;

    const double tau1_unsat = kp1 * e1 + kd1 * (0.0 - arm.w1);
    const double tau2_unsat = kp2 * e2 + kd2 * (0.0 - arm.w2);

    const double tau1 = std::clamp(tau1_unsat, -tau_lim, tau_lim);
    const double tau2 = std::clamp(tau2_unsat, -tau_lim, tau_lim);
    arm.step(tau1, tau2, clk.dt);

    const Vec2 ee = arm.fk();
    const double ex = target.x - ee.x;
    const double ey = target.y - ee.y;

    log.write_row({clk.t, (double)branch, arm.th1, arm.th2, arm.w1, arm.w2, th1d, th2d,tau1, tau2, ee.x, ee.y, target.x, target.y, ex, ey});
    clk.tick();
  }

  const Vec2 ee = arm.fk();
  std::cout << "Done. Wrote arm2_circle_branch.csv\n";
  std::cout << "Final EE: (" << ee.x << "," << ee.y << ")\n";
  return 0;
}
