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

struct Result {
  double th1d, th2d;
  double th1, th2;
  Vec2 ee;
};

static Result run_case(bool elbow_up, const Vec2& target, const char* csv_name) {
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

  double th1d = 0.0, th2d = 0.0;
  if(!arm.ik(target, elbow_up, th1d, th2d)) {
    std::cerr << "Unreachable target\n";
    std::exit(1);
  }

  // Joint-space PD
  const double kp1 = 80.0, kd1 = 12.0;
  const double kp2 = 80.0, kd2 = 12.0;

  const double tau_max1 = 15.0;
  const double tau_max2 = 15.0;

  CsvLogger log(csv_name);
  log.write_header({"t","th1","th2","w1","w2","th1d","th2d","tau1_unsat","tau2_unsat","tau1","tau2","x","y","xt","yt"});

  while (clk.t < 4.0) {
    const double e1 = wrap_pi(th1d - arm.th1);
    const double e2 = wrap_pi(th2d - arm.th2);

    const double tau1_unsat = kp1 * e1 + kd1 * (0.0 - arm.w1);
    const double tau2_unsat = kp2 * e2 + kd2 * (0.0 - arm.w2);

    const double tau1 = std::clamp(tau1_unsat, -tau_max1, tau_max1);
    const double tau2 = std::clamp(tau2_unsat, -tau_max2, tau_max2);
    arm.step(tau1, tau2, clk.dt);

    const Vec2 ee = arm.fk();
    log.write_row({clk.t, arm.th1, arm.th2, arm.w1, arm.w2, th1d, th2d, tau1_unsat, tau2_unsat, tau1, tau2, ee.x, ee.y, target.x, target.y});
    clk.tick();
  }

  Result r;
  r.th1d = th1d; r.th2d = th2d;
  r.th1 = arm.th1; r.th2 = arm.th2;
  r.ee = arm.fk();
  return r;
}

int main() {
  Vec2 target{1.2, 0.3};

  const Result up = run_case(true, target, "arm_up.csv");
  const Result down = run_case(false, target, "arm_down.csv");

  std::cout << "Target: (" << target.x << "," << target.y << ")\n\n";

  std::cout << "[Elbow UP]\n";
  std::cout << "IK th* = (" << up.th1d << "," << up.th2d << ")\n";
  std::cout << "Final th = (" << up.th1 << "," << up.th2 << ")\n";
  std::cout << "Final EE = (" << up.ee.x << "," << up.ee.y << ")\n";
  std::cout << "EE error = (" << (target.x - up.ee.x) << "," << (target.y - up.ee.y) << ")\n\n";

  std::cout << "[Elbow DOWN]\n";
  std::cout << "IK th* = (" << down.th1d << "," << down.th2d << ")\n";
  std::cout << "Final th = (" << down.th1 << "," << down.th2 << ")\n";
  std::cout << "Final EE = (" << down.ee.x << "," << down.ee.y << ")\n";
  std::cout << "EE error = (" << (target.x - down.ee.x) << "," << (target.y - down.ee.y) << ")\n\n";

  // Simple confirmation criteria:
  const bool different_joint_targets = (std::fabs(up.th1d - down.th1d) > 1e-3) || (std::fabs(up.th2d - down.th2d) > 1e-3);
  const bool both_reach_target = (std::fabs(target.x - up.ee.x) < 1e-2 && std::fabs(target.y - up.ee.y) < 1e-2) &&
             (std::fabs(target.x - down.ee.x) < 1e-2 && std::fabs(target.y - down.ee.y) < 1e-2);
  std::cout << "Different IK joint targets? " << (different_joint_targets ? "YES" : "NO") << "\n";
  std::cout << "Both reach target (within 1e-2)? " << (both_reach_target ? "YES" : "NO") << "\n";
  return 0;
}
