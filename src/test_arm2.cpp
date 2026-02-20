#include "sim_clock.h"
#include "csv_logger.h"
#include "arm2.h"
#include <iostream>
#include <cmath>

static double wrap_pi(double a) {
  const double pi = 3.14159265358979323846;
  while(a > pi) a -= 2.0 * pi;
  while(a < -pi) a += 2.0 * pi;
  return a;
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

  const Vec2 target{1.2, 0.3};

  double th1d = 0.0, th2d = 0.0;
  const bool ok = arm.ik(target, /*elbow_up=*/true, th1d, th2d);
  if(!ok) {
    std::cerr << "Target unreachable: (" << target.x << "," << target.y << ")\n";
    return 1;
  }

  // Joint-space PD
  const double kp1 = 80.0, kd1 = 12.0;
  const double kp2 = 80.0, kd2 = 12.0;

  CsvLogger log("arm2_pd.csv");
  log.write_header({"t","th1","th2","w1","w2","th1d","th2d","tau1","tau2","x","y","xt","yt"});

  while (clk.t < 4.0) {
    const double e1 = wrap_pi(th1d - arm.th1);
    const double e2 = wrap_pi(th2d - arm.th2);

    const double tau1 = kp1 * e1 + kd1 * (0.0 - arm.w1);
    const double tau2 = kp2 * e2 + kd2 * (0.0 - arm.w2);

    arm.step(tau1, tau2, clk.dt);

    const Vec2 ee = arm.fk();
    log.write_row({clk.t, arm.th1, arm.th2, arm.w1, arm.w2, th1d, th2d, tau1, tau2, ee.x, ee.y, target.x, target.y});
    clk.tick();
  }

  const Vec2 ee = arm.fk();
  std::cout << "Done. Wrote arm2_pd.csv\n";
  std::cout << "Final EE: (" << ee.x << "," << ee.y << ")\n";
  std::cout << "Target : (" << target.x << "," << target.y << ")\n";
  std::cout << "Error :(" << (target.x - ee.x) << "," << (target.y - ee.y) << ")\n";
  return 0;
}
