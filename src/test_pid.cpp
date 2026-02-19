#include "sim_clock.h"
#include "csv_logger.h"
#include "msd.h"
#include "pid.h"
#include <iostream>

int main() {
  SimClock clk(0.001);
  MSD sys;
  sys.m = 1.0;
  sys.c = 0.4;
  sys.k = 8.0;

  // start at rest away from target
  sys.x = 0.0;
  sys.v = 0.0;

  // Target: step to 1.0 at t=0.5s
  const double step_time = 0.5;
  const double x_step = 1.0;

  PID pid;
  // initial gains
  pid.kp = 16.0;
  pid.ki = 5.0;
  pid.kd = 24.0;
  pid.u_min = -20.0;
  pid.u_max = 20.0;

  CsvLogger log("msd_pid.csv");
  log.write_header({"t", "x", "v", "x_target", "err", "u", "a", "E"});

  while (clk.t < 5.0) {
    const double x_target = (clk.t >= step_time)? x_step: 0.0;
    const double err = x_target - sys.x;
    const double u = pid.step(err, clk.dt);
    const double a = sys.step(u, clk.dt);

    log.write_row({clk.t, sys.x, sys.v, x_target, err, u, a, sys.energy()});
    clk.tick();
  }

  std::cout << "Closed-loop sim done. Wrote msd_pid.csv\n";
  std::cout << "Final x=" << sys.x << " v=" << sys.v << "\n";

  return 0;
}
