#include "sim_clock.h"
#include "csv_logger.h"
#include "msd.h"
#include <iostream>

int main() {
  // 1 kHz sim for 2 seconds
  SimClock clk(0.001);
  MSD sys;
  sys.m = 1.0;
  sys.c = 0.4;
  sys.k = 8.0;

  // initial condition: displaced, no velocity
  sys.x = 1.0;
  sys.v = 0.0;

  CsvLogger log("msd.csv");
  log.write_header({"t", "x", "v", "a", "u"});

  while (clk.t < 2.0) {
    const double u = 0.0; // no external force
    const double a = sys.step(u, clk.dt);

    log.write_row({clk.t, sys.x, sys.v, a, u});
    clk.tick();
  }

  std::cout << "Sim done. Wrote msd.csv\n";
  std::cout << "Final x=" << sys.x << ", v=" << sys.v << "\n";
  return 0;
}
