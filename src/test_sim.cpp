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

  const double E0 = sys.energy();
  double Emax = E0;

  CsvLogger log("msd.csv");
  log.write_header({"t", "x", "v", "a", "u", "E"});

  while (clk.t < 10.0) {
    const double u = 0.0; // no external force
    const double a = sys.step(u, clk.dt);
    const double E = sys.energy();
    if (E > Emax) Emax = E;

    log.write_row({clk.t, sys.x, sys.v, a, u, sys.energy()});
    clk.tick();
  }

  std::cout << "Sim done. Wrote msd.csv\n";
  std::cout << "Final x=" << sys.x << ", v=" << sys.v << "\n";
  const double E1 = sys.energy();
  std::cout << "E0=" << E0 << " E1=" << E1 << " Emax=" << Emax << "\n";
  return 0;
}
