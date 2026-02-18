#pragma once

struct MSD {
  double m = 1.0;  // mass
  double c = 0.2;  // damping
  double k = 5.0;  // spring

  double x = 0.0;
  double v = 0.0;

  double step(double u, double dt); // returns acceleration
  double energy() const; // total mechanical energy
};
