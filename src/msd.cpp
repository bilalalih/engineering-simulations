#include "msd.h"

double MSD::step(double u, double dt) {
  const double a = (u - c * v - k * x) / m;

  v += a * dt;
  x += v * dt;

  return a;
}

double MSD::energy() const {
  // E = 1/2m v^2 + 1/2 k x^2
  return 0.5 * m * v * v + 0.5 * k * x * x;
}
