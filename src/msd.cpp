#include "msd.h"

double MSD::step(double u, double dt) {
  const double a = (u - c * v - k * x) / m;

  v += a * dt;
  x += v * dt;

  return a;
}
