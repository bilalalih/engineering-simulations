#include "arm3.h"
#include <cmath>

Vec2 Arm3::fk() const {
  const double a1 = th1;
  const double a2 = th1 + th2;
  const double a3 = th1 + th2 + th3;

  const double x = L1 * std::cos(a1) + L2 * std::cos(a2) + L3 * std::cos(a3);
  const double y = L1 * std::sin(a1) + L2 * std::sin(a2) + L3 * std::sin(a3);
  return {x, y};
}

void Arm3::step(double tau1, double tau2, double tau3, double dt) {
  const double a1 = tau1 - b1 * w1;
  const double a2 = tau2 - b2 * w2;
  const double a3 = tau3 - b3 * w3;

  w1 += a1 * dt;  th1 += w1 * dt;
  w2 += a2 * dt;  th2 += w2 * dt;
  w3 += a3 * dt;  th3 += w3 * dt;
}
