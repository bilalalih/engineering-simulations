#include "arm2.h"
#include <cmath>
#include <algorithm>

Vec2 Arm2::fk() const {
  const double c1 = std::cos(th1);
  const double s1 = std::sin(th1);
  const double c12 = std::cos(th1 + th2);
  const double s12 = std::sin(th1 + th2);

  const double x = L1 * c1 + L2 * c12;
  const double y = L1 * s1 + L2 * s12;
  return {x, y};
}

bool Arm2::ik(const Vec2& target, bool elbow_up, double& out_th1, double& out_th2) const {
  const double x = target.x;
  const double y = target.y;
  const double r2 = x*x + y*y;

  const double L1_ = L1;
  const double L2_ = L2;

  //cos(th2) from law of cosines
  double c2 = (r2 - L1_*L1_ - L2_*L2_) / (2.0 *L1_*L2_);
  if(c2 < -1.0 || c2 > 1.0) return false;

  c2 = std::clamp(c2, -1.0, 1.0);

  const double s2_abs = std::sqrt(std::max(0.0, 1.0 - c2*c2));
  const double s2 = elbow_up? +s2_abs : -s2_abs;

  const double th2_sol = std::atan2(s2, c2);

  // th1 = atan2(y, x) - atan2(L2*sin(th2), L1 + L2*cos(th2))
  const double k1 = L1_ + L2_ * c2;
  const double k2 = L2_ * s2;
  const double th1_sol = std::atan2(y, x) - std::atan2(k2, k1);

  out_th1 = th1_sol;
  out_th2 = th2_sol;
  return true;
}

void Arm2::step(double tau1, double tau2, double dt) {
  // unit inertia model: th'' = tau - b*w
  const double a1 = tau1 - b1 * w1;
  const double a2 = tau2 - b2 * w2;

  w1 += a1 * dt;
  w2 += a2 * dt;

  th1 += w1 * dt;
  th2 += w2 * dt;
}
