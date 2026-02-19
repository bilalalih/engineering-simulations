#include "pid.h"
#include <algorithm>

void PID::reset() {
  integ = 0.0;
  prev_err = 0.0;
  has_prev = false;
}

double PID::step(double err, double dt) {
  // derivative on error
  double derr = 0.0;
  if(has_prev && dt > 0.0) derr = (err - prev_err) / dt;

  // candidate integral update
  const double integ_candidate = integ + err * dt;

  // unsaturated control
  const double u_unsat = kp * err + ki * integ_candidate + kd * derr;

  // saturate
  const double u_sat = std::clamp(u_unsat, u_min, u_max);

  // anti-windup (simple): only accept integral update if not saturating
  // or if error would drive us back toward unsaturated region
  const bool is_sat = (u_sat != u_unsat);
  if (!is_sat) {
    integ = integ_candidate;
  }

  prev_err = err;
  has_prev = true;
  return u_sat;
}
