#pragma once

struct PID {
  double kp = 0.0;
  double ki = 0.0;
  double kd = 0.0;

  double integ = 0.0; // integral state
  double prev_err = 0.0; // for derivative
  bool has_prev = false;

  double u_min = -10.0; // saturation
  double u_max = 10.0;

  void reset();
  double step(double err, double dt); // returns saturated control u
};
