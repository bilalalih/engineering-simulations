#pragma once
#include "vec2.h"

struct Arm3 {
  double L1 = 1.0, L2 = 0.7, L3 = 0.4;

  double th1 = 0.0, th2 = 0.0, th3 = 0.0; // rad
  double w1 = 0.0, w2 = 0.0, w3 = 0.0; // rad/s
  double b1 = 0.3, b2 = 0.3, b3 = 0.3; // viscous damping

  Vec2 fk() const;

  // Simple unit inertia joint dynamics:
  // th'' = tau - b*w, semi-implicit Euler

  void step(double tau1, double tau2, double tau3, double dt);
  void inertia(double M[3][3]) const;
};
