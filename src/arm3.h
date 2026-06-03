#pragma once
#include "vec2.h"

struct Arm3 {
  // Geometry
  double L1 = 1.0, L2 = 0.7, L3 = 0.4;

  // Physical parameters
  double m1 = 1.0, m2 = 0.8, m3 = 0.6;
  double lc1 = 0.5, lc2 = 0.35, lc3 = 0.2; // COM distances
  double I1 = 0.05, I2 = 0.03, I3 = 0.02; // link inertias
  double g = 9.81;

  // State
  double th1 = 0.0, th2 = 0.0, th3 = 0.0; // rad
  double w1 = 0.0, w2 = 0.0, w3 = 0.0; // rad/s

  // Viscous damping
  double b1 = 0.3, b2 = 0.3, b3 = 0.3;

  Vec2 fk() const;

  // Inertia matrix M(q)
  void inertia(double M[3][3]) const;

  // Bias Vector = coriolis/centrfugal + gravity
  void bias(double h[3]) const;

  // Step dynamics
  void step(double tau1, double tau2, double tau3, double dt);

  // Jacobian
  void jacobian(double J[2][3]) const;
};
