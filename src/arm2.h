#pragma once
#include "vec2.h"

struct Arm2 {
  double L1 = 1.0;
  double L2 = 1.0;

  // Joint state
  double th1 = 0.0, th2 = 0.0;         // angles(rad)
  double w1 = 0.0, w2 = 0.0;            // angular velocities (rad/s)

  // Simple joint damping (viscous)
  double b1 = 0.2;
  double b2 = 0.2;

  // Forward kinematics: end effector position
  Vec2 fk() const;

  // Inverse kinematics (planar 2-link):
  // returns true if reachable. If reachable, writes solution into out_th1, out_th2.
  // elbow_up: choose one of the two solutions.
  bool ik(const Vec2& target, bool elbow_up, double& out_th1, double& out_th2) const;

  // Simple dynamics: th'' = tau - b*w(unit inertia)
  // semi-implicit Euler
  void step(double tau1, double tau2, double dt);
};
