#pragma once
#include "arm2.h"

// 2x2 Jacobian for planar 2-link arm at current (th1, th2)
// Maps joint rates -> end-effector velocity: v = J + [w1, w2]^T

struct J2 {
  double j11, j12;
  double j21, j22;
};

J2 jacobian(const Arm2& arm);
