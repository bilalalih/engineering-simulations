#pragma once
#include "arm3.h"

struct J3 {
  double j11, j12, j13;
  double j21, j22, j23;
};

J3 jacobian(const Arm3& arm);
