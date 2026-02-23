#include "jacobian2.h"
#include <cmath>

J2 jacobian(const Arm2& arm){
  const double th1 = arm.th1;
  const double th2 = arm.th2;
  const double L1 = arm.L1;
  const double L2 = arm.L2;

  const double s1 = std::sin(th1);
  const double c1 = std::cos(th1);
  const double s12 = std::sin(th1 + th2);
  const double c12 = std::cos(th1 + th2);

  // x = L1 c1 + L2 c12
  // y = L1 s1 + L2 s12
  // dx/dth1 = -L1 s1 - L2 s12
  // dx/dth2 = -L2 s12
  // dy/dth1 = L1 c1 + L2 c12
  // dy/dth2 = L2 c12

  return {
    -L1*s1 - L2*s12, -L2*s12,
    L1*c1 + L2*c12, L2*c12
  };
}
