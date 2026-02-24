#include "jacobian3.h"
#include <cmath>

J3 jacobian(const Arm3& arm) {
  const double t1 = arm.th1;
  const double t2 = arm.th2;
  const double t3 = arm.th3;

  const double a1 = t1;
  const double a2 = t1 + t2;
  const double a3 = t1 + t2 + t3;

  const double s1 = std::sin(a1), c1 = std::cos(a1);
  const double s2 = std::sin(a2), c2 = std::cos(a2);
  const double s3 = std::sin(a3), c3 = std::cos(a3);

  const double L1 = arm.L1, L2 = arm.L2, L3 = arm.L3;

  // x = L1 c1 + L2 c2 + L3 c3
  // y = L1 s1 + L2 s2 + L3 s3
  // dx/dt1 = -L1 s1 - L2 s2 - L3 s3
  // dx/dt2 =        - L2 s2 - L3 s3
  // dx/dt3 =                - L3 s3
  // dy/dt1 = L1 c1 + L2 c2 + L3 c3
  // dy/dt2 =         L2 c2 + L3 c3
  // dy/dt3 =                 L3 c3

  return {
    -L1*s1 - L2*s2 - L3*s3,   -L2*s2 - L3*s3,   -L3*s3,
    L1*c1 + L2*c2 + L3*c3,    L2*c2 + L3*c3,    L3*c3
  };
}
