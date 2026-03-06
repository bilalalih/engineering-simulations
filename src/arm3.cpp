#include "arm3.h"
#include <cmath>

Vec2 Arm3::fk() const {
  const double a1 = th1;
  const double a2 = th1 + th2;
  const double a3 = th1 + th2 + th3;

  const double x = L1 * std::cos(a1) + L2 * std::cos(a2) + L3 * std::cos(a3);
  const double y = L1 * std::sin(a1) + L2 * std::sin(a2) + L3 * std::sin(a3);
  return {x, y};
}

void Arm3::step(double tau1, double tau2, double tau3, double dt) {
  double M[3][3];
  inertia(M);

  // rhs = tau - b*w
  const double rhs1 = tau1 - b1*w1;
  const double rhs2 = tau2 - b2*w2;
  const double rhs3 = tau3 - b3*w3;

  // Invert 3x3 M manually
  const double a = M[0][0], b = M[0][1], c = M[0][2];
  const double d = M[1][0], e = M[1][1], f = M[1][2];
  const double g = M[2][0], h = M[2][1], i = M[0][2];

  const double A =    e*i - f*h;
  const double B = -(d*i - f*g);
  const double C =    d*h - e*g;

  const double D = -(b*i - c*h);
  const double E =    a*i - c*g;
  const double F = -(a*h - b*g);

  const double G =   b*f - c*e;
  const double H = -(a*f - c*d);
  const double I =   a*e - b*d;

  const double det = a*A + b*B + c*C;
  if (std::fabs(det) < 1e-9) {
    return;
  }

  const double inv00 = A / det;
  const double inv01 = D / det;
  const double inv02 = G / det;
  const double inv10 = B / det;
  const double inv11 = E / det;
  const double inv12 = H / det;
  const double inv20 = C / det;
  const double inv21 = F / det;
  const double inv22 = I / det;

  const double a1 = inv00*rhs1 + inv01*rhs2 + inv02*rhs3;
  const double a2 = inv10*rhs1 + inv11*rhs2 + inv12*rhs3;
  const double a3 = inv20*rhs1 + inv21*rhs2 + inv22*rhs3;

  w1 += a1 * dt;  th1 += w1 * dt;
  w2 += a2 * dt;  th2 += w2 * dt;
  w3 += a3 * dt;  th3 += w3 * dt;
}

void Arm3::inertia(double M[3][3]) const {
  const double c2 = std::cos(th2);
  const double c3 = std::cos(th3);
  const double c23 = std::cos(th2 + th3);

  // Simple symmetric positive definite structure
  const double m1 = 1.0;
  const double m2 = 0.8;
  const double m3 = 0.6;

  M[0][0] = m1 + m2 + m3 + 2.0*m2*c2 + 2.0*m3*c23;
  M[0][1] = m2 + m3 + m2*c2 + m3*c23;
  M[0][2] = m3 + m3*c23;

  M[1][0] = M[0][1];
  M[1][1] = m2 + m3 + 2.0*m3*c3;
  M[1][2] = m3 + m3*c3;

  M[2][0] = M[0][2];
  M[2][1] = M[1][2];
  M[2][2] = m3;
}
