#include "arm3.h"
#include <cmath>

Vec2 Arm3::fk() const
{
  const double a1 = th1;
  const double a2 = th1 + th2;
  const double a3 = th1 + th2 + th3;

  const double x = L1 * std::cos(a1) + L2 * std::cos(a2) + L3 * std::cos(a3);
  const double y = L1 * std::sin(a1) + L2 * std::sin(a2) + L3 * std::sin(a3);
  return {x, y};
}

void Arm3::jacobian(double J[2][3]) const
{
  const double a1 = th1;
  const double a2 = th1 + th2;
  const double a3 = th1 + th2 + th3;

  const double s1 = std::sin(a1), c1 = std::cos(a1);
  const double s2 = std::sin(a2), c2 = std::cos(a2);
  const double s3 = std::sin(a3), c3 = std::cos(a3);

  J[0][0] = -L1*s1 - L2*s2 - L3*s3;
  J[0][1] = -L2*s2 - L3*s3;
  J[0][2] = -L3*s3;

  J[1][0] = L1*c1 + L2*c2 + L3*c3;
  J[1][1] = L2*c2 + L3*c3;
  J[1][2] = L3*c3;
}

void Arm3::inertia(double M[3][3]) const
{
  const double c2 = std::cos(th2);
  const double c3 = std::cos(th3);
  const double c23 = std::cos(th2 + th3);

  // A compact physically-motivated SPD structure
  // Not full symbolic rigid-body dynamics, but based on masses, COMs, inertias, and coupling

  const double a11 = I1 + I2 + I3
                     + m1 * lc1 * lc1
                     + m2 * (L1*L1 + lc2*lc2 + 2.0*L1*lc2*c2)
                     + m3 * (L1*L1 + L2*L2 + lc3*lc3
                             + 2.0*L1*L2*c2
                             + 2.0*L1*lc3*c23
                             + 2.0*L2*lc3*c3);

  const double a12 = I2 + I3
                     + m2 * (lc2*lc2 + L1*lc2*c2)
                     + m3 * (L2*L2 + lc3*lc3
                             + L1*L2*c2
                             + L1*lc3*c23
                             + 2.0*L2*lc3*c3);

  const double a13 = I3 + m3 * (lc3*lc3 + L1*lc3*c23 + L2*lc3*c3);

  const double a22 = I2 + I3
                     + m2 * lc2*lc2
                     + m3 * (L2*L2 + lc3*lc3 + 2.0*L2*lc3*c3);

  const double a23 = I3 * m3 * (lc3*lc3 + L2*lc3*c3);

  const double a33 = I3 + m3 * lc3*lc3;

  M[0][0] = a11, M[0][1] = a12, M[0][2] = a13;
  M[1][0] = a12, M[1][1] = a22, M[1][2] = a23;
  M[2][0] = a13, M[2][1] = a23, M[2][2] = a33;
}

void inertia_fd(const Arm3& arm, double dM[3][3][3], double eps = 1e-6)
{
  Arm3 a = arm;

  double M0[3][3];
  a.inertia(M0);

  // k = 0 (th1)
  a = arm; a.th1 += eps;
  double M1[3][3];
  a.inertia(M1);

  // k = 1 (th2)
  a = arm; a.th2 += eps;
  double M2[3][3];
  a.inertia(M2);

  // k = 2 (th3)
  a = arm; a.th3 += eps;
  double M3[3][3];
  a.inertia(M3);

  for (int i = 0; i < 3; i++)
  {
    for (int j = 0; j < 3; j++)
    {
      dM[0][i][j] = (M1[i][j] - M0[i][j]) / eps;
      dM[1][i][j] = (M2[i][j] - M0[i][j]) / eps;
      dM[2][i][j] = (M3[i][j] - M0[i][j]) / eps;
    }
  }
}

void coriolis_matrix(const Arm3& arm, double C[3][3])
{
  double dM[3][3][3];
  inertia_fd(arm, dM);

  const double w[3] = {arm.w1, arm.w2, arm.w3};

  for (int i = 0; i < 3; i++)
  {
    for (int j = 0; j < 3; j++)
    {
      double cij = 0.0;
      for (int k = 0; k < 3; k++)
      {
        const double term = dM[k][i][j] + dM[j][i][k] - dM[i][j][k];
        cij += 0.5 * term * w[k];
      }
      C[i][j] = cij;
    }
  }
}

void Arm3::bias(double h[3]) const
{
  // Minimal physically-motivated bias vector:
  // h = coriolis/centrifugal + gravity

  const double s2 = std::sin(th2);
  const double s3 = std::sin(th3);
  const double s23 = std::sin(th2 + th3);

  const double a1 = th1;
  const double a2 = th1 + th2;
  const double a3 = th1 + th2 + th3;

  // Gravity torques
  const double g1 = (m1*lc1 + m2*L1 + m3*L1) * g  * std::sin(a1)
                    + (m2*lc2 + m3*L2)       * g  * std::sin(a2)
                    + (m3*lc3)               * g  * std::sin(a3);

  const double g2 = (m2*lc2 + m3*L2)  * g  * std::sin(a2)
                    + (m3*lc3)        * g  * std::sin(a3);

  const double g3 = (m3*lc3) * g * std::sin(a3);

  // Coriolis
  double C[3][3];
  coriolis_matrix(*this, C);

  const double w[3] = {w1, w2, w3};

  const double c1 = C[0][0]*w[0] + C[0][1]*w[1] + C[0][2]*w[2];
  const double c2 = C[1][0]*w[0] + C[1][1]*w[1] + C[1][2]*w[2];
  const double c3 = C[2][0]*w[0] + C[2][1]*w[1] + C[2][2]*w[2];

  h[0] = c1 + g1;
  h[1] = c2 + g2;
  h[2] = c3 + g3;
}


void Arm3::step(double tau1, double tau2, double tau3, double dt) {
  double M[3][3];
  inertia(M);

  double h[3];
  bias(h);

  const double rhs1 = tau1 - h[0] - b1*w1;
  const double rhs2 = tau2 - h[1] - b2*w2;
  const double rhs3 = tau3 - h[2] - b3*w3;

  const double a = M[0][0], b = M[0][1], c = M[0][2];
  const double d = M[1][0], e = M[1][1], f = M[1][2];
  const double g0 = M[2][0], h0 = M[2][1], i = M[2][2];

  const double A =    e*i - f*h0;
  const double B = -(d*i - f*g0);
  const double C =    d*h0 - e*g0;

  const double D = -(b*i - c*h0);
  const double E =    a*i - c*g0;
  const double F = -(a*h0 - b*g0);

  const double G =   b*f - c*e;
  const double H = -(a*f - c*d);
  const double I =   a*e - b*d;

  const double det = a*A + b*B + c*C;
  if (!std::isfinite(det) || std::fabs(det) < 1e-9) return;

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

  if(!std::isfinite(a1) || !std::isfinite(a2) || !std::isfinite(a3)) return;

  w1 += a1 * dt;  th1 += w1 * dt;
  w2 += a2 * dt;  th2 += w2 * dt;
  w3 += a3 * dt;  th3 += w3 * dt;
}
