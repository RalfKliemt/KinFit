//****************************************************************************
//*                    This file is part of KinFit.                          *
//*                                                                          *
//*             KinFit is distributed under the terms of the                 *
//*              GNU General Public License (GPL) version 3,                 *
//*                 copied verbatim in the file "LICENSE".                   *
//*                                                                          *
//*                             Copyright 2024                               *
//*             GSI Helmholtzzentrum für Schwerionenforschung                *
//*          This software is distributed under the terms of the             *
//*          GNU General Public Licence version 3 (GPL Version 3)            *
//*                                                                          *
//*     The copyright holders are listed in the file "COPYRIGHTHOLDERS".     *
//*               The authors are listed in the file "AUTHORS".              *
//****************************************************************************

/**
 * KinFitLinalg.cxx
 *
 * Internal helpers of KinFitter and KinFitDecayChain (not installed, not in
 * the dictionary): matrix assignment, SPD inversion, angle normalisation.
 */

#include "KinFitLinalg.h"

#include <TMath.h>

#include <cmath>
#include <vector>

namespace kinfit {
/** Resize dst to the shape of src and copy (TMatrixD::operator= requires
 * equal shapes). */
void assign(TMatrixD &dst, const TMatrixD &src) {
  dst.ResizeTo(src);
  dst = src;
}

/**
 * Invert a symmetric positive-definite matrix in place (Cholesky, uses the
 * lower triangle; the result is exactly symmetric). Fails if the matrix is
 * not positive definite or near-singular: det / prod(diag) is the
 * determinant of the corresponding correlation matrix, in (0, 1] and
 * independent of the units of the rows. (Before, TMatrixD::Invert() and a
 * test for det == 0 only, so near-singular systems gave garbage.)
 */
bool invertSPD(TMatrixD &m, double minCorrDet) {
  const int n = m.GetNrows();
  std::vector<double> L(n * n, 0.), Li(n * n, 0.);
  double logCorrDet = 0;
  for (int j = 0; j < n; ++j) {
    const double ajj = m(j, j);
    if (!(ajj > 0) || !std::isfinite(ajj))
      return false;
    double sum = ajj;
    for (int k = 0; k < j; ++k)
      sum -= L[j * n + k] * L[j * n + k];
    if (!(sum > 0))
      return false;
    const double ljj = std::sqrt(sum);
    L[j * n + j] = ljj;
    logCorrDet += std::log(sum / ajj);
    for (int i = j + 1; i < n; ++i) {
      double t = m(i, j);
      for (int k = 0; k < j; ++k)
        t -= L[i * n + k] * L[j * n + k];
      L[i * n + j] = t / ljj;
    }
  }
  if (logCorrDet < std::log(minCorrDet))
    return false;
  // L^-1 (lower triangular), then m^-1 = L^-T L^-1
  for (int i = 0; i < n; ++i) {
    Li[i * n + i] = 1. / L[i * n + i];
    for (int j = 0; j < i; ++j) {
      double t = 0;
      for (int k = j; k < i; ++k)
        t -= L[i * n + k] * Li[k * n + j];
      Li[i * n + j] = t / L[i * n + i];
    }
  }
  for (int i = 0; i < n; ++i)
    for (int j = 0; j <= i; ++j) {
      double t = 0;
      for (int k = i; k < n; ++k)
        t += Li[k * n + i] * Li[k * n + j];
      m(i, j) = m(j, i) = t;
    }
  return true;
}

/** Bring (theta, phi) of a fitted track back to [0, pi] x (-pi, pi]. A
 * negative theta describes the same line as (-theta, phi + pi) with R -> -R;
 * the covariance rows of theta and R change sign accordingly. Indices refer
 * to the (1/p, theta, phi, R, Z) ordering of cov. */
void normaliseAngles(double &theta, double &phi, double &R, TMatrixD &cov) {
  // std::remainder instead of loops (TVector2::Phi_mpi_pi subtracts 2 pi
  // until in range: practically endless for the huge angles of a diverged
  // fit). Non-finite values are left alone.
  if (!std::isfinite(theta) || !std::isfinite(phi))
    return;
  theta = std::remainder(theta, TMath::TwoPi()); // (-pi, pi]
  if (theta < 0) {
    theta = -theta;
    phi += TMath::Pi();
    R = -R;
    const double sign[5] = {1, -1, 1, -1, 1};
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < 5; ++j)
        cov(i, j) *= sign[i] * sign[j];
  }
  phi = std::remainder(phi, TMath::TwoPi());
}
} // namespace kinfit
