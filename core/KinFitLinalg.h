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
 * KinFitLinalg.h
 *
 * Internal helpers of KinFitter and KinFitDecayChain (not installed, not in
 * the dictionary): matrix assignment, SPD inversion, angle normalisation.
 */

#pragma once

#include <TMatrixD.h>

namespace kinfit {
/** Resize dst to the shape of src and copy (TMatrixD::operator= requires
 * equal shapes). */
void assign(TMatrixD &dst, const TMatrixD &src);

/** Invert a symmetric positive-definite matrix in place (Cholesky); false
 * if not positive definite or the determinant of its correlation matrix is
 * below minCorrDet. */
bool invertSPD(TMatrixD &m, double minCorrDet = 1e-12);

/** Bring (theta, phi) of a track to [0, pi] x (-pi, pi]; theta < 0 maps to
 * (-theta, phi + pi, -R) with the covariance signs adjusted ((1/p, theta,
 * phi, R, Z) ordering). */
void normaliseAngles(double &theta, double &phi, double &R, TMatrixD &cov);

} // namespace kinfit
