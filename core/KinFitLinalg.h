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
 * the dictionary): matrix assignment, SPD inversion, angle normalisation,
 * vertex residuals of a closest approach.
 */

#pragma once

#include "KinFitTrajectory.h"

#include <TMatrixD.h>
#include <TVector3.h>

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

/** Vertex residuals of a closest approach `ap` to point v: the distance
 * vector projected on e1 = dir x axis / |.| and e2 = dir x e1. With dRes
 * also their derivatives w.r.t. the 8 inputs of ap (track parameters
 * (1/p, theta, phi, R, Z) and the point), from ap.dPos / ap.dDir (filled
 * by KinFitTrajectory::closestApproachJacobian). */
void approachResiduals(const KinFitTrajectory::Approach &ap,
                       const TVector3 &v, const TVector3 &axis, double res[2],
                       double (*dRes)[8] = nullptr);

} // namespace kinfit
