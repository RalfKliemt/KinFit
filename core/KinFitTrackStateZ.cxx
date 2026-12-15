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

#include "KinFitTrackStateZ.h"
#include "KinFitMaterial.h"
#include "KinFitTrajectory.h"

#include <TLorentzVector.h>

#include <cmath>
#include <vector>

KinFitTrackStateZ::KinFitTrackStateZ(double x, double y, double z, double tx,
                                     double ty, double qp,
                                     const TMatrixD &cov)
    : fS{x, y, tx, ty, qp}, fZ(z) {
  if (cov.GetNrows() == 5 && cov.GetNcols() == 5)
    fCov = cov;
}

TVector3 KinFitTrackStateZ::getMomentum() const {
  const double p = fS[4] != 0 ? 1. / std::abs(fS[4]) : 0.;
  const double n = std::sqrt(1. + fS[2] * fS[2] + fS[3] * fS[3]);
  return TVector3(p * fS[2] / n, p * fS[3] / n, p / n);
}

double KinFitTrackStateZ::getCharge() const {
  return fS[4] < 0 ? -fAbsCharge : fAbsCharge;
}

bool KinFitTrackStateZ::kinFitParams(const double s[5],
                                     const KinFitField *field,
                                     const TVector3 *point,
                                     double out[5]) const {
  if (s[4] == 0)
    return false;
  const double p = 1. / std::abs(s[4]);
  const double n = std::sqrt(1. + s[2] * s[2] + s[3] * s[3]);
  const TVector3 mom(p * s[2] / n, p * s[3] / n, p / n);
  const double q = s[4] < 0 ? -fAbsCharge : fAbsCharge;
  const KinFitTrajectory t(TVector3(s[0], s[1], fZ), mom, q, field);
  if (!point) {
    if (!std::isfinite(fZRef))
      return t.trackParameters(out[0], out[1], out[2], out[3], out[4]);
    // start the PCA search from the plane z = zRef
    // Path limit (KinFitTrajectory::setMaxPathLength, 10 m): a state almost
    // perpendicular to z (|tx|, |ty| >> 1) or curling away never reaches
    // the plane within a sensible path; without the limit the Newton steps
    // (dz / dir_z) send the Runge-Kutta transport along metres or
    // kilometres, which took minutes per track.
    const double maxPath = t.getMaxPathLength();
    TVector3 pos, dir;
    double sz = (fZRef - fZ) * n; // straight-line estimate
    bool reached = false;
    for (int i = 0; i < 50 && !reached; ++i) {
      if (std::abs(sz) > maxPath)
        return false;
      t.propagate(sz, pos, dir);
      if (std::abs(dir.Z()) < 1e-6)
        return false;
      const double step = (pos.Z() - fZRef) / dir.Z();
      sz -= step;
      reached = std::abs(step) < 1e-9 * (1. + std::abs(sz));
    }
    if (!reached || std::abs(sz) > maxPath)
      return false;
    t.propagate(sz, pos, dir);
    const KinFitTrajectory r(pos, p * dir, q, field);
    return r.trackParameters(out[0], out[1], out[2], out[3], out[4]);
  }
  TVector3 pos, dir;
  const double sCA = t.closestApproach(*point, pos, dir);
  if (std::abs(sCA) >= t.getMaxPathLength())
    return false; // not reached within the path limit
  // tangent line through pos along dir, as KinFit (R, Z)
  const double th = dir.Theta(), ph = dir.Phi();
  const double sp = std::sin(ph), cp = std::cos(ph);
  const double st = std::sin(th), ct = std::cos(th);
  out[0] = 1. / p;
  out[1] = th;
  out[2] = ph;
  out[3] = -pos.X() * sp + pos.Y() * cp;
  out[4] = pos.Z();
  if (std::abs(st) > 1e-12)
    out[4] -= ct / st * (pos.X() * cp + pos.Y() * sp);
  return true;
}

bool KinFitTrackStateZ::toPlane(const double s[5], double z0, double z1,
                                const KinFitField *field, double out[5]) const {
  if (s[4] == 0)
    return false;
  if (z1 == z0) {
    std::copy(s, s + 5, out);
    return true;
  }
  const double p = 1. / std::abs(s[4]);
  const double n = std::sqrt(1. + s[2] * s[2] + s[3] * s[3]);
  const TVector3 mom(p * s[2] / n, p * s[3] / n, p / n);
  const double q = s[4] < 0 ? -fAbsCharge : fAbsCharge;
  const KinFitTrajectory t(TVector3(s[0], s[1], z0), mom, q, field);
  const double maxPath = t.getMaxPathLength();
  TVector3 pos, dir;
  double sz = (z1 - z0) * n; // straight-line estimate
  bool reached = false;
  for (int i = 0; i < 50 && !reached; ++i) {
    if (std::abs(sz) > maxPath)
      return false;
    t.propagate(sz, pos, dir);
    if (dir.Z() < 1e-6) // must keep moving forward in z
      return false;
    const double step = (pos.Z() - z1) / dir.Z();
    sz -= step;
    reached = std::abs(step) < 1e-9 * (1. + std::abs(sz));
  }
  if (!reached)
    return false;
  t.propagate(sz, pos, dir);
  out[0] = pos.X();
  out[1] = pos.Y();
  out[2] = dir.X() / dir.Z();
  out[3] = dir.Y() / dir.Z();
  out[4] = s[4];
  return true;
}

bool KinFitTrackStateZ::transportTo(double z, double mass,
                                    const KinFitField *field,
                                    KinFitTrackStateZ &out) const {
  double s[5], zc = fZ;
  std::copy(fS, fS + 5, s);
  double C[25];
  for (int i = 0; i < 5; ++i)
    for (int j = 0; j < 5; ++j)
      C[5 * i + j] = fCov(i, j);
  // the track fit's scattering for its own mass -> the mass hypothesis
  if (fMaterial && s[4] != 0) {
    const double rk =
        std::sqrt(fMaterial->trackFitMassFactor(1. / std::abs(s[4]), mass));
    const double f[5] = {1., 1., rk, rk, rk};
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < 5; ++j)
        C[5 * i + j] *= f[i] * f[j];
  }
  // layers strictly beyond the state's plane, up to and including z
  std::vector<int> layers;
  if (fMaterial) {
    layers = fMaterial->layersBetween(fZ, z);
    for (int i = 0; i < fMaterial->getNLayers(); ++i)
      if (fMaterial->getLayer(i).z == z && z != fZ)
        layers.push_back(i);
  }
  // the momentum points to +z: going to smaller z is against the motion,
  // the particle had more energy before the layer
  const double sense = z < fZ ? 1. : -1.;
  auto step = [&](double z1) -> bool {
    double s1[5];
    if (!toPlane(s, zc, z1, field, s1))
      return false;
    // Jacobian of the plane-to-plane transport (central differences)
    double F[25];
    for (int j = 0; j < 5; ++j) {
      const double sigma = std::sqrt(std::max(C[6 * j], 0.));
      const double floor =
          j < 2 ? 1e-3 : (j < 4 ? 1e-6 : 1e-6 * std::abs(s[4]));
      const double h = std::max(1e-3 * sigma, floor);
      double sp[5], sm[5], kp[5], km[5];
      std::copy(s, s + 5, sp);
      std::copy(s, s + 5, sm);
      sp[j] += h;
      sm[j] -= h;
      if (!toPlane(sp, zc, z1, field, kp) || !toPlane(sm, zc, z1, field, km))
        return false;
      for (int i = 0; i < 5; ++i)
        F[5 * i + j] = (kp[i] - km[i]) / (2 * h);
    }
    double FC[25] = {}, C1[25] = {};
    for (int i = 0; i < 5; ++i)
      for (int k = 0; k < 5; ++k)
        for (int j = 0; j < 5; ++j)
          FC[5 * i + j] += F[5 * i + k] * C[5 * k + j];
    for (int i = 0; i < 5; ++i)
      for (int k = 0; k < 5; ++k)
        for (int j = 0; j < 5; ++j)
          C1[5 * i + j] += FC[5 * i + k] * F[5 * j + k];
    std::copy(s1, s1 + 5, s);
    std::copy(C1, C1 + 25, C);
    zc = z1;
    return true;
  };
  for (int il : layers) {
    if (!step(fMaterial->getLayer(il).z))
      return false;
    fMaterial->multipleScattering(il, s, mass, fAbsCharge, C);
    const double dE = fMaterial->energyLoss(il, s, mass, fAbsCharge);
    if (dE > 0) {
      const double p = 1. / std::abs(s[4]);
      const double e = std::sqrt(p * p + mass * mass) + sense * dE;
      if (!(e > mass))
        return false; // stopped in the layer
      const double corr = p / std::sqrt(e * e - mass * mass); // p / p'
      s[4] *= corr;
      for (int k = 0; k < 5; ++k) {
        C[5 * 4 + k] *= corr;
        C[5 * k + 4] *= corr;
      }
    }
  }
  if (!step(z))
    return false;
  TMatrixD cov(5, 5);
  for (int i = 0; i < 5; ++i)
    for (int j = 0; j < 5; ++j)
      cov(i, j) = 0.5 * (C[5 * i + j] + C[5 * j + i]);
  out = KinFitTrackStateZ(s[0], s[1], z, s[2], s[3], s[4], cov);
  out.fAbsCharge = fAbsCharge;
  out.fZRef = fZRef;
  return true;
}

bool KinFitTrackStateZ::convert(KinFitParticle &out, double mass,
                                const KinFitField *field,
                                const TVector3 *point) const {
  if (fMaterial &&
      (fMaterial->getNLayers() > 0 || fMaterial->getTrackFitMass() > 0)) {
    // material up to the vertex estimate, then the plain conversion from
    // the last layer crossed
    double zEnd = fMatZEnd;
    if (!std::isfinite(zEnd))
      zEnd = point ? point->Z() : fZRef;
    if (!std::isfinite(zEnd)) {
      double k[5];
      if (!kinFitParams(fS, field, nullptr, k))
        return false;
      zEnd = k[4];
    }
    const std::vector<int> layers = fMaterial->layersBetween(fZ, zEnd);
    if (!layers.empty() || fMaterial->getTrackFitMass() > 0) {
      // to the last layer crossed (or stay on the plane: covariance
      // rescaled to the mass hypothesis only)
      KinFitTrackStateZ st;
      const double z = layers.empty() ? fZ : fMaterial->getLayer(layers.back()).z;
      if (!transportTo(z, mass, field, st))
        return false;
      return st.convert(out, mass, field, point);
    }
  }
  double k0[5];
  if (!kinFitParams(fS, field, point, k0))
    return false;

  // Jacobian d(1/p, theta, phi, R, Z) / d(x, y, tx, ty, q/p)
  TMatrixD J(5, 5);
  for (int j = 0; j < 5; ++j) {
    const double sigma = std::sqrt(std::max(fCov(j, j), 0.));
    const double floor = j < 2 ? 1e-3 : (j < 4 ? 1e-6 : 1e-6 * std::abs(fS[4]));
    const double h = std::max(1e-3 * sigma, floor);
    double sp[5], sm[5], kp[5], km[5];
    std::copy(fS, fS + 5, sp);
    std::copy(fS, fS + 5, sm);
    sp[j] += h;
    sm[j] -= h;
    if (!kinFitParams(sp, field, point, kp) ||
        !kinFitParams(sm, field, point, km))
      return false;
    for (int i = 0; i < 5; ++i) {
      double d = kp[i] - km[i];
      if (i == 2)
        d = std::remainder(d, 2. * M_PI);
      J(i, j) = d / (2 * h);
    }
  }
  const TMatrixD cov(J, TMatrixD::kMult,
                     TMatrixD(fCov, TMatrixD::kMultTranspose, J));

  const double p = 1. / k0[0];
  TLorentzVector lv;
  lv.SetXYZM(p * std::sin(k0[1]) * std::cos(k0[2]),
             p * std::sin(k0[1]) * std::sin(k0[2]), p * std::cos(k0[1]),
             mass);
  KinFitParticle kp(lv, k0[3], k0[4]);
  kp.setCharge(getCharge());
  TMatrixD sym(5, 5);
  for (int i = 0; i < 5; ++i)
    for (int j = 0; j < 5; ++j)
      sym(i, j) = 0.5 * (cov(i, j) + cov(j, i));
  kp.setCovariance(sym);
  out = kp;
  return true;
}

bool KinFitTrackStateZ::toParticle(KinFitParticle &out, double mass,
                                   const KinFitField *field) const {
  return convert(out, mass, field, nullptr);
}

bool KinFitTrackStateZ::toParticleAt(KinFitParticle &out, double mass,
                                     const KinFitField *field,
                                     const TVector3 &point) const {
  return convert(out, mass, field, &point);
}
