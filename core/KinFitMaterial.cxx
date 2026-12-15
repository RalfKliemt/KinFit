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

#include "KinFitMaterial.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

void KinFitMaterial::addLayer(double z, double xyMax, int nBins,
                              const std::vector<float> &table) {
  if (nBins < 1 || !(xyMax > 0) || table.size() != size_t(nBins) * nBins)
    throw std::invalid_argument(
        "KinFitMaterial::addLayer: need nBins >= 1, xyMax > 0 and nBins^2 values");
  Layer l;
  l.z = z;
  l.xyMax = xyMax;
  l.nBins = nBins;
  l.table = table;
  fLayers.insert(std::upper_bound(fLayers.begin(), fLayers.end(), z,
                                  [](double v, const Layer &a) { return v < a.z; }),
                 std::move(l));
}

void KinFitMaterial::addUniformLayer(double z, double radThick) {
  Layer l;
  l.z = z;
  l.uniform = radThick;
  fLayers.insert(std::upper_bound(fLayers.begin(), fLayers.end(), z,
                                  [](double v, const Layer &a) { return v < a.z; }),
                 std::move(l));
}

double KinFitMaterial::radThick(int i, double x, double y) const {
  const Layer &l = fLayers.at(i);
  if (l.nBins == 0)
    return l.uniform;
  // as ca::MaterialMap::GetRadThickScal
  x = (x < l.xyMax && x >= -l.xyMax) ? x : 0.;
  y = (y < l.xyMax && y >= -l.xyMax) ? y : 0.;
  const double f = l.nBins / (2. * l.xyMax);
  int ix = int((x + l.xyMax) * f), iy = int((y + l.xyMax) * f);
  ix = (ix >= 0 && ix < l.nBins) ? ix : l.nBins / 2;
  iy = (iy >= 0 && iy < l.nBins) ? iy : l.nBins / 2;
  return l.table[ix + iy * l.nBins];
}

std::vector<int> KinFitMaterial::layersBetween(double z0, double z1) const {
  std::vector<int> out;
  const double lo = std::min(z0, z1), hi = std::max(z0, z1);
  for (int i = 0; i < int(fLayers.size()); ++i)
    if (fLayers[i].z > lo && fLayers[i].z < hi)
      out.push_back(i);
  if (z1 < z0)
    std::reverse(out.begin(), out.end());
  return out;
}

double KinFitMaterial::theta0Squared(double p, double mass, double absCharge,
                                     double xOverX0) {
  if (!(xOverX0 > 0) || !(p > 0))
    return 0.;
  // 1 / (p beta)^2 = (p^2 + m^2) / p^4
  const double invPBeta2 = (p * p + mass * mass) / (p * p * p * p);
  const double h = 1. + 0.038 * std::log(xOverX0);
  return 13.6 * 13.6 * absCharge * absCharge * invPBeta2 * xOverX0 * h * h;
}

void KinFitMaterial::multipleScattering(int i, const double s[5], double mass,
                                        double absCharge, double cov[25]) const {
  if (s[4] == 0)
    return;
  const double tx = s[2], ty = s[3];
  const double t2 = 1. + tx * tx + ty * ty;
  const double x0 = radThick(i, s[0], s[1]) * std::sqrt(t2);
  const double p = 1. / std::abs(s[4]); // as KinFitTrackStateZ
  const double th2 = theta0Squared(p, mass, absCharge, x0);
  // projected angles -> slopes: d(tx, ty) for a kink of rms th0 per plane
  cov[2 * 5 + 2] += (1. + tx * tx) * t2 * th2;
  cov[3 * 5 + 3] += (1. + ty * ty) * t2 * th2;
  cov[2 * 5 + 3] += tx * ty * t2 * th2;
  cov[3 * 5 + 2] += tx * ty * t2 * th2;
}

double KinFitMaterial::betheBlochSi(double bg2) {
  // ca::TrackFit::ApproximateBetheBloch in MeV: Geant-like parametrisation
  const double rho = 2.33, x0 = 0.20 * 2.303, x1 = 3.00 * 2.303;
  const double mI = 173e-6, mZA = 0.49848;  // MeV, Z/A
  const double mK = 0.307075, twoMe = 1.022; // MeV cm^2/g, MeV
  const double maxT = twoMe * bg2;
  const double x = 0.5 * std::log(bg2);
  const double lhwI = std::log(28.816e-6 * std::sqrt(rho * mZA) / mI);
  double d2 = 0.;
  if (x > x1)
    d2 = lhwI + x - 0.5;
  else if (x > x0) {
    const double r = (x1 - x) / (x1 - x0);
    d2 = lhwI + x - 0.5 + (0.5 - lhwI - x0) * r * r * r;
  }
  return mK * mZA * (1. + bg2) / bg2 *
         (0.5 * std::log(twoMe * bg2 * maxT / (mI * mI)) - bg2 / (1. + bg2) - d2);
}

double KinFitMaterial::energyLoss(int i, const double s[5], double mass,
                                  double absCharge) const {
  if (!(mass > 0) || s[4] == 0)
    return 0.;
  const double p = 1. / std::abs(s[4]); // as KinFitTrackStateZ
  const double t = std::sqrt(1. + s[2] * s[2] + s[3] * s[3]);
  const double bg2 = p * p / (mass * mass);
  return absCharge * absCharge * betheBlochSi(bg2) * radThick(i, s[0], s[1]) *
         t * fDensityPerX0;
}

double KinFitMaterial::trackFitMassFactor(double p, double mass) const {
  if (!(fTrackFitMass > 0) || !(mass > 0) || !(p > 0))
    return 1.;
  return (p * p + mass * mass) / (p * p + fTrackFitMass * fTrackFitMass);
}
