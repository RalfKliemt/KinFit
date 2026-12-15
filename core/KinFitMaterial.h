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
 * KinFitMaterial.h
 *
 * Detector material as thin layers on planes z = const (forward
 * spectrometer), each with a map of the radiation thickness X/X0 in (x, y)
 * -- the model of the CBM CA tracking (one map per tracking station).
 * Used by KinFitTrackStateZ to add multiple scattering and energy loss when
 * a track state is transported through the layers towards a vertex.
 *
 *  - multipleScattering(): Highland formula, thin scatterer; adds the
 *    covariance of the slopes (tx, ty) for the path through the layer,
 *    x/X0 = radThick * sqrt(1 + tx^2 + ty^2).
 *  - energyLoss(): mean loss with the Bethe-Bloch formula (Geant-like
 *    parametrisation incl. density effect) for a silicon-equivalent
 *    absorber of the same radiation thickness, as the CA track fit does.
 *    No straggling, no bremsstrahlung (electrons: non-Gaussian tails).
 *  - setTrackFitMass(): the mass the track fit that produced the states
 *    assumed for its own scattering (CBM CA: one mass for all tracks, the
 *    muon). KinFitTrackStateZ then rescales the (tx, ty, q/p) block of a
 *    state's covariance to the mass hypothesis of the conversion,
 *    k = (p^2 + m^2) / (p^2 + m_fit^2) (cross terms with x, y by sqrt k):
 *    the scattering variances scale with 1 / (p beta)^2 and dominate these
 *    parameters at low p. An approximation of a refit with the right mass.
 *
 * Units: mm, MeV, MeV/c (as KinFitTrackStateZ).
 */

#pragma once

#include <vector>

class KinFitMaterial {
public:
  struct Layer {
    double z = 0;      ///< plane of the thin layer [mm]
    double xyMax = 0;  ///< map covers |x|, |y| < xyMax [mm]
    int nBins = 0;     ///< nBins x nBins map (0: uniform)
    double uniform = 0;              ///< X/X0 of a uniform layer
    std::vector<float> table;        ///< X/X0, index i + j * nBins (i: x)
  };

  KinFitMaterial() = default;

  /** @brief Layer with a map of X/X0: table[i + j * nBins], bin i along x
   * from -xyMax to xyMax, j along y. Outside the map the centre bin of that
   * coordinate is used (as ca::MaterialMap). */
  void addLayer(double z, double xyMax, int nBins,
                const std::vector<float> &table);
  /** @brief Layer with the same X/X0 everywhere. */
  void addUniformLayer(double z, double radThick);

  int getNLayers() const { return int(fLayers.size()); }
  const Layer &getLayer(int i) const { return fLayers.at(i); }
  /** @brief X/X0 of layer i at (x, y), normal incidence. */
  double radThick(int i, double x, double y) const;

  /** @brief Indices of the layers strictly between z0 and z1, ordered from
   * z0 towards z1. */
  std::vector<int> layersBetween(double z0, double z1) const;

  /** @brief Variance of the projected scattering angle (Highland) for
   * momentum p, mass m, charge q and X/X0 along the path. */
  static double theta0Squared(double p, double mass, double absCharge,
                              double xOverX0);
  /** @brief Add the scattering in layer i to the covariance of (tx, ty)
   * (c22, c23, c33 of a (x, y, tx, ty, q/p) covariance, row-major 5x5). */
  void multipleScattering(int i, const double s[5], double mass,
                          double absCharge, double cov[25]) const;
  /** @brief Mean energy loss [MeV] in layer i for state s (x, y, tx, ty,
   * q/p) and mass m (mass <= 0: none). */
  double energyLoss(int i, const double s[5], double mass,
                    double absCharge) const;
  /** @brief Bethe-Bloch dE/dx [MeV cm^2/g] for (beta gamma)^2 = bg2 in
   * silicon (the CA parametrisation). */
  static double betheBlochSi(double bg2);

  /** @brief Mass [MeV] the track fit assumed for multiple scattering
   * (<= 0: no rescaling, the default). */
  void setTrackFitMass(double m) { fTrackFitMass = m; }
  double getTrackFitMass() const { return fTrackFitMass; }
  /** @brief Covariance factor k for the (tx, ty, q/p) block of a state with
   * momentum p and mass hypothesis m (1 without a track-fit mass). */
  double trackFitMassFactor(double p, double mass) const;

  /** @brief Silicon-equivalent areal density per radiation length
   * [g/cm^2] used for the energy loss (2.33 g/cm^3 * 9.37 cm). */
  void setDensityPerX0(double gcm2) { fDensityPerX0 = gcm2; }
  double getDensityPerX0() const { return fDensityPerX0; }

private:
  std::vector<Layer> fLayers; // ordered in z
  double fDensityPerX0 = 2.33 * 9.34961;
  double fTrackFitMass = 0.;
};
