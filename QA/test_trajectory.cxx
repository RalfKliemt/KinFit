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

// Tests for KinFitTrajectory: helix vs Runge-Kutta, closest approach,
// track-parameter round trip, Jacobian of the closest approach, conversion
// of a track state on a z plane (KinFitTrackStateZ).

#include "KinFitTest.h"
#include "ToyTracks.h"

#include "KinFitFieldByZ.h"
#include "KinFitFieldFunction.h"
#include "KinFitFieldUniform.h"
#include "KinFitMaterial.h"
#include "KinFitTrackStateZ.h"
#include "KinFitTrajectory.h"

#include <TH1D.h>
#include <TRandom3.h>

namespace {
/** Same constant field, but declared non-uniform: forces Runge-Kutta. */
KinFitFieldFunction asNumeric(const TVector3 &B) {
  return KinFitFieldFunction([B](double, double, double) { return B; });
}

TVector3 randomMomentum(TRandom3 &rnd) {
  TVector3 p;
  p.SetMagThetaPhi(rnd.Uniform(200, 1500), rnd.Uniform(0.2, 1.4),
                   rnd.Uniform(-TMath::Pi(), TMath::Pi()));
  return p;
}
} // namespace

// p = 300 MeV/c perpendicular to Bz = 1 T: rho = 300 / 0.29979 mm; a
// positive charge turns clockwise (towards -y for p along +x).
KF_TEST(radius_and_turning_direction) {
  const auto B = KinFitFieldUniform::Bz(1.);
  const KinFitTrajectory t(TVector3(0, 0, 0), TVector3(300, 0, 0), +1, &B);
  const double rho = 300. / KinFitTrajectory::kKappa;
  TVector3 pos, dir;
  t.propagate(TMath::Pi() * rho, pos, dir); // half turn
  KF_CHECK_NEAR(pos.X(), 0, 1e-9);
  KF_CHECK_NEAR(pos.Y(), -2 * rho, 1e-9);
  KF_CHECK_NEAR(dir.X(), -1, 1e-12);
  const KinFitTrajectory n(TVector3(0, 0, 0), TVector3(300, 0, 0), -1, &B);
  n.propagate(TMath::Pi() * rho, pos, dir);
  KF_CHECK_NEAR(pos.Y(), 2 * rho, 1e-9);
}

// B = 0 and neutral particles: straight lines.
KF_TEST(straight_lines) {
  const KinFitFieldUniform zero;
  const auto Bz = KinFitFieldUniform::Bz(1.);
  const TVector3 p(100, 200, 300), r0(1, 2, 3);
  for (const KinFitTrajectory &t :
       {KinFitTrajectory(r0, p, 1, &zero), KinFitTrajectory(r0, p, 0, &Bz),
        KinFitTrajectory(r0, p, 1, nullptr)}) {
    TVector3 pos, dir;
    t.propagate(250., pos, dir);
    KF_CHECK_NEAR((pos - (r0 + 250. * p.Unit())).Mag(), 0, 1e-12);
  }
}

// Exact helix == Runge-Kutta for the same constant field (Bz, By, oblique).
KF_TEST(helix_equals_runge_kutta) {
  TRandom3 rnd(1);
  int nBad = 0;
  for (const TVector3 &B : {TVector3(0, 0, 1.), TVector3(0, -0.8, 0),
                            TVector3(0.3, 0.5, 0.7)}) {
    const KinFitFieldUniform helix(B.X(), B.Y(), B.Z());
    const KinFitFieldFunction rk = asNumeric(B);
    for (int i = 0; i < 20; ++i) {
      const TVector3 p = randomMomentum(rnd);
      const TVector3 r0(rnd.Gaus(0, 5), rnd.Gaus(0, 5), rnd.Gaus(0, 20));
      const double q = rnd.Rndm() < 0.5 ? -1 : 1;
      const KinFitTrajectory th(r0, p, q, &helix), tr(r0, p, q, &rk);
      for (double s : {-300., 50., 1000.}) {
        TVector3 ph, dh, pr, dr, dth, dtr;
        th.propagate(s, ph, dh, &dth);
        tr.propagate(s, pr, dr, &dtr);
        if ((ph - pr).Mag() > 1e-5 || (dh - dr).Mag() > 1e-8 ||
            (dth - dtr).Mag() > 1e-8) {
          if (++nBad <= 5)
            kftest::info("B (%g,%g,%g) s %g: |dpos| %g |ddir| %g", B.X(),
                         B.Y(), B.Z(), s, (ph - pr).Mag(), (dh - dr).Mag());
        }
        KF_CHECK_NEAR(dh.Mag(), 1, 1e-12);
      }
    }
  }
  KF_CHECK(nBad == 0);
}

// Closest approach: residual perpendicular to the direction and a local
// minimum of the distance, for a uniform and a By(z) field.
KF_TEST(closest_approach) {
  TH1D h("hBy", "", 50, -500., 2500.);
  for (int i = 1; i <= 50; ++i) {
    const double z = h.GetBinCenter(i);
    h.SetBinContent(i, 1.0 * std::exp(-0.5 * std::pow((z - 800.) / 400., 2)));
  }
  const KinFitFieldByZ byz(h);
  const auto bz = KinFitFieldUniform::Bz(0.5);
  TRandom3 rnd(2);
  for (const KinFitField *f : {static_cast<const KinFitField *>(&bz),
                               static_cast<const KinFitField *>(&byz)}) {
    for (int i = 0; i < 30; ++i) {
      const KinFitTrajectory t(TVector3(rnd.Gaus(0, 3), rnd.Gaus(0, 3), 0),
                               randomMomentum(rnd), rnd.Rndm() < .5 ? -1 : 1,
                               f);
      TVector3 onTrack, dir;
      t.propagate(rnd.Uniform(-100, 800), onTrack, dir);
      const TVector3 point = onTrack + TVector3(rnd.Gaus(0, 2), rnd.Gaus(0, 2),
                                                rnd.Gaus(0, 2));
      TVector3 pca, pdir;
      const double s = t.closestApproach(point, pca, pdir);
      KF_CHECK_NEAR((pca - point).Dot(pdir), 0, 1e-8);
      TVector3 a, b, da, db;
      t.propagate(s - 0.5, a, da);
      t.propagate(s + 0.5, b, db);
      KF_CHECK((a - point).Mag() >= (pca - point).Mag());
      KF_CHECK((b - point).Mag() >= (pca - point).Mag());
    }
  }
}

// trackParameters(): transverse PCA to the z axis; fromTrackParameters()
// of the result describes the same trajectory.
KF_TEST(track_parameter_round_trip) {
  TRandom3 rnd(3);
  for (const TVector3 &B : {TVector3(0, 0, 1.), TVector3(0, 0.7, 0)}) {
    const KinFitFieldUniform f(B.X(), B.Y(), B.Z());
    for (int i = 0; i < 30; ++i) {
      const double q = rnd.Rndm() < .5 ? -1 : 1;
      const TVector3 v(rnd.Gaus(0, 5), rnd.Gaus(0, 5), rnd.Gaus(20, 10));
      const KinFitTrajectory t(v, randomMomentum(rnd), q, &f);
      double invP, theta, phi, R, Z;
      KF_CHECK(t.trackParameters(invP, theta, phi, R, Z));
      const KinFitTrajectory u =
          KinFitTrajectory::fromTrackParameters(invP, theta, phi, R, Z, q, &f);
      const TVector3 &r0 = u.getReferencePosition();
      const TVector3 &t0 = u.getReferenceDirection();
      KF_CHECK_NEAR(r0.X() * t0.X() + r0.Y() * t0.Y(), 0, 1e-8);
      // u passes through the original vertex v
      TVector3 pca, dir;
      u.closestApproach(v, pca, dir);
      KF_CHECK_NEAR((pca - v).Mag(), 0, 1e-6);
    }
  }
}

// Independent check: trackParameters() in constant Bz agrees with the
// closed-form helix PCA of the toy generator.
KF_TEST(track_parameters_match_toy_helix) {
  TRandom3 rnd(4);
  const double bz = 0.8;
  const auto f = KinFitFieldUniform::Bz(bz);
  for (int i = 0; i < 50; ++i) {
    const int q = rnd.Rndm() < .5 ? -1 : 1;
    const TVector3 v(rnd.Gaus(0, 5), rnd.Gaus(0, 5), rnd.Gaus(20, 10));
    const TVector3 p = randomMomentum(rnd);
    const KinFitParticle ref = toy::helixTrackAtPCA(v, p, q, bz, 139.57);
    double invP, theta, phi, R, Z;
    KinFitTrajectory(v, p, q, &f).trackParameters(invP, theta, phi, R, Z);
    KF_CHECK_NEAR(theta, ref.Theta(), 1e-9);
    KF_CHECK_NEAR(TVector2::Phi_mpi_pi(phi - ref.Phi()), 0, 1e-9);
    KF_CHECK_NEAR(R, ref.getR(), 1e-6);
    KF_CHECK_NEAR(Z, ref.getZ(), 1e-6);
  }
}

// closestApproachJacobian == central differences of closestApproach, for
// B = 0, charge 0, uniform Bz / By / oblique (closed form) and a By(z) map
// and a function (Runge-Kutta), forward and backward along the track.
KF_TEST(closest_approach_jacobian) {
  TH1D h("hJacByZ", "", 120, -1000., 3000.);
  for (int i = 1; i <= 120; ++i)
    h.SetBinContent(i, 0.8 * std::exp(-0.5 * std::pow(
                                 (h.GetBinCenter(i) - 600.) / 400., 2)));
  const KinFitFieldByZ byz(h);
  const KinFitFieldUniform zero, bz = KinFitFieldUniform::Bz(1.),
                                 by = KinFitFieldUniform::By(-0.7),
                                 oblique(0.3, 0.4, 0.8);
  const KinFitFieldFunction fn([](double x, double, double z) {
    return TVector3(0.05, 0.5 + 1e-4 * x + 1e-4 * z, 0.3);
  });
  struct Case {
    const char *name;
    const KinFitField *f;
    double q;
  } cases[] = {{"B=0", &zero, 1},    {"q=0", &bz, 0},
               {"Bz", &bz, 1},       {"By", &by, -1},
               {"oblique", &oblique, 1}, {"By(z)", &byz, 1},
               {"function", &fn, -1}};
  TRandom3 rnd(77);
  for (const Case &c : cases) {
    double worst = 0;
    for (int ev = 0; ev < 20; ++ev) {
      const double par[5] = {1. / rnd.Uniform(200, 1500), rnd.Uniform(0.2, 1.4),
                             rnd.Uniform(-3, 3), rnd.Uniform(-5, 5),
                             rnd.Uniform(-20, 20)};
      auto make = [&](const double *p) {
        return KinFitTrajectory::fromTrackParameters(p[0], p[1], p[2], p[3],
                                                     p[4], c.q, c.f);
      };
      // a point near the track, 300 mm before or after the reference
      KinFitTrajectory::Vec pt;
      {
        TVector3 pos, dir;
        make(par).propagate(ev % 2 ? 300. : -300., pos, dir);
        pt = {pos.X() + rnd.Gaus(0, 2), pos.Y() + rnd.Gaus(0, 2),
              pos.Z() + rnd.Gaus(0, 2)};
      }
      KinFitTrajectory::Approach a;
      make(par).closestApproachJacobian(pt, a);
      // steps large enough that rounding noise of tiny entries stays small
      const double steps[8] = {1e-5 * par[0], 1e-5, 1e-5, 1e-3,
                               1e-3,          1e-3, 1e-3, 1e-3};
      for (int j = 0; j < 8; ++j) {
        double pp[5], pm[5];
        std::copy(par, par + 5, pp);
        std::copy(par, par + 5, pm);
        KinFitTrajectory::Vec xp = pt, xm = pt, p1, d1, p2, d2;
        if (j < 5) {
          pp[j] += steps[j];
          pm[j] -= steps[j];
        } else {
          xp[j - 5] += steps[j];
          xm[j - 5] -= steps[j];
        }
        make(pp).closestApproach(xp, p1, d1, a.s);
        make(pm).closestApproach(xm, p2, d2, a.s);
        // scale: |dPos/dx| ~ 1 .. 1e5 (1/p), |dDir/dx| ~ 1e-3 .. 1e2
        double sp = 0, sd = 0;
        for (int i = 0; i < 3; ++i) {
          sp = std::max(sp, std::abs(a.dPos[i][j]));
          sd = std::max(sd, std::abs(a.dDir[i][j]));
        }
        for (int i = 0; i < 3; ++i) {
          const double np = (p1[i] - p2[i]) / (2 * steps[j]);
          const double nd = (d1[i] - d2[i]) / (2 * steps[j]);
          worst = std::max(worst, std::abs(np - a.dPos[i][j]) / (sp + 1e-6));
          worst = std::max(worst, std::abs(nd - a.dDir[i][j]) / (sd + 1e-9));
        }
      }
    }
    kftest::info("%-9s worst relative deviation %.2g", c.name, worst);
    KF_CHECK(worst < 1e-5);
  }
}

namespace {
/** State of trajectory t on the plane z = zPlane (Newton on z(s)). */
KinFitTrackStateZ stateAtZ(const KinFitTrajectory &t, double zPlane,
                           const TMatrixD &cov) {
  double s = 0;
  TVector3 pos, dir;
  for (int i = 0; i < 50; ++i) {
    t.propagate(s, pos, dir);
    const double step = (pos.Z() - zPlane) / dir.Z();
    s -= step;
    if (std::abs(step) < 1e-12)
      break;
  }
  t.propagate(s, pos, dir);
  return KinFitTrackStateZ(pos.X(), pos.Y(), pos.Z(), dir.X() / dir.Z(),
                           dir.Y() / dir.Z(), t.getCharge() / t.getMomentum(),
                           cov);
}
} // namespace

// A state taken 700 mm downstream converts back to the track parameters at
// the PCA near the vertex (uniform By and a non-uniform field; small-angle
// tracks in By can pass the z axis twice: setReferenceZ) and to the
// momentum direction at the vertex; its covariance matches the spread of converted
// smeared states.
KF_TEST(track_state_z_conversion) {
  const auto by = KinFitFieldUniform::By(-0.4);
  const KinFitFieldFunction fn([](double x, double, double z) {
    return TVector3(0.01, -0.4 * std::exp(-0.5 * std::pow(z / 800., 2)) *
                              (1. + 1e-4 * x),
                    0.02);
  });
  TMatrixD cov(5, 5);
  const double sig[5] = {0.05, 0.05, 2e-4, 2e-4, 0.01 / 1500.};
  for (int i = 0; i < 5; ++i)
    cov(i, i) = sig[i] * sig[i];
  TRandom3 rnd(91);
  for (const KinFitField *f : {(const KinFitField *)&by, (const KinFitField *)&fn}) {
    double worst = 0, worstAt = 0;
    for (int ev = 0; ev < 20; ++ev) {
      const TVector3 v(rnd.Gaus(0, 1), rnd.Gaus(0, 1), -440. + rnd.Gaus(0, 20));
      TVector3 p;
      p.SetMagThetaPhi(rnd.Uniform(300, 3000), rnd.Uniform(0.05, 0.4),
                       rnd.Uniform(-3, 3));
      const int q = ev % 2 ? 1 : -1;
      const KinFitTrajectory truth(v, p, q, f);
      double ref[5];
      KF_CHECK(truth.trackParameters(ref[0], ref[1], ref[2], ref[3], ref[4]));
      KinFitTrackStateZ st = stateAtZ(truth, 300., cov);
      st.setReferenceZ(v.Z()); // PCA near the production vertex
      KinFitParticle k;
      KF_CHECK(st.toParticle(k, 139.57, f));
      KF_CHECK_NEAR(k.getCharge(), q, 0);
      const double got[5] = {1. / k.getMomentum(), k.getThetaRad(),
                             k.getPhiRad(), k.getR(), k.getZ()};
      const double scale[5] = {1. / 300., 1., 1., 10., 10.};
      for (int i = 0; i < 5; ++i) {
        worst = std::max(worst, std::abs(got[i] - ref[i]) / scale[i]);
      }
      KinFitParticle a;
      KF_CHECK(st.toParticleAt(a, 139.57, f, v));
      worstAt = std::max(worstAt, (a.Vect() - p).Mag() / p.Mag());
      // the tangent line at the vertex passes through it
      const double sp = std::sin(a.getPhiRad()), cp = std::cos(a.getPhiRad());
      worstAt = std::max(worstAt, std::abs(a.getR() - (-v.X() * sp + v.Y() * cp)) / 10.);
    }
    kftest::info("worst relative deviation at the PCA %.2g, at the vertex %.2g",
                 worst, worstAt);
    KF_CHECK(worst < 1e-6);
    KF_CHECK(worstAt < 1e-6);
  }

  // covariance: converted smeared states vs the propagated covariance
  const TVector3 v(0.5, -0.3, -440.);
  TVector3 p;
  p.SetMagThetaPhi(1500., 0.2, 0.7);
  const KinFitTrajectory truth(v, p, 1, &by);
  const KinFitTrackStateZ st = stateAtZ(truth, 300., cov);
  KinFitParticle k0;
  KF_CHECK(st.toParticle(k0, 938.272, &by));
  const TVector3 pos = st.getPosition();
  const TVector3 mom = st.getMomentum();
  const double s0[5] = {pos.X(), pos.Y(), mom.X() / mom.Z(), mom.Y() / mom.Z(),
                        1. / 1500.};
  const int n = 3000;
  double sum[5] = {}, sum2[5] = {};
  for (int i = 0; i < n; ++i) {
    double s[5];
    for (int j = 0; j < 5; ++j)
      s[j] = s0[j] + rnd.Gaus(0, sig[j]);
    KinFitTrackStateZ sm(s[0], s[1], pos.Z(), s[2], s[3], s[4], cov);
    KinFitParticle k;
    if (!sm.toParticle(k, 938.272, &by))
      continue;
    const double d[5] = {1. / k.getMomentum() - 1. / k0.getMomentum(),
                         k.getThetaRad() - k0.getThetaRad(),
                         k.getPhiRad() - k0.getPhiRad(), k.getR() - k0.getR(),
                         k.getZ() - k0.getZ()};
    for (int j = 0; j < 5; ++j) {
      sum[j] += d[j];
      sum2[j] += d[j] * d[j];
    }
  }
  const TMatrixD &c = k0.getCovariance();
  for (int j = 0; j < 5; ++j) {
    const double var = sum2[j] / n - std::pow(sum[j] / n, 2);
    kftest::info("par %d: sample sigma / propagated sigma = %.3f", j,
                 std::sqrt(var / c(j, j)));
    KF_CHECK_NEAR(std::sqrt(var / c(j, j)), 1., 0.06);
  }
}

// Material between the vertex and the first measured plane: a proton from
// z = -440 mm crosses 4 thin layers (1-4 % X0) in By = -1 T before its
// state at z = 300 mm is measured. Toy: random kinks with the Highland
// width and the mean energy loss at each layer. With the material the
// converted parameters at the vertex have pulls N(0, 1) and no bias in 1/p;
// without it the angle pulls are too wide and 1/p is biased.
KF_TEST(track_state_z_material) {
  const auto by = KinFitFieldUniform::By(-1.0);
  KinFitMaterial mat;
  mat.addUniformLayer(-360., 0.01);
  mat.addUniformLayer(-320., 0.02);
  // map layer: 4 % X0, 1 % in the last column (x > 160 mm, never
  // reached by the toy tracks: a step in the map makes the energy loss
  // of truth and estimate differ for tracks near it)
  std::vector<float> tab(10 * 10, 0.04f);
  for (int j = 0; j < 10; ++j)
    tab[9 + 10 * j] = 0.01f;
  mat.addLayer(-140., 200., 10, tab);
  mat.addUniformLayer(0., 0.03);
  KF_CHECK(mat.getNLayers() == 4);
  KF_CHECK_NEAR(mat.radThick(2, 0., 0.), 0.04, 1e-7);
  KF_CHECK_NEAR(mat.radThick(2, 170., -90.), 0.01, 1e-7);
  KF_CHECK_NEAR(mat.radThick(2, 250., 0.), 0.04, 1e-7); // outside: centre bin
  KF_CHECK(mat.layersBetween(300., -440.).front() == 3);
  // Bethe-Bloch in silicon at minimum ionisation ~1.66 MeV cm^2/g
  KF_CHECK_NEAR(KinFitMaterial::betheBlochSi(3.5 * 3.5), 1.66, 0.05);

  const double mass = 938.272;
  TMatrixD cov(5, 5);
  const double sig[5] = {0.01, 0.01, 2e-5, 2e-5, 1e-3 / 800.};
  for (int i = 0; i < 5; ++i)
    cov(i, i) = sig[i] * sig[i];
  TRandom3 rnd(17);
  const int n = 1500;
  double sumW[2][5] = {}, sumW2[2][5] = {};
  int nOk[2] = {0, 0};
  for (int ev = 0; ev < n; ++ev) {
    const TVector3 v(rnd.Gaus(0, 0.3), rnd.Gaus(0, 0.3), -440.);
    TVector3 p;
    p.SetMagThetaPhi(rnd.Uniform(600, 1200), rnd.Uniform(0.15, 0.35),
                     rnd.Uniform(-M_PI, M_PI));
    const int q = ev % 2 ? 1 : -1;
    double ref[5];
    KF_CHECK(KinFitTrajectory(v, p, q, &by)
                 .trackParameters(ref[0], ref[1], ref[2], ref[3], ref[4]));
    // truth through the layers
    TVector3 pos = v, mom = p;
    for (int il = 0; il < mat.getNLayers(); ++il) {
      const KinFitTrajectory t(pos, mom, q, &by);
      const KinFitTrackStateZ a = stateAtZ(t, mat.getLayer(il).z, cov);
      TVector3 d = a.getMomentum().Unit();
      double s[5] = {a.getPosition().X(), a.getPosition().Y(), d.X() / d.Z(),
                     d.Y() / d.Z(), 1. / t.getMomentum()};
      double c[25] = {};
      mat.multipleScattering(il, s, mass, 1., c);
      // correlated kink in (tx, ty)
      const double l11 = std::sqrt(c[12]), l21 = c[13] / l11;
      const double l22 = std::sqrt(c[18] - l21 * l21);
      const double g1 = rnd.Gaus(), g2 = rnd.Gaus();
      s[2] += l11 * g1;
      s[3] += l21 * g1 + l22 * g2;
      const double pm = 1. / s[4];
      const double e = std::sqrt(pm * pm + mass * mass) -
                       mat.energyLoss(il, s, mass, 1.);
      const double pn = std::sqrt(e * e - mass * mass);
      pos = a.getPosition();
      mom = TVector3(s[2], s[3], 1.).Unit() * pn;
    }
    const KinFitTrajectory last(pos, mom, q, &by);
    const KinFitTrackStateZ exact = stateAtZ(last, 300., cov);
    const TVector3 m0 = exact.getMomentum();
    KinFitTrackStateZ st(exact.getPosition().X() + rnd.Gaus(0, sig[0]),
                         exact.getPosition().Y() + rnd.Gaus(0, sig[1]), 300.,
                         m0.X() / m0.Z() + rnd.Gaus(0, sig[2]),
                         m0.Y() / m0.Z() + rnd.Gaus(0, sig[3]),
                         q / m0.Mag() + rnd.Gaus(0, sig[4]), cov);
    st.setReferenceZ(-440.);
    for (int withMat = 0; withMat < 2; ++withMat) {
      st.setMaterial(withMat ? &mat : nullptr);
      KinFitParticle k;
      if (!st.toParticle(k, mass, &by))
        continue;
      ++nOk[withMat];
      const double got[5] = {1. / k.getMomentum(), k.getThetaRad(),
                             k.getPhiRad(), k.getR(), k.getZ()};
      const TMatrixD &c = k.getCovariance();
      for (int i = 0; i < 5; ++i) {
        double d = got[i] - ref[i];
        if (i == 2)
          d = std::remainder(d, 2 * M_PI);
        const double w = d / std::sqrt(c(i, i));
        sumW[withMat][i] += w;
        sumW2[withMat][i] += w * w;
      }
    }
  }
  const char *names[5] = {"1/p", "theta", "phi", "R", "Z"};
  for (int m = 0; m < 2; ++m) {
    KF_CHECK(nOk[m] > 0.99 * n);
    for (int i = 0; i < 5; ++i) {
      const double mean = sumW[m][i] / nOk[m];
      const double rms = std::sqrt(sumW2[m][i] / nOk[m] - mean * mean);
      kftest::info("%s material, %-5s pull mean %+.3f width %.3f",
                   m ? "with   " : "without", names[i], mean, rms);
      if (m) {
        KF_CHECK_NEAR(mean, 0., 0.1);
        KF_CHECK_NEAR(rms, 1., 0.07);
      }
    }
  }
  // without the material: angles far too wide, 1/p biased
  KF_CHECK(std::sqrt(sumW2[0][1] / nOk[0]) > 2.);
  KF_CHECK(std::abs(sumW[0][0] / nOk[0]) > 0.5);

  // track-fit mass: (tx, ty, q/p) covariance rescaled from the muon to the
  // proton, (x, y) unchanged, also without layers in between
  KinFitMaterial none;
  none.setTrackFitMass(105.658);
  const double p0 = 600.;
  const double k = (p0 * p0 + mass * mass) / (p0 * p0 + 105.658 * 105.658);
  KF_CHECK_NEAR(none.trackFitMassFactor(p0, mass), k, 1e-12);
  KF_CHECK_NEAR(none.trackFitMassFactor(p0, 0.), 1., 0);
  TMatrixD c0(5, 5);
  for (int i = 0; i < 5; ++i)
    for (int j = 0; j < 5; ++j)
      c0(i, j) = (i == j ? 1. : 0.3) * sig[i] * sig[j];
  KinFitTrackStateZ s0(1., 2., 300., 0.1, -0.05, 1. / p0, c0), s1;
  s0.setMaterial(&none);
  KF_CHECK(s0.transportTo(300., mass, &by, s1));
  const TMatrixD &c1 = s1.getCovariance();
  KF_CHECK_NEAR(c1(0, 0) / c0(0, 0), 1., 1e-9);
  KF_CHECK_NEAR(c1(2, 2) / c0(2, 2), k, 1e-9);
  KF_CHECK_NEAR(c1(4, 4) / c0(4, 4), k, 1e-9);
  KF_CHECK_NEAR(c1(0, 4) / c0(0, 4), std::sqrt(k), 1e-9); // numerical Jacobian
}

KF_TEST_MAIN()
