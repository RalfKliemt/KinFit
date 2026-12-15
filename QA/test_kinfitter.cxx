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

// Tests for KinFitter, per constraint type:
//   exact_<C>    : unsmeared input -> converges, chi2 ~ 0, parameters kept
//   pulls_<C>    : smeared input   -> constraint fulfilled after the fit,
//                                     pulls ~ N(0,1), <prob> ~ 0.5
//   jacobian_<C> : analytic Feta_eval / Fxi_eval == finite differences of
//                  f_eval
// plus a few behavioural edge cases.
//
// Physics: Lambda -> p pi- from a displaced vertex (see ToyTracks.h).

#include "KinFitTest.h"
#include "JacobianCheck.h"
#include "ToyTracks.h"

#include "KinFitter.h"

#include <TDecompChol.h>

#include <string>

namespace {

enum class C { FourC, Mass, Vertex, MassVtx, MissingMass, MissingParticle, ThreeC };

const char *name(C c) {
  switch (c) {
  case C::FourC: return "4C";
  case C::Mass: return "Mass";
  case C::Vertex: return "Vertex";
  case C::MassVtx: return "MassVtx";
  case C::MissingMass: return "MissingMass";
  case C::MissingParticle: return "MissingParticle";
  case C::ThreeC: return "3C";
  }
  return "?";
}

/** Everything a fit needs plus the truth. */
struct Scenario {
  std::vector<KinFitParticle> cands; // measured
  KinFitParticle mother;             // 3C only (measured direction/position)
  TLorentzVector init;               // initial system (4C, Missing*)
  double mass = 0;                   // constraint mass
  TLorentzVector missingTruth;       // MissingParticle only
};

const toy::Resolution kTrackRes;

// Resolution of the Lambda direction/position for the 3C fit.
constexpr double kMotherSigmaTheta = 0.01, kMotherSigmaPhi = 0.01;
constexpr double kMotherSigmaR = 1.0, kMotherSigmaZ = 2.0;

KinFitParticle motherCandidate(const toy::LambdaEvent &ev, bool smear,
                               TRandom3 &rnd) {
  double R, Z;
  toy::straightRZ(ev.primaryVertex, ev.lambda.Vect(), R, Z);
  double theta = ev.lambda.Theta(), phi = ev.lambda.Phi();
  if (smear) {
    theta = rnd.Gaus(theta, kMotherSigmaTheta);
    phi = rnd.Gaus(phi, kMotherSigmaPhi);
    R = rnd.Gaus(R, kMotherSigmaR);
    Z = rnd.Gaus(Z, kMotherSigmaZ);
  }
  // |p| is a free parameter in the 3C fit; start 5 % off.
  TLorentzVector lv;
  TVector3 p;
  p.SetMagThetaPhi(1.05 * ev.lambda.P(), theta, phi);
  lv.SetVectM(p, toy::kMassLambda);
  KinFitParticle m(lv, R, Z);
  TMatrixD cov(5, 5);
  cov(0, 0) = 1e6; // not used: 1/p of the mother is unmeasured
  cov(1, 1) = kMotherSigmaTheta * kMotherSigmaTheta;
  cov(2, 2) = kMotherSigmaPhi * kMotherSigmaPhi;
  cov(3, 3) = kMotherSigmaR * kMotherSigmaR;
  cov(4, 4) = kMotherSigmaZ * kMotherSigmaZ;
  m.setCovariance(cov);
  return m;
}

Scenario makeScenario(C c, bool smear, TRandom3 &rnd) {
  const toy::LambdaEvent ev = toy::lambdaEvent(rnd);
  auto track = [&](const TLorentzVector &lv) {
    return smear ? toy::smearedTrack(lv, ev.decayVertex, kTrackRes, rnd)
                 : toy::exactTrack(lv, ev.decayVertex, kTrackRes);
  };

  Scenario s;
  switch (c) {
  case C::FourC:
    s.cands = {track(ev.proton), track(ev.pion)};
    s.init = ev.lambda;
    break;
  case C::Mass:
  case C::Vertex:
  case C::MassVtx:
    s.cands = {track(ev.proton), track(ev.pion)};
    s.mass = toy::kMassLambda;
    break;
  case C::MissingMass:
    // Lambda known, only the proton measured, pion missing.
    s.cands = {track(ev.proton)};
    s.init = ev.lambda;
    s.mass = toy::kMassPion;
    break;
  case C::MissingParticle: {
    // Initial system = Lambda + K+; p and pi- measured, K+ missing.
    TVector3 pK;
    pK.SetMagThetaPhi(rnd.Uniform(300, 800), rnd.Uniform(0.3, 1.2),
                      rnd.Uniform(-TMath::Pi(), TMath::Pi()));
    s.missingTruth.SetVectM(pK, toy::kMassKaon);
    s.cands = {track(ev.proton), track(ev.pion)};
    s.init = ev.lambda + s.missingTruth;
    s.mass = toy::kMassKaon;
    break;
  }
  case C::ThreeC:
    s.cands = {track(ev.proton), track(ev.pion)};
    s.mother = motherCandidate(ev, smear, rnd);
    break;
  }
  return s;
}

void addConstraint(KinFitter &f, C c, const Scenario &s) {
  switch (c) {
  case C::FourC: f.add4Constraint(s.init); break;
  case C::Mass: f.addMassConstraint(s.mass); break;
  case C::Vertex: f.addVertexConstraint(); break;
  case C::MassVtx: f.addMassVtxConstraint(s.mass); break;
  case C::MissingMass: f.addMissingMassConstraint(s.init, s.mass); break;
  case C::MissingParticle: f.addMissingParticleConstraint(s.init, s.mass); break;
  case C::ThreeC: f.add3Constraint(s.mother); break;
  }
}

/** Indices (5*i + j) of the measured parameters that enter the constraint. */
std::vector<int> constrainedParameters(C c, int nCands) {
  std::vector<int> idx;
  for (int i = 0; i < nCands; ++i) {
    for (int j = 0; j < 5; ++j) {
      const bool momentum = j < 3;
      const bool vertexPar = j >= 1;
      bool used = false;
      switch (c) {
      case C::Vertex: used = vertexPar && i < 2; break;
      case C::MassVtx: used = momentum || (vertexPar && i < 2); break;
      default: used = momentum; break;
      }
      if (used)
        idx.push_back(5 * i + j);
    }
  }
  if (c == C::ThreeC) // mother theta, phi (R, Z do not enter the 3C equations)
    for (int j = 0; j < 2; ++j)
      idx.push_back(5 * nCands + j);
  return idx;
}

TVector3 basePoint(const KinFitParticle &p) {
  return TVector3(-p.getR() * std::sin(p.Phi()), p.getR() * std::cos(p.Phi()),
                  p.getZ());
}

double lineDistance(const KinFitParticle &a, const KinFitParticle &b) {
  const TVector3 n = a.Vect().Unit().Cross(b.Vect().Unit());
  return std::abs(n.Dot(basePoint(a) - basePoint(b))) / n.Mag();
}

TLorentzVector sum(const std::vector<KinFitParticle> &v) {
  TLorentzVector s;
  for (const auto &p : v)
    s += p;
  return s;
}

/** Check that the fitted particles fulfil the constraint. */
void checkConstraintFulfilled(C c, const Scenario &s, KinFitter &f) {
  std::vector<KinFitParticle> d;
  f.getDaughters(d);
  const double tolP = 1e-2;  // MeV
  const double tolX = 1e-3;  // mm
  switch (c) {
  case C::FourC: {
    const TLorentzVector diff = sum(d) - s.init;
    KF_CHECK_NEAR(diff.Px(), 0, tolP);
    KF_CHECK_NEAR(diff.Py(), 0, tolP);
    KF_CHECK_NEAR(diff.Pz(), 0, tolP);
    KF_CHECK_NEAR(diff.E(), 0, tolP);
    break;
  }
  case C::Mass:
    KF_CHECK_NEAR(sum(d).M(), s.mass, tolP);
    break;
  case C::Vertex:
    KF_CHECK_NEAR(lineDistance(d[0], d[1]), 0, tolX);
    break;
  case C::MassVtx:
    KF_CHECK_NEAR(sum(d).M(), s.mass, tolP);
    KF_CHECK_NEAR(lineDistance(d[0], d[1]), 0, tolX);
    break;
  case C::MissingMass:
    KF_CHECK_NEAR((s.init - sum(d)).M(), s.mass, tolP);
    break;
  case C::MissingParticle: {
    const TLorentzVector diff = sum(d) + f.getMissingDaughter() - s.init;
    KF_CHECK_NEAR(diff.Px(), 0, tolP);
    KF_CHECK_NEAR(diff.Py(), 0, tolP);
    KF_CHECK_NEAR(diff.Pz(), 0, tolP);
    KF_CHECK_NEAR(diff.E(), 0, tolP);
    KF_CHECK_NEAR(f.getMissingDaughter().M(), s.mass, tolP);
    break;
  }
  case C::ThreeC: {
    const TLorentzVector diff = sum(d) - f.getMother();
    KF_CHECK_NEAR(diff.Px(), 0, tolP);
    KF_CHECK_NEAR(diff.Py(), 0, tolP);
    KF_CHECK_NEAR(diff.Pz(), 0, tolP);
    KF_CHECK_NEAR(diff.E(), 0, tolP);
    KF_CHECK_NEAR(f.getMother().M(), toy::kMassLambda, tolP);
    break;
  }
  }
}

// ---------------------------------------------------------------------------
// Generic test bodies
// ---------------------------------------------------------------------------

void runExact(C c) {
  TRandom3 rnd(100);
  int nConverged = 0;
  const int nEvents = 50;
  double worstChi2 = 0, worstShift = 0;
  for (int ev = 0; ev < nEvents; ++ev) {
    Scenario s = makeScenario(c, false, rnd);
    KinFitter f(s.cands);
    addConstraint(f, c, s);
    if (!f.fit())
      continue;
    ++nConverged;
    worstChi2 = std::max(worstChi2, std::abs(f.getChi2()));
    for (size_t i = 0; i < s.cands.size(); ++i)
      worstShift = std::max(
          worstShift, (f.getDaughter(i).Vect() - s.cands[i].Vect()).Mag());
    if (c == C::MissingParticle)
      KF_CHECK_NEAR((f.getMissingDaughter().Vect() - s.missingTruth.Vect()).Mag(),
                    0, 1e-3);
  }
  kftest::info("%s exact: converged %d/%d, worst chi2 %g, worst |dp| %g MeV/c",
               name(c), nConverged, nEvents, worstChi2, worstShift);
  KF_CHECK(nConverged == nEvents);
  KF_CHECK(worstChi2 < 1e-6);
  KF_CHECK(worstShift < 1e-3);
}

void runPulls(C c) {
  TRandom3 rnd(200);
  const int nEvents = 1000;
  int nConverged = 0;
  toy::Stats prob;
  int nProbBelow5 = 0;
  std::vector<toy::Stats> pulls;
  std::vector<int> idx;

  for (int ev = 0; ev < nEvents; ++ev) {
    Scenario s = makeScenario(c, true, rnd);
    KinFitter f(s.cands);
    addConstraint(f, c, s);
    if (!f.fit())
      continue;
    ++nConverged;
    if (nConverged <= 20) // spot-check the constraint on a subset
      checkConstraintFulfilled(c, s, f);
    prob.add(f.getProb());
    if (f.getProb() < 0.05)
      ++nProbBelow5;
    if (idx.empty()) {
      idx = constrainedParameters(c, s.cands.size());
      pulls.resize(idx.size());
    }
    for (size_t k = 0; k < idx.size(); ++k)
      pulls[k].add(f.getPull(idx[k]));
  }

  kftest::info("%s: converged %d/%d, <prob> = %.3f +- %.3f, P(prob<0.05) = %.3f",
               name(c), nConverged, nEvents, prob.mean(), prob.meanError(),
               nConverged ? double(nProbBelow5) / nConverged : 0.);
  KF_CHECK(nConverged >= 0.99 * nEvents);
  if (nConverged < 100)
    return;

  KF_CHECK_NEAR(prob.mean(), 0.5, 0.04);
  KF_CHECK_NEAR(double(nProbBelow5) / nConverged, 0.05, 0.025);
  const char *par[5] = {"1/p", "theta", "phi", "R", "Z"};
  for (size_t k = 0; k < idx.size(); ++k) {
    const int i = idx[k] / 5, j = idx[k] % 5;
    kftest::info("  pull particle %d %-5s: mean %+.3f width %.3f", i, par[j],
                 pulls[k].mean(), pulls[k].rms());
    KF_CHECK_NEAR(pulls[k].mean(), 0, 0.12);
    KF_CHECK_NEAR(pulls[k].rms(), 1, 0.12);
  }
}

void runJacobian(C c) {
  TRandom3 rnd(300);
  for (int ev = 0; ev < 5; ++ev) {
    Scenario s = makeScenario(c, true, rnd);
    KinFitter fitter(s.cands);
    addConstraint(fitter, c, s);
    TMatrixD y, xi;
    KF_CHECK(fitter.getStartValues(y, xi));

    compareJacobian("Feta", fitter.Feta_eval(y, xi),
                    [&](const TMatrixD &yy) { return fitter.f_eval(yy, xi); },
                    y);
    if (c == C::ThreeC || c == C::MissingParticle || c == C::Vertex ||
        c == C::MassVtx)
      compareJacobian(
          "Fxi", fitter.Fxi_eval(y, xi),
          [&](const TMatrixD &xx) { return fitter.f_eval(y, xx); }, xi);
  }
}

} // namespace

// ---------------------------------------------------------------------------
// Cases. Known failures are registered as DISABLED in QA/CMakeLists.txt.
// ---------------------------------------------------------------------------

KF_TEST(exact_4C) { runExact(C::FourC); }
KF_TEST(exact_Mass) { runExact(C::Mass); }
KF_TEST(exact_Vertex) { runExact(C::Vertex); }
KF_TEST(exact_MassVtx) { runExact(C::MassVtx); }
KF_TEST(exact_MissingMass) { runExact(C::MissingMass); }
KF_TEST(exact_MissingParticle) { runExact(C::MissingParticle); }
KF_TEST(exact_3C) { runExact(C::ThreeC); }

KF_TEST(pulls_4C) { runPulls(C::FourC); }
KF_TEST(pulls_Mass) { runPulls(C::Mass); }
KF_TEST(pulls_Vertex) { runPulls(C::Vertex); }
KF_TEST(pulls_MassVtx) { runPulls(C::MassVtx); }
KF_TEST(pulls_MissingMass) { runPulls(C::MissingMass); }
KF_TEST(pulls_MissingParticle) { runPulls(C::MissingParticle); }
KF_TEST(pulls_3C) { runPulls(C::ThreeC); }

KF_TEST(jacobian_4C) { runJacobian(C::FourC); }
KF_TEST(jacobian_Mass) { runJacobian(C::Mass); }
KF_TEST(jacobian_Vertex) { runJacobian(C::Vertex); }
KF_TEST(jacobian_MassVtx) { runJacobian(C::MassVtx); }
KF_TEST(jacobian_MissingMass) { runJacobian(C::MissingMass); }
KF_TEST(jacobian_MissingParticle) { runJacobian(C::MissingParticle); }
KF_TEST(jacobian_3C) { runJacobian(C::ThreeC); }

// Parameters that do not enter the constraint have an undefined pull,
// reported as -10000 (documented in docs/kinfitter.md).
KF_TEST(pull_of_unconstrained_parameter) {
  TRandom3 rnd(400);
  Scenario s = makeScenario(C::Mass, true, rnd);
  KinFitter f(s.cands);
  f.addMassConstraint(s.mass);
  KF_CHECK(f.fit());
  KF_CHECK_NEAR(f.getPull(3), -10000, 0); // R of particle 0
  KF_CHECK_NEAR(f.getPull(4), -10000, 0); // Z of particle 0
}

// Mass constraint on the first n particles only.
KF_TEST(mass_exclusive_candidates) {
  TRandom3 rnd(500);
  Scenario s = makeScenario(C::Mass, true, rnd);
  TLorentzVector extra;
  extra.SetXYZM(100, 50, 400, toy::kMassPion);
  s.cands.push_back(toy::smearedTrack(extra, TVector3(1, 1, 1), kTrackRes, rnd));
  KinFitter f(s.cands);
  f.setNumberOfExclusiveCandidates(2);
  f.addMassConstraint(s.mass);
  KF_CHECK(f.fit());
  KF_CHECK_NEAR((f.getDaughter(0) + f.getDaughter(1)).M(), s.mass, 1e-2);
  // The third particle is not constrained and must stay where it was.
  KF_CHECK_NEAR((f.getDaughter(2).Vect() - s.cands[2].Vect()).Mag(), 0, 1e-6);
}

// A single measured track with a missing particle: Lambda -> p (pi-),
// initial system = Lambda. The 4C formulation is singular (D V D^T has
// rank 3), so it is solved as (P_init - p)^2 = m_miss^2 (it used to fail).
KF_TEST(missing_particle_single_track) {
  TRandom3 rnd(600);
  // exact input: chi2 ~ 0, missing particle = true pion
  for (int ev = 0; ev < 20; ++ev) {
    const toy::LambdaEvent l = toy::lambdaEvent(rnd);
    std::vector<KinFitParticle> cands = {
        toy::exactTrack(l.proton, l.decayVertex, kTrackRes)};
    KinFitter f(cands);
    f.addMissingParticleConstraint(l.lambda, toy::kMassPion);
    KF_CHECK(f.fit());
    KF_CHECK(f.getNDF() == 1);
    KF_CHECK(f.getChi2() < 1e-6);
    KF_CHECK_NEAR((f.getMissingDaughter().Vect() - l.pion.Vect()).Mag(), 0,
                  1e-3);
  }
  // smeared input: flat probability, missing mass exact
  toy::Stats prob, pullPx;
  for (int ev = 0; ev < 1000; ++ev) {
    const toy::LambdaEvent l = toy::lambdaEvent(rnd);
    std::vector<KinFitParticle> cands = {
        toy::smearedTrack(l.proton, l.decayVertex, kTrackRes, rnd)};
    KinFitter f(cands);
    f.addMissingParticleConstraint(l.lambda, toy::kMassPion);
    if (!f.fit())
      continue;
    prob.add(f.getProb());
    KF_CHECK_NEAR(f.getMissingDaughter().M(), toy::kMassPion, 1e-3);
    const TMatrixD &c = f.getMissingDaughterCovariance();
    pullPx.add((f.getMissingDaughter().Px() - l.pion.Px()) /
               std::sqrt(c(0, 0)));
  }
  kftest::info("1-track MissingParticle: n %d <prob> %.3f, pull px %.3f +- "
               "%.3f",
               prob.n, prob.mean(), pullPx.mean(), pullPx.rms());
  KF_CHECK(prob.n >= 990);
  KF_CHECK_NEAR(prob.mean(), 0.5, 0.04);
  // fitted - truth over the fitted error: width <= 1 (the constraint adds
  // information), not >> 1
  KF_CHECK(pullPx.rms() < 1.15);
}

// The 3x3 covariance of the missing particle (two measured tracks) matches
// the spread of the fitted momentum around the truth.
KF_TEST(missing_particle_covariance) {
  TRandom3 rnd(601);
  toy::Stats pull[3];
  for (int ev = 0; ev < 1000; ++ev) {
    Scenario s = makeScenario(C::MissingParticle, true, rnd);
    KinFitter f(s.cands);
    f.addMissingParticleConstraint(s.init, s.mass);
    if (!f.fit())
      continue;
    const TMatrixD &c = f.getMissingDaughterCovariance();
    KF_CHECK(c.GetNrows() == 3 && c.GetNcols() == 3);
    const TVector3 diff = f.getMissingDaughter().Vect() - s.missingTruth.Vect();
    for (int k = 0; k < 3; ++k)
      pull[k].add(diff[k] / std::sqrt(c(k, k)));
  }
  for (int k = 0; k < 3; ++k) {
    kftest::info("missing p[%d]: pull mean %+.3f rms %.3f", k, pull[k].mean(),
                 pull[k].rms());
    KF_CHECK_NEAR(pull[k].mean(), 0, 0.12);
    KF_CHECK_NEAR(pull[k].rms(), 1, 0.12);
  }
}

// Two identical mass constraints: D V D^T is singular up to rounding. The
// fit must fail instead of inverting a near-singular matrix.
KF_TEST(near_singular_system_fails) {
  TRandom3 rnd(602);
  Scenario s = makeScenario(C::Mass, true, rnd);
  KinFitter f(s.cands);
  f.addMassConstraint(s.mass);
  f.addMassConstraint(s.mass);
  KF_CHECK(!f.fit());
}

// Tracks with phi close to +-pi: the fitted tracks are returned with phi in
// (-pi, pi] and theta in [0, pi], and still fulfil the constraint.
KF_TEST(angles_normalised_near_pi) {
  TRandom3 rnd(603);
  int nConverged = 0;
  for (int ev = 0; ev < 50; ++ev) {
    toy::LambdaEvent l = toy::lambdaEvent(rnd);
    // rotate the event so that the proton points to phi ~ pi
    const double rot = TMath::Pi() - l.proton.Phi() + rnd.Gaus(0, 0.005);
    for (TLorentzVector *v : {&l.lambda, &l.proton, &l.pion})
      v->RotateZ(rot);
    l.decayVertex.RotateZ(rot);
    std::vector<KinFitParticle> cands = {
        toy::smearedTrack(l.proton, l.decayVertex, kTrackRes, rnd),
        toy::smearedTrack(l.pion, l.decayVertex, kTrackRes, rnd)};
    KinFitter f(cands);
    f.add4Constraint(l.lambda);
    if (!f.fit())
      continue;
    ++nConverged;
    for (int i = 0; i < 2; ++i) {
      const KinFitParticle &d = f.getDaughter(i);
      KF_CHECK(d.getPhiRad() > -TMath::Pi() && d.getPhiRad() <= TMath::Pi());
      KF_CHECK(d.getThetaRad() >= 0 && d.getThetaRad() <= TMath::Pi());
      KF_CHECK_NEAR(d.getPhiRad(), d.Phi(), 1e-12);
    }
    const TLorentzVector diff = f.getDaughter(0) + f.getDaughter(1) - l.lambda;
    KF_CHECK_NEAR(diff.Px(), 0, 1e-2);
    KF_CHECK_NEAR(diff.E(), 0, 1e-2);
  }
  KF_CHECK(nConverged == 50);
}

// A measured parameter that is exactly zero (R = 0 for a track from the
// origin) must not prevent convergence (the relative convergence criterion
// used to divide by it).
KF_TEST(converges_with_zero_parameters) {
  TRandom3 rnd(700);
  int nConverged = 0;
  for (int ev = 0; ev < 20; ++ev) {
    Scenario s = makeScenario(C::Mass, true, rnd);
    for (auto &c : s.cands) {
      c.setR(0);
      c.setZ(0);
    }
    KinFitter f(s.cands);
    f.addMassConstraint(s.mass);
    nConverged += f.fit();
  }
  KF_CHECK(nConverged == 20);
}

// One iteration only: fit() reports success, the constraint is linearised
// once.
KF_TEST(single_iteration_returns_true) {
  TRandom3 rnd(800);
  Scenario s = makeScenario(C::Mass, true, rnd);
  KinFitter f(s.cands);
  f.addMassConstraint(s.mass);
  f.setNumberOfIterations(1);
  KF_CHECK(f.fit());
}

// Mass constraint with three particles: the Jacobian used to zero
// H(row, 4 + 4q), i.e. the phi derivative of particle 2.
KF_TEST(jacobian_Mass_three_particles) {
  TRandom3 rnd(900);
  for (int ev = 0; ev < 5; ++ev) {
    Scenario s = makeScenario(C::Mass, true, rnd);
    TLorentzVector extra;
    extra.SetXYZM(120, -60, 350, toy::kMassPion);
    s.cands.push_back(
        toy::smearedTrack(extra, TVector3(1, 1, 1), kTrackRes, rnd));
    KinFitter fitter(s.cands);
    fitter.addMassConstraint(1500.);
    TMatrixD y, xi;
    KF_CHECK(fitter.getStartValues(y, xi));
    compareJacobian("Feta", fitter.Feta_eval(y, xi),
                    [&](const TMatrixD &yy) { return fitter.f_eval(yy, xi); },
                    y);
  }
}

// Two mass constraints on particle subsets via setUseCandInFit(): the path
// used to be unreachable (selection cleared before it was tested).
KF_TEST(two_mass_constraints_on_subsets) {
  TRandom3 rnd(901);
  int nConverged = 0;
  for (int ev = 0; ev < 20; ++ev) {
    const toy::LambdaEvent l1 = toy::lambdaEvent(rnd);
    const toy::LambdaEvent l2 = toy::lambdaEvent(rnd);
    std::vector<KinFitParticle> cands = {
        toy::smearedTrack(l1.proton, l1.decayVertex, kTrackRes, rnd),
        toy::smearedTrack(l2.proton, l2.decayVertex, kTrackRes, rnd),
        toy::smearedTrack(l1.pion, l1.decayVertex, kTrackRes, rnd),
        toy::smearedTrack(l2.pion, l2.decayVertex, kTrackRes, rnd)};
    KinFitter f(cands);
    f.setUseCandInFit(0);
    f.setUseCandInFit(2);
    f.addMassConstraint(toy::kMassLambda);
    f.setUseCandInFit(1);
    f.setUseCandInFit(3);
    f.addMassConstraint(toy::kMassLambda);
    if (!f.fit())
      continue;
    ++nConverged;
    KF_CHECK(f.getNDF() == 2);
    KF_CHECK_NEAR((f.getDaughter(0) + f.getDaughter(2)).M(), toy::kMassLambda,
                  1e-2);
    KF_CHECK_NEAR((f.getDaughter(1) + f.getDaughter(3)).M(), toy::kMassLambda,
                  1e-2);
  }
  KF_CHECK(nConverged == 20);
}

// A mass constraint is appended to another constraint (used to replace it).
KF_TEST(vertex_plus_mass) {
  TRandom3 rnd(902);
  int nConverged = 0;
  for (int ev = 0; ev < 20; ++ev) {
    Scenario s = makeScenario(C::Vertex, true, rnd);
    KinFitter f(s.cands);
    f.addVertexConstraint();
    f.addMassConstraint(toy::kMassLambda);
    if (!f.fit())
      continue;
    ++nConverged;
    KF_CHECK(f.getNDF() == 2);
    KF_CHECK_NEAR((f.getDaughter(0) + f.getDaughter(1)).M(), toy::kMassLambda,
                  1e-2);
    KF_CHECK_NEAR(lineDistance(f.getDaughter(0), f.getDaughter(1)), 0, 1e-3);
  }
  KF_CHECK(nConverged == 20);
}

// No constraint / two exclusive kinematic constraint types / 3C + vertex:
// fit() returns false (used to abort() resp. silently use only the last one).
KF_TEST(invalid_configuration_returns_false) {
  TRandom3 rnd(903);
  Scenario s = makeScenario(C::FourC, true, rnd);
  KinFitter none(s.cands);
  KF_CHECK(!none.fit());
  KinFitter both(s.cands);
  both.add4Constraint(s.init);
  both.addMissingMassConstraint(s.init, 100.);
  KF_CHECK(!both.fit());
  // 3C cannot be combined with the common vertex
  Scenario s3 = makeScenario(C::ThreeC, true, rnd);
  KinFitter threeC(s3.cands);
  threeC.add3Constraint(s3.mother);
  threeC.addCommonVertexConstraint();
  KF_CHECK(!threeC.fit());
}

// NDF = number of equations - number of unmeasured parameters.
KF_TEST(ndf_per_constraint) {
  TRandom3 rnd(904);
  const std::pair<C, int> expected[] = {
      {C::FourC, 4}, {C::Mass, 1},   {C::Vertex, 1},         {C::MassVtx, 2},
      {C::ThreeC, 3}, {C::MissingMass, 1}, {C::MissingParticle, 1}};
  for (const auto &e : expected) {
    Scenario s = makeScenario(e.first, true, rnd);
    KinFitter f(s.cands);
    addConstraint(f, e.first, s);
    f.fit();
    KF_CHECK(f.getNDF() == e.second);
  }
}

// The fitted covariance of each daughter is a symmetric 5x5 block with
// correlations, and fitting twice gives the same result (fit() used to
// overwrite the measurements with the fitted values).
KF_TEST(covariance_symmetric_and_refit_stable) {
  TRandom3 rnd(905);
  Scenario s = makeScenario(C::FourC, true, rnd);
  KinFitter f(s.cands);
  f.add4Constraint(s.init);
  KF_CHECK(f.fit());
  const double chi2 = f.getChi2();
  const TMatrixD cov = f.getDaughter(0).getCovariance();
  double offDiag = 0;
  for (int i = 0; i < 5; ++i)
    for (int j = 0; j < 5; ++j) {
      KF_CHECK_NEAR(cov(i, j), cov(j, i), 1e-9 * std::abs(cov(i, i)));
      if (i != j)
        offDiag = std::max(offDiag, std::abs(cov(i, j)));
    }
  KF_CHECK(offDiag > 0);
  KF_CHECK(f.fit());
  KF_CHECK_NEAR(f.getChi2(), chi2, 1e-9 * std::max(1., chi2));
}

// 4C with an uncertain initial system: the true initial four-momentum is
// spread with a covariance C (beam divergence / momentum spread). With
// add4Constraint(lv, C) the fit is consistent again (flat P(chi2), unit
// pulls of the tracks and of the fitted initial system against the true
// one), the daughters add up to the fitted initial system, and C = 0 is
// the exact 4C.
KF_TEST(four_constraint_initial_state_covariance) {
  const double sig[4] = {15., 15., 25., 20.}; // MeV: px, py, pz, E
  TMatrixD C(4, 4);
  for (int i = 0; i < 4; ++i)
    C(i, i) = sig[i] * sig[i];
  C(0, 1) = C(1, 0) = 0.3 * sig[0] * sig[1]; // some correlation
  const int nEvents = 1000;
  for (int withCov = 0; withCov < 2; ++withCov) {
    TRandom3 rnd(906);
    toy::Stats prob, initPull[4];
    std::vector<toy::Stats> pulls(6);
    int nConverged = 0, nBelow5 = 0;
    TDecompChol chol(C);
    KF_CHECK(chol.Decompose());
    const TMatrixD U = chol.GetU(); // C = U^T U
    for (int ev = 0; ev < nEvents; ++ev) {
      Scenario s = makeScenario(C::FourC, true, rnd);
      // nominal initial system = true one + Gaussian(C)
      double z[4], dc[4] = {0, 0, 0, 0};
      for (int k = 0; k < 4; ++k)
        z[k] = rnd.Gaus();
      for (int i = 0; i < 4; ++i)
        for (int k = 0; k < 4; ++k)
          dc[i] += U(k, i) * z[k];
      const TLorentzVector truth = s.init;
      const TLorentzVector nominal(truth.Px() + dc[0], truth.Py() + dc[1],
                                   truth.Pz() + dc[2], truth.E() + dc[3]);
      KinFitter f(s.cands);
      if (withCov)
        f.add4Constraint(nominal, C);
      else
        f.add4Constraint(nominal);
      if (!f.fit())
        continue;
      ++nConverged;
      prob.add(f.getProb());
      nBelow5 += f.getProb() < 0.05;
      for (int k = 0; k < 6; ++k) // 1/p, theta, phi of both tracks
        pulls[k].add(f.getPull(5 * (k / 3) + k % 3));
      if (!withCov)
        continue;
      const TLorentzVector &fit = f.getFittedInitialState();
      const TMatrixD &V = f.getFittedInitialStateCovariance();
      std::vector<KinFitParticle> d;
      f.getDaughters(d);
      const TLorentzVector diff = sum(d) - fit;
      KF_CHECK_NEAR(diff.Px(), 0, 1e-2);
      KF_CHECK_NEAR(diff.E(), 0, 1e-2);
      const double fv[4] = {fit.Px(), fit.Py(), fit.Pz(), fit.E()};
      const double tv[4] = {truth.Px(), truth.Py(), truth.Pz(), truth.E()};
      for (int i = 0; i < 4; ++i) {
        KF_CHECK(V(i, i) > 0 && V(i, i) < C(i, i));
        initPull[i].add((fv[i] - tv[i]) / std::sqrt(V(i, i)));
      }
    }
    kftest::info("4C, initial system spread, %s: converged %d/%d, <prob> = "
                 "%.3f, P(prob<0.05) = %.3f",
                 withCov ? "with C" : "without C", nConverged, nEvents,
                 prob.mean(), double(nBelow5) / std::max(nConverged, 1));
    if (withCov) {
      KF_CHECK(nConverged >= 0.99 * nEvents);
      KF_CHECK_NEAR(prob.mean(), 0.5, 0.04);
      KF_CHECK_NEAR(double(nBelow5) / nConverged, 0.05, 0.025);
      for (auto &p : pulls) {
        KF_CHECK_NEAR(p.mean(), 0, 0.12);
        KF_CHECK_NEAR(p.rms(), 1, 0.12);
      }
      for (int i = 0; i < 4; ++i) {
        kftest::info("  fitted initial system - truth, component %d: pull "
                     "mean %+.3f width %.3f", i, initPull[i].mean(),
                     initPull[i].rms());
        KF_CHECK_NEAR(initPull[i].mean(), 0, 0.12);
        KF_CHECK_NEAR(initPull[i].rms(), 1, 0.12);
      }
    } else {
      // the spread is ignored: P(chi2) piles up at 0 (and many fits fail)
      KF_CHECK(nConverged > 0);
      KF_CHECK(double(nBelow5) / nConverged > 0.2);
    }
  }
  // C = 0: identical to the exact constraint
  TRandom3 rnd(907);
  Scenario s = makeScenario(C::FourC, true, rnd);
  KinFitter a(s.cands), b(s.cands);
  a.add4Constraint(s.init);
  b.add4Constraint(s.init, TMatrixD(4, 4));
  KF_CHECK(a.fit() && b.fit());
  KF_CHECK_NEAR(a.getChi2(), b.getChi2(), 1e-9 * std::max(1., a.getChi2()));
}

KF_TEST_MAIN()
