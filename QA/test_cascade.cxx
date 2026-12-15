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

// Decay chains: a V0 (K0S -> pi+ pi-) fitted with mass + vertex becomes a
// neutral track (straight line through its decay vertex along its momentum,
// with the full covariance), which then enters a common-vertex fit like a
// charged track. Two K0S from one primary vertex fix that vertex on their
// own (NDF 1).
//
//   v0_mother_*      : the V0 line from KinFitter::getVertexMother()
//                      (exact input -> truth; pulls vs the truth line)
//   double_k0s_*     : primary vertex from the two V0 lines (+ optional
//                      charged primaries): flat prob, vertex pulls

#include "KinFitTest.h"
#include "ToyTracks.h"

#include "KinFitDecayChain.h"
#include "KinFitFieldByZ.h"
#include "KinFitFieldUniform.h"
#include "KinFitter.h"

#include <TGenPhaseSpace.h>

#include <TH1D.h>

#include <algorithm>
#include <chrono>

#include <memory>
#include <string>

namespace {

constexpr double kMassK0S = 497.611;

const toy::Resolution kRes;

enum class F { Bz, ByZ };

const char *name(F f) { return f == F::Bz ? "Bz" : "By(z)"; }

/** Dipole-like profile as in test_vertexfit: 0.8 T at z = 600 mm. */
double profile(double z) {
  return 0.8 * std::exp(-0.5 * std::pow((z - 600.) / 400., 2));
}

std::unique_ptr<KinFitField> makeField(F f) {
  if (f == F::Bz)
    return std::make_unique<KinFitFieldUniform>(KinFitFieldUniform::Bz(1.0));
  TH1D h("hByZcascade", "", 120, -1000., 3000.);
  for (int i = 1; i <= 120; ++i)
    h.SetBinContent(i, profile(h.GetBinCenter(i)));
  return std::make_unique<KinFitFieldByZ>(h);
}

/** Two K0S -> pi+ pi- from one primary vertex near the target. The pions
 *  are kept within 0.05 < theta < 0.6 and p > 150 MeV/c (acceptance). */
struct K0Event {
  TVector3 pv;
  TLorentzVector k0[2], pip[2], pim[2];
  TVector3 dv[2];
};

K0Event k0Event(TRandom3 &rnd) {
  K0Event ev;
  ev.pv.SetXYZ(rnd.Gaus(0, 0.5), rnd.Gaus(0, 0.5), rnd.Uniform(-5, 5));
  auto accepted = [](const TLorentzVector &pi) {
    return pi.Theta() > 0.05 && pi.Theta() < 0.6 && pi.P() > 150.;
  };
  for (int i = 0; i < 2; ++i) {
    do {
      TVector3 p;
      p.SetMagThetaPhi(rnd.Uniform(600, 2000), rnd.Uniform(0.1, 0.45),
                       rnd.Uniform(-TMath::Pi(), TMath::Pi()));
      ev.k0[i].SetVectM(p, kMassK0S);
      ev.dv[i] = ev.pv + p.Unit() * rnd.Uniform(10, 100);
      toy::twoBodyDecay(ev.k0[i], toy::kMassPion, toy::kMassPion, rnd,
                        ev.pip[i], ev.pim[i]);
    } while (!accepted(ev.pip[i]) || !accepted(ev.pim[i]));
  }
  return ev;
}

/** Truth (1/p, theta, phi, R, Z) of the neutral line through v along p. */
void truthLine(const TVector3 &v, const TVector3 &p, double out[5]) {
  KinFitTrajectory(v, p, 0, nullptr)
      .trackParameters(out[0], out[1], out[2], out[3], out[4]);
}

/** Mass + vertex fit of the pion pair of K0S i; nullptr if it fails. */
std::unique_ptr<KinFitter> fitV0(const K0Event &ev, int i,
                                 const KinFitField &field, TRandom3 *rnd) {
  auto f = std::make_unique<KinFitter>(std::vector<KinFitParticle>{
      toy::fieldTrack(ev.pip[i], ev.dv[i], +1, &field, kRes, rnd),
      toy::fieldTrack(ev.pim[i], ev.dv[i], -1, &field, kRes, rnd)});
  f->setField(field);
  f->addMassVtxConstraint(kMassK0S);
  if (!f->fit())
    return nullptr;
  return f;
}

void checkPull(const char *what, const toy::Stats &st, double tolMean = 0.15,
               double tolWidth = 0.12) {
  kftest::info("  %-12s mean %+.3f width %.3f (n = %d)", what, st.mean(),
               st.rms(), st.n);
  KF_CHECK(st.n >= 50);
  KF_CHECK_NEAR(st.mean(), 0, tolMean);
  KF_CHECK_NEAR(st.rms(), 1, tolWidth);
}

const char *kParName[5] = {"1/p", "theta", "phi", "R", "Z"};

/** Pulls of the V0 line from getVertexMother() against the truth line. */
void runMotherPulls(F fld) {
  const auto field = makeField(fld);
  TRandom3 rnd(110);
  const int nEvents = 500;
  std::vector<toy::Stats> pull(5);
  int nOk = 0;
  for (int e = 0; e < nEvents; ++e) {
    const K0Event ev = k0Event(rnd);
    const auto f = fitV0(ev, 0, *field, &rnd);
    KinFitParticle m;
    if (!f || !f->getVertexMother(m, kMassK0S))
      continue;
    ++nOk;
    double t[5];
    truthLine(ev.dv[0], ev.k0[0].Vect(), t);
    const double fit[5] = {1. / m.getMomentum(), m.getThetaRad(),
                           m.getPhiRad(), m.getR(), m.getZ()};
    const TMatrixD &c = m.getCovariance();
    for (int j = 0; j < 5; ++j) {
      double d = fit[j] - t[j];
      if (j == 2)
        d = TVector2::Phi_mpi_pi(d);
      pull[j].add(d / std::sqrt(c(j, j)));
    }
  }
  kftest::info("K0S line, %s: %d/%d", name(fld), nOk, nEvents);
  KF_CHECK(nOk >= 0.98 * nEvents);
  for (int j = 0; j < 5; ++j)
    checkPull(kParName[j], pull[j]);
}

/** Mass + vertex fits of both V0s and their lines; false if one fails. */
bool v0Lines(const K0Event &ev, const KinFitField &field, TRandom3 *rnd,
             KinFitParticle line[2]) {
  for (int i = 0; i < 2; ++i) {
    const auto f = fitV0(ev, i, field, rnd);
    if (!f || !f->getVertexMother(line[i], kMassK0S))
      return false;
  }
  return true;
}

/** Primary vertex from the two V0 lines (+ nPrimaries charged pions from
 *  the primary vertex): converged events, prob, vertex pulls and
 *  resolutions. */
void runDoubleK0S(F fld, int nPrimaries) {
  const auto field = makeField(fld);
  TRandom3 rnd(130 + nPrimaries);
  const int nEvents = 500;
  int nConv = 0;
  toy::Stats prob;
  std::vector<toy::Stats> pull(3), res(3);
  for (int e = 0; e < nEvents; ++e) {
    const K0Event ev = k0Event(rnd);
    KinFitParticle line[2];
    if (!v0Lines(ev, *field, &rnd, line))
      continue;
    std::vector<KinFitParticle> cands = {line[0], line[1]};
    for (int k = 0; k < nPrimaries; ++k) {
      TVector3 p;
      p.SetMagThetaPhi(rnd.Uniform(300, 1500), rnd.Uniform(0.15, 0.6),
                       rnd.Uniform(-TMath::Pi(), TMath::Pi()));
      TLorentzVector lv;
      lv.SetVectM(p, toy::kMassPion);
      cands.push_back(
          toy::fieldTrack(lv, ev.pv, k % 2 ? 1 : -1, field.get(), kRes, &rnd));
    }
    KinFitter f(cands);
    f.setField(*field);
    f.addCommonVertexConstraint();
    if (!f.fit())
      continue;
    ++nConv;
    KF_CHECK(f.getNDF() == 2 * (2 + nPrimaries) - 3);
    prob.add(f.getProb());
    const TMatrixD &c = f.getVertexCovariance();
    for (int j = 0; j < 3; ++j) {
      const double d = f.getVertex()[j] - ev.pv[j];
      pull[j].add(d / std::sqrt(c(j, j)));
      res[j].add(d);
    }
  }
  kftest::info("2 K0S + %d primaries, %s: converged %d/%d, <prob> = %.3f "
               "+- %.3f",
               nPrimaries, name(fld), nConv, nEvents, prob.mean(),
               prob.meanError());
  KF_CHECK(nConv >= 0.98 * nEvents);
  KF_CHECK_NEAR(prob.mean(), 0.5, 0.05);
  const char *vn[3] = {"PV x", "PV y", "PV z"};
  for (int j = 0; j < 3; ++j) {
    kftest::info("  %-12s rms %.3f mm", vn[j], res[j].rms());
    checkPull(vn[j], pull[j]);
  }
}

/** D+ -> K- pi+ pi+ (charged mother, helix in the field). */
void runChargedMother(F fld) {
  const auto field = makeField(fld);
  TRandom3 rnd(150);
  const double mD = 1869.66;
  const int nEvents = 500;
  std::vector<toy::Stats> pull(5);
  int nOk = 0;
  for (int e = 0; e < nEvents; ++e) {
    TVector3 p;
    p.SetMagThetaPhi(rnd.Uniform(1500, 4000), rnd.Uniform(0.1, 0.4),
                     rnd.Uniform(-TMath::Pi(), TMath::Pi()));
    TLorentzVector D;
    D.SetVectM(p, mD);
    const TVector3 pv(rnd.Gaus(0, 0.5), rnd.Gaus(0, 0.5), rnd.Uniform(-5, 5));
    const TVector3 dv = pv + p.Unit() * rnd.Uniform(10, 100);
    // momentum at the decay vertex: the D+ curls from pv to dv
    double t[5];
    KinFitTrajectory traj(pv, p, +1, field.get());
    // decay point and momentum along the helix from pv
    TVector3 pos, dir;
    traj.propagate((dv - pv).Mag(), pos, dir);
    D.SetVectM(p.Mag() * dir, mD);
    KinFitTrajectory(pos, D.Vect(), +1, field.get())
        .trackParameters(t[0], t[1], t[2], t[3], t[4]);
    TGenPhaseSpace ps;
    const double masses[3] = {toy::kMassKaon, toy::kMassPion, toy::kMassPion};
    ps.SetDecay(D, 3, masses);
    ps.Generate();
    const int q[3] = {-1, +1, +1};
    std::vector<KinFitParticle> cands;
    for (int k = 0; k < 3; ++k)
      cands.push_back(toy::fieldTrack(*ps.GetDecay(k), pos, q[k], field.get(),
                                      kRes, &rnd));
    KinFitter f(cands);
    f.setField(*field);
    f.addMassVtxConstraint(mD);
    KinFitParticle m;
    if (!f.fit() || !f.getVertexMother(m))
      continue;
    ++nOk;
    KF_CHECK(m.getCharge() == 1);
    const double fit[5] = {1. / m.getMomentum(), m.getThetaRad(),
                           m.getPhiRad(), m.getR(), m.getZ()};
    const TMatrixD &c = m.getCovariance();
    for (int j = 0; j < 5; ++j) {
      double d = fit[j] - t[j];
      if (j == 2)
        d = TVector2::Phi_mpi_pi(d);
      pull[j].add(d / std::sqrt(c(j, j)));
    }
  }
  kftest::info("D+ -> K- pi+ pi+, %s: %d/%d mothers", name(fld), nOk,
               nEvents);
  KF_CHECK(nOk >= 0.98 * nEvents);
  for (int j = 0; j < 5; ++j)
    checkPull(kParName[j], pull[j]);
}

// ---------------------------------------------------------------------------
// Xi- -> Lambda pi-, Lambda -> p pi- (sequential fit)
// ---------------------------------------------------------------------------

constexpr double kMassXi = 1321.71;

/** Xi- from a primary vertex near the target, curving in the field to its
 *  decay after 10..80 mm of path; the Lambda flies 10..100 mm. Two charged
 *  primary pions come from the same primary vertex. Final-state particles
 *  within 0.05 < theta < 0.6 and p > 150 MeV/c. */
struct XiEvent {
  TVector3 pv, xiVtx, lamVtx;
  TLorentzVector xiProd, xiDecay, lam, piXi, p, piLam, prim[2];
};

XiEvent xiEvent(const KinFitField &field, TRandom3 &rnd) {
  XiEvent ev;
  auto accepted = [](const TLorentzVector &t) {
    return t.Theta() > 0.05 && t.Theta() < 0.6 && t.P() > 150.;
  };
  ev.pv.SetXYZ(rnd.Gaus(0, 0.5), rnd.Gaus(0, 0.5), rnd.Uniform(-5, 5));
  do {
    TVector3 p;
    p.SetMagThetaPhi(rnd.Uniform(1000, 3000), rnd.Uniform(0.1, 0.4),
                     rnd.Uniform(-TMath::Pi(), TMath::Pi()));
    ev.xiProd.SetVectM(p, kMassXi);
    TVector3 dir;
    KinFitTrajectory(ev.pv, p, -1, &field)
        .propagate(rnd.Uniform(10, 80), ev.xiVtx, dir);
    ev.xiDecay.SetVectM(p.Mag() * dir, kMassXi);
    toy::twoBodyDecay(ev.xiDecay, toy::kMassLambda, toy::kMassPion, rnd,
                      ev.lam, ev.piXi);
    ev.lamVtx = ev.xiVtx + ev.lam.Vect().Unit() * rnd.Uniform(10, 100);
    toy::twoBodyDecay(ev.lam, toy::kMassProton, toy::kMassPion, rnd, ev.p,
                      ev.piLam);
  } while (!accepted(ev.piXi) || !accepted(ev.p) || !accepted(ev.piLam));
  for (auto &t : ev.prim) {
    TVector3 p;
    p.SetMagThetaPhi(rnd.Uniform(300, 1500), rnd.Uniform(0.15, 0.6),
                     rnd.Uniform(-TMath::Pi(), TMath::Pi()));
    t.SetVectM(p, toy::kMassPion);
  }
  return ev;
}

/** Result of the three sequential fits. */
struct XiFit {
  bool ok = false;
  double probLam = 0, probXi = 0, probPV = 0;
  double chi2Max = 0; // largest chi2 of the three fits
  int ndfLam = 0, ndfXi = 0, ndfPV = 0;
  TVector3 lamVtx, xiVtx, pv;
  TMatrixD lamVtxCov{3, 3}, xiVtxCov{3, 3}, pvCov{3, 3};
  KinFitParticle lam, xi; // as tracks: Lambda line, Xi- helix
  double mXiFree = 0;     // m(Lambda pi-) of a vertex-only Xi fit
};

/** Lambda: p pi- mass + vertex -> line; Xi: Lambda line + pi- mass +
 *  vertex -> helix; primary vertex: Xi helix + 2 charged primaries. */
/** Measured tracks of an Xi event: p, pi- (Lambda), pi- (Xi), 2 primaries. */
std::vector<KinFitParticle> xiTracks(const XiEvent &ev,
                                     const KinFitField &field, TRandom3 *rnd) {
  return {toy::fieldTrack(ev.p, ev.lamVtx, +1, &field, kRes, rnd),
          toy::fieldTrack(ev.piLam, ev.lamVtx, -1, &field, kRes, rnd),
          toy::fieldTrack(ev.piXi, ev.xiVtx, -1, &field, kRes, rnd),
          toy::fieldTrack(ev.prim[0], ev.pv, +1, &field, kRes, rnd),
          toy::fieldTrack(ev.prim[1], ev.pv, -1, &field, kRes, rnd)};
}

XiFit fitXi(const std::vector<KinFitParticle> &t, const KinFitField &field) {
  XiFit r;
  KinFitter fl({t[0], t[1]});
  fl.setField(field);
  fl.addMassVtxConstraint(toy::kMassLambda);
  if (!fl.fit() || !fl.getVertexMother(r.lam, toy::kMassLambda))
    return r;
  r.probLam = fl.getProb();
  r.chi2Max = fl.getChi2();
  r.ndfLam = fl.getNDF();
  r.lamVtx = fl.getVertex();
  r.lamVtxCov = fl.getVertexCovariance();

  const KinFitParticle &piXi = t[2];
  {
    KinFitter fv({r.lam, piXi}); // vertex only: free Xi mass
    fv.setField(field);
    fv.addCommonVertexConstraint();
    if (fv.fit())
      r.mXiFree = (fv.getDaughter(0) + fv.getDaughter(1)).M();
  }
  KinFitter fx({r.lam, piXi});
  fx.setField(field);
  fx.addMassVtxConstraint(kMassXi);
  if (!fx.fit() || !fx.getVertexMother(r.xi, kMassXi))
    return r;
  r.probXi = fx.getProb();
  r.chi2Max = std::max(r.chi2Max, fx.getChi2());
  r.ndfXi = fx.getNDF();
  r.xiVtx = fx.getVertex();
  r.xiVtxCov = fx.getVertexCovariance();

  KinFitter fp({r.xi, t[3], t[4]});
  fp.setField(field);
  fp.addCommonVertexConstraint();
  if (!fp.fit())
    return r;
  r.probPV = fp.getProb();
  r.chi2Max = std::max(r.chi2Max, fp.getChi2());
  r.ndfPV = fp.getNDF();
  r.pv = fp.getVertex();
  r.pvCov = fp.getVertexCovariance();
  r.ok = true;
  return r;
}

/** Fitted track parameters of a mother particle. */
void trackParams(const KinFitParticle &m, double out[5]) {
  out[0] = 1. / m.getMomentum();
  out[1] = m.getThetaRad();
  out[2] = m.getPhiRad();
  out[3] = m.getR();
  out[4] = m.getZ();
}

/** Truth track parameters of the Lambda line and the Xi- helix. */
void truthXi(const XiEvent &ev, const KinFitField &field, double lam[5],
             double xi[5]) {
  truthLine(ev.lamVtx, ev.lam.Vect(), lam);
  KinFitTrajectory(ev.xiVtx, ev.xiDecay.Vect(), -1, &field)
      .trackParameters(xi[0], xi[1], xi[2], xi[3], xi[4]);
}

void runXiPulls(F fld) {
  const auto field = makeField(fld);
  TRandom3 rnd(170);
  const int nEvents = 500;
  int nOk = 0;
  toy::Stats prob[3], mFree;
  std::vector<toy::Stats> vtx(9), lam(5), xi(5);
  for (int e = 0; e < nEvents; ++e) {
    const XiEvent ev = xiEvent(*field, rnd);
    const XiFit r = fitXi(xiTracks(ev, *field, &rnd), *field);
    if (!r.ok)
      continue;
    ++nOk;
    KF_CHECK(r.ndfLam == 2 && r.ndfXi == 2 && r.ndfPV == 3);
    prob[0].add(r.probLam);
    prob[1].add(r.probXi);
    prob[2].add(r.probPV);
    if (r.mXiFree > 0)
      mFree.add(r.mXiFree - kMassXi);
    const TVector3 *fitV[3] = {&r.lamVtx, &r.xiVtx, &r.pv};
    const TVector3 *trueV[3] = {&ev.lamVtx, &ev.xiVtx, &ev.pv};
    const TMatrixD *cov[3] = {&r.lamVtxCov, &r.xiVtxCov, &r.pvCov};
    for (int k = 0; k < 3; ++k)
      for (int j = 0; j < 3; ++j)
        vtx[3 * k + j].add(((*fitV[k])[j] - (*trueV[k])[j]) /
                           std::sqrt((*cov[k])(j, j)));
    double tl[5], tx[5], fl[5], fx[5];
    truthXi(ev, *field, tl, tx);
    trackParams(r.lam, fl);
    trackParams(r.xi, fx);
    for (int j = 0; j < 5; ++j) {
      double dl = fl[j] - tl[j], dx = fx[j] - tx[j];
      if (j == 2) {
        dl = TVector2::Phi_mpi_pi(dl);
        dx = TVector2::Phi_mpi_pi(dx);
      }
      lam[j].add(dl / std::sqrt(r.lam.getCovariance()(j, j)));
      xi[j].add(dx / std::sqrt(r.xi.getCovariance()(j, j)));
    }
  }
  kftest::info("Xi- chain, %s: %d/%d complete; m(Lambda pi-) - m_Xi "
               "without Xi mass constraint: mean %+.2f rms %.2f MeV",
               name(fld), nOk, nEvents, mFree.mean(), mFree.rms());
  KF_CHECK(nOk >= 0.97 * nEvents);
  KF_CHECK_NEAR(mFree.mean(), 0, 0.5);
  const char *pn[3] = {"Lambda", "Xi", "PV"};
  for (int k = 0; k < 3; ++k) {
    kftest::info("  <prob> %-6s %.3f +- %.3f", pn[k], prob[k].mean(),
                 prob[k].meanError());
    KF_CHECK_NEAR(prob[k].mean(), 0.5, 0.05);
  }
  const char *xyz = "xyz";
  for (int k = 0; k < 3; ++k)
    for (int j = 0; j < 3; ++j)
      checkPull((std::string(pn[k]) + " v" + xyz[j]).c_str(), vtx[3 * k + j]);
  for (int j = 0; j < 5; ++j)
    checkPull((std::string("Lambda ") + kParName[j]).c_str(), lam[j]);
  for (int j = 0; j < 5; ++j)
    checkPull((std::string("Xi ") + kParName[j]).c_str(), xi[j]);
}

/** Global fit of the whole chain (KinFitDecayChain) with the same tracks. */
struct XiGlobal {
  bool ok = false;
  double chi2 = 0, prob = 0;
  int ndf = 0;
  TVector3 v[3];  // PV, Xi, Lambda
  TMatrixD c[3] = {TMatrixD(3, 3), TMatrixD(3, 3), TMatrixD(3, 3)};
  KinFitParticle lam, xi;
  std::vector<double> pull;
};

XiGlobal fitXiGlobal(const std::vector<KinFitParticle> &t,
                     const KinFitField &field) {
  XiGlobal g;
  KinFitDecayChain c;
  c.setField(field);
  const int pv = c.addVertex();
  const int xv = c.addVertex(pv, kMassXi);
  const int lv = c.addVertex(xv, toy::kMassLambda);
  c.addTrack(lv, t[0]);
  c.addTrack(lv, t[1]);
  c.addTrack(xv, t[2]);
  c.addTrack(pv, t[3]);
  c.addTrack(pv, t[4]);
  if (!c.fit() || !c.getMother(lv, g.lam, toy::kMassLambda) ||
      !c.getMother(xv, g.xi, kMassXi))
    return g;
  g.chi2 = c.getChi2();
  g.prob = c.getProb();
  g.ndf = c.getNDF();
  const int idx[3] = {pv, xv, lv};
  for (int k = 0; k < 3; ++k) {
    g.v[k] = c.getVertex(idx[k]);
    g.c[k] = c.getVertexCovariance(idx[k]);
  }
  for (int i = 0; i < 25; ++i)
    g.pull.push_back(c.getPull(i));
  g.ok = true;
  return g;
}

/** Global vs sequential on the same events: global pulls and probability,
 *  vertex resolutions of both. */
void runXiGlobal(F fld) {
  const auto field = makeField(fld);
  TRandom3 rnd(190);
  const int nEvents = 300;
  int nOk = 0;
  toy::Stats prob;
  std::vector<toy::Stats> vtx(9), trk(25), lam(5), xi(5), resG(9), resS(9);
  for (int e = 0; e < nEvents; ++e) {
    const XiEvent ev = xiEvent(*field, rnd);
    const std::vector<KinFitParticle> t = xiTracks(ev, *field, &rnd);
    const XiGlobal g = fitXiGlobal(t, *field);
    const XiFit s = fitXi(t, *field);
    if (!g.ok)
      continue;
    ++nOk;
    KF_CHECK(g.ndf == 7);
    prob.add(g.prob);
    const TVector3 *truth[3] = {&ev.pv, &ev.xiVtx, &ev.lamVtx};
    const TVector3 *seq[3] = {&s.pv, &s.xiVtx, &s.lamVtx};
    for (int k = 0; k < 3; ++k)
      for (int j = 0; j < 3; ++j) {
        const double d = g.v[k][j] - (*truth[k])[j];
        vtx[3 * k + j].add(d / std::sqrt(g.c[k](j, j)));
        resG[3 * k + j].add(d);
        if (s.ok)
          resS[3 * k + j].add((*seq[k])[j] - (*truth[k])[j]);
      }
    for (int i = 0; i < 25; ++i)
      if (g.pull[i] > -9999)
        trk[i].add(g.pull[i]);
    double tl[5], tx[5], fl[5], fx[5];
    truthXi(ev, *field, tl, tx);
    trackParams(g.lam, fl);
    trackParams(g.xi, fx);
    for (int j = 0; j < 5; ++j) {
      double dl = fl[j] - tl[j], dx = fx[j] - tx[j];
      if (j == 2) {
        dl = TVector2::Phi_mpi_pi(dl);
        dx = TVector2::Phi_mpi_pi(dx);
      }
      lam[j].add(dl / std::sqrt(g.lam.getCovariance()(j, j)));
      xi[j].add(dx / std::sqrt(g.xi.getCovariance()(j, j)));
    }
  }
  kftest::info("Xi- chain global, %s: converged %d/%d, <prob> %.3f +- %.3f",
               name(fld), nOk, nEvents, prob.mean(), prob.meanError());
  KF_CHECK(nOk >= 0.97 * nEvents);
  KF_CHECK_NEAR(prob.mean(), 0.5, 0.05);
  const char *vn[3] = {"PV", "Xi", "Lambda"};
  const char *xyz = "xyz";
  for (int k = 0; k < 3; ++k)
    for (int j = 0; j < 3; ++j) {
      const int i = 3 * k + j;
      kftest::info("  %-6s %c  rms global %.3f mm, sequential %.3f mm",
                   vn[k], xyz[j], resG[i].rms(), resS[i].rms());
      // the global fit uses all information: never worse
      KF_CHECK(resG[i].rms() < 1.05 * resS[i].rms());
      checkPull((std::string(vn[k]) + " v" + xyz[j]).c_str(), vtx[i]);
    }
  const char *tn[5] = {"p", "pi(L)", "pi(Xi)", "prim1", "prim2"};
  for (int i = 0; i < 25; ++i)
    checkPull((std::string(tn[i / 5]) + " " + kParName[i % 5]).c_str(),
              trk[i]);
  for (int j = 0; j < 5; ++j)
    checkPull((std::string("Lambda ") + kParName[j]).c_str(), lam[j]);
  for (int j = 0; j < 5; ++j)
    checkPull((std::string("Xi ") + kParName[j]).c_str(), xi[j]);
}

/** Two K0S from one primary vertex, global (PV + 2 V0 vertices, NDF 5). */
void runDoubleK0SGlobal(F fld) {
  const auto field = makeField(fld);
  TRandom3 rnd(210);
  const int nEvents = 300;
  int nOk = 0;
  toy::Stats prob;
  std::vector<toy::Stats> pull(9), resG(3), resS(3);
  for (int e = 0; e < nEvents; ++e) {
    const K0Event ev = k0Event(rnd);
    std::vector<KinFitParticle> t;
    for (int i = 0; i < 2; ++i) {
      t.push_back(toy::fieldTrack(ev.pip[i], ev.dv[i], +1, field.get(), kRes,
                                  &rnd));
      t.push_back(toy::fieldTrack(ev.pim[i], ev.dv[i], -1, field.get(), kRes,
                                  &rnd));
    }
    KinFitDecayChain c;
    c.setField(*field);
    const int pv = c.addVertex();
    for (int i = 0; i < 2; ++i) {
      const int v = c.addVertex(pv, kMassK0S);
      c.addTrack(v, t[2 * i]);
      c.addTrack(v, t[2 * i + 1]);
    }
    if (!c.fit())
      continue;
    ++nOk;
    KF_CHECK(c.getNDF() == 5);
    prob.add(c.getProb());
    const TVector3 *truth[3] = {&ev.pv, &ev.dv[0], &ev.dv[1]};
    for (int k = 0; k < 3; ++k) {
      const TMatrixD cv = c.getVertexCovariance(k);
      for (int j = 0; j < 3; ++j)
        pull[3 * k + j].add((c.getVertex(k)[j] - (*truth[k])[j]) /
                            std::sqrt(cv(j, j)));
    }
    // sequential on the same tracks
    KinFitParticle line[2];
    bool okS = true;
    for (int i = 0; i < 2 && okS; ++i) {
      KinFitter f({t[2 * i], t[2 * i + 1]});
      f.setField(*field);
      f.addMassVtxConstraint(kMassK0S);
      okS = f.fit() && f.getVertexMother(line[i], kMassK0S);
    }
    KinFitter fp({line[0], line[1]});
    fp.setField(*field);
    fp.addCommonVertexConstraint();
    okS = okS && fp.fit();
    for (int j = 0; j < 3; ++j) {
      resG[j].add(c.getVertex(pv)[j] - ev.pv[j]);
      if (okS)
        resS[j].add(fp.getVertex()[j] - ev.pv[j]);
    }
  }
  kftest::info("2 K0S global, %s: converged %d/%d, <prob> %.3f +- %.3f",
               name(fld), nOk, nEvents, prob.mean(), prob.meanError());
  KF_CHECK(nOk >= 0.97 * nEvents);
  KF_CHECK_NEAR(prob.mean(), 0.5, 0.05);
  const char *xyz = "xyz";
  for (int j = 0; j < 3; ++j) {
    kftest::info("  PV %c rms global %.3f mm, sequential %.3f mm", xyz[j],
                 resG[j].rms(), resS[j].rms());
    KF_CHECK(resG[j].rms() < 1.05 * resS[j].rms());
  }
  const char *vn[3] = {"PV", "K0S 1", "K0S 2"};
  for (int k = 0; k < 3; ++k)
    for (int j = 0; j < 3; ++j)
      checkPull((std::string(vn[k]) + " v" + xyz[j]).c_str(),
                pull[3 * k + j]);
}

/** Reference Jacobian of constraints() by Richardson extrapolation of
 *  central differences (steps h and h/2: error O(h^4)). */
TMatrixD referenceJacobian(const KinFitDecayChain &c, const TMatrixD &a,
                           const TMatrixD &xi, bool wrtVertex,
                           const std::vector<double> &step) {
  const TMatrixD &z = wrtVertex ? xi : a;
  const int n = z.GetNrows();
  const int rows = c.constraints(a, xi).GetNrows();
  TMatrixD J(rows, n);
  auto central = [&](int i, double h) {
    TMatrixD zp(z), zm(z);
    zp(i, 0) += h;
    zm(i, 0) -= h;
    const TMatrixD fp = wrtVertex ? c.constraints(a, zp) : c.constraints(zp, xi);
    const TMatrixD fm = wrtVertex ? c.constraints(a, zm) : c.constraints(zm, xi);
    return TMatrixD(fp - fm) * (1. / (2 * h));
  };
  for (int i = 0; i < n; ++i) {
    const TMatrixD d1 = central(i, step[i]), d2 = central(i, 0.5 * step[i]);
    for (int r = 0; r < rows; ++r)
      J(r, i) = (4 * d2(r, 0) - d1(r, 0)) / 3.;
  }
  return J;
}

/** Relative errors of a Jacobian (D | E) against a reference: each row's
 *  error |dJ_rc| sigma_c relative to the row's size sqrt(sum_c (J_rc
 *  sigma_c)^2), i.e. the error of the predicted constraint change for
 *  one-sigma changes of the inputs. */
void jacobianErrors(const TMatrixD &J, const TMatrixD &Jref,
                    const std::vector<double> &sigma,
                    std::vector<double> &out) {
  for (int r = 0; r < J.GetNrows(); ++r) {
    double norm = 0;
    for (int c = 0; c < J.GetNcols(); ++c)
      norm += std::pow(Jref(r, c) * sigma[c], 2);
    norm = std::sqrt(norm);
    if (norm == 0)
      continue;
    for (int c = 0; c < J.GetNcols(); ++c)
      if (J(r, c) != 0 || Jref(r, c) != 0) // skip structural zeros
        out.push_back(std::abs(J(r, c) - Jref(r, c)) * sigma[c] / norm);
  }
}

double quantile(std::vector<double> v, double q) {
  if (v.empty())
    return 0;
  std::sort(v.begin(), v.end());
  return v[std::min(v.size() - 1, (size_t)(q * v.size()))];
}

KinFitDecayChain xiChain(const std::vector<KinFitParticle> &t,
                         const KinFitField &field, bool analytic) {
  KinFitDecayChain c;
  c.setField(field);
  c.setNumericalDerivatives(!analytic);
  const int pv = c.addVertex();
  const int xv = c.addVertex(pv, kMassXi);
  const int lv = c.addVertex(xv, toy::kMassLambda);
  c.addTrack(lv, t[0]);
  c.addTrack(lv, t[1]);
  c.addTrack(xv, t[2]);
  c.addTrack(pv, t[3]);
  c.addTrack(pv, t[4]);
  return c;
}

/** Analytic vs numerical derivatives of KinFitDecayChain on the Xi- chain:
 *  Jacobian accuracy against a Richardson reference (at the start values),
 *  differences of the fit results, time per fit. */
void runDerivativePrecision(F fld) {
  const auto field = makeField(fld);
  TRandom3 rnd(230);
  const int nEvents = 100;
  std::vector<double> errA, errN;
  double maxDv = 0, maxDchi2 = 0, maxDcov = 0, maxDpull = 0;
  double tA = 0, tN = 0;
  int nBoth = 0, nA = 0, nN = 0;
  for (int e = 0; e < nEvents; ++e) {
    const XiEvent ev = xiEvent(*field, rnd);
    const std::vector<KinFitParticle> t = xiTracks(ev, *field, &rnd);
    KinFitDecayChain ca = xiChain(t, *field, true);
    KinFitDecayChain cn = xiChain(t, *field, false);
    // Jacobians at the start values
    TMatrixD a, xi;
    if (ca.getStartValues(a, xi)) {
      std::vector<double> sA, sX(xi.GetNrows(), 0.1); // vertex scale 0.1 mm
      for (const KinFitParticle &p : t)
        for (int j = 0; j < 5; ++j)
          sA.push_back(std::sqrt(p.getCovariance()(j, j)));
      std::vector<double> hA(sA), hX(sX);
      for (double &h : hA)
        h *= 0.1; // Richardson: truncation O(h^4), least rounding noise
      for (double &h : hX)
        h *= 0.1; // Richardson: truncation O(h^4), least rounding noise
      const TMatrixD Dref = referenceJacobian(ca, a, xi, false, hA);
      const TMatrixD Eref = referenceJacobian(ca, a, xi, true, hX);
      TMatrixD DA, EA, DN, EN;
      if (ca.derivatives(a, xi, DA, EA) && cn.derivatives(a, xi, DN, EN)) {
        jacobianErrors(DA, Dref, sA, errA);
        jacobianErrors(EA, Eref, sX, errA);
        jacobianErrors(DN, Dref, sA, errN);
        jacobianErrors(EN, Eref, sX, errN);
      }
    }
    auto t0 = std::chrono::steady_clock::now();
    const bool okA = ca.fit();
    auto t1 = std::chrono::steady_clock::now();
    const bool okN = cn.fit();
    auto t2 = std::chrono::steady_clock::now();
    tA += std::chrono::duration<double, std::milli>(t1 - t0).count();
    tN += std::chrono::duration<double, std::milli>(t2 - t1).count();
    nA += okA;
    nN += okN;
    if (!okA || !okN)
      continue;
    ++nBoth;
    maxDchi2 = std::max(maxDchi2, std::abs(ca.getChi2() - cn.getChi2()));
    for (int k = 0; k < 3; ++k) {
      const TMatrixD cA = ca.getVertexCovariance(k),
                     cN = cn.getVertexCovariance(k);
      for (int j = 0; j < 3; ++j) {
        maxDv = std::max(maxDv, std::abs(ca.getVertex(k)[j] -
                                         cn.getVertex(k)[j]) /
                                    std::sqrt(cA(j, j)));
        maxDcov = std::max(maxDcov, std::abs(cA(j, j) / cN(j, j) - 1));
      }
    }
    for (int i = 0; i < 25; ++i)
      if (ca.getPull(i) > -9999 && cn.getPull(i) > -9999)
        maxDpull = std::max(maxDpull, std::abs(ca.getPull(i) - cn.getPull(i)));
  }
  kftest::info("%s: Jacobian error vs Richardson reference (per 1 sigma, "
               "relative to the row; %zu non-zero entries):", name(fld),
               errA.size());
  kftest::info("  analytic : median %.1e, 99%% %.1e, max %.1e",
               quantile(errA, 0.5), quantile(errA, 0.99), quantile(errA, 1.));
  kftest::info("  numerical: median %.1e, 99%% %.1e, max %.1e",
               quantile(errN, 0.5), quantile(errN, 0.99), quantile(errN, 1.));
  kftest::info("fits: analytic %d, numerical %d converged of %d", nA, nN,
               nEvents);
  kftest::info("analytic - numerical: max |dv|/sigma %.1e, |dchi2| %.1e, "
               "vertex variance rel. %.1e, |dpull| %.1e",
               maxDv, maxDchi2, maxDcov, maxDpull);
  kftest::info("time per fit: analytic %.2f ms, numerical %.2f ms",
               tA / nEvents, tN / nEvents);
  KF_CHECK(nA == nN && nBoth >= 0.97 * nEvents);
  KF_CHECK(quantile(errA, 0.99) < 1e-6);
  KF_CHECK(quantile(errN, 0.99) < 1e-6);
  KF_CHECK(quantile(errA, 1.) < 1e-3);
  KF_CHECK(quantile(errN, 1.) < 1e-3);
  KF_CHECK(maxDv < 1e-2);
  KF_CHECK(maxDchi2 < 1e-2);
  KF_CHECK(maxDcov < 1e-3);
  KF_CHECK(maxDpull < 1e-2);
}

} // namespace

// Exact input: the V0 line is the truth line; no mother without a fit.
KF_TEST(v0_mother_exact) {
  const auto field = makeField(F::ByZ);
  TRandom3 rnd(100);
  {
    const K0Event ev = k0Event(rnd);
    KinFitter f({toy::fieldTrack(ev.pip[0], ev.dv[0], +1, field.get(), kRes),
                 toy::fieldTrack(ev.pim[0], ev.dv[0], -1, field.get(), kRes)});
    f.setField(*field);
    f.addMassVtxConstraint(kMassK0S);
    KinFitParticle m;
    KF_CHECK(!f.getVertexMother(m)); // not fitted yet
  }
  double worst[5] = {};
  for (int e = 0; e < 20; ++e) {
    const K0Event ev = k0Event(rnd);
    const auto f = fitV0(ev, 0, *field, nullptr);
    KF_CHECK(f != nullptr);
    if (!f)
      continue;
    KinFitParticle m;
    KF_CHECK(f->getVertexMother(m));
    KF_CHECK(m.getCharge() == 0);
    KF_CHECK_NEAR(m.M(), kMassK0S, 1e-3);
    KF_CHECK_NEAR((TVector3(m.getVertexX(), m.getVertexY(), m.getVertexZ()) -
                   ev.dv[0]).Mag(), 0, 1e-4);
    double t[5];
    truthLine(ev.dv[0], ev.k0[0].Vect(), t);
    const double fit[5] = {1. / m.getMomentum(), m.getThetaRad(),
                           m.getPhiRad(), m.getR(), m.getZ()};
    for (int j = 0; j < 5; ++j)
      worst[j] = std::max(worst[j], std::abs(fit[j] - t[j]) /
                                        std::max(std::abs(t[j]), 1.));
    // covariance: symmetric, positive diagonal, |correlations| <= 1
    const TMatrixD &c = m.getCovariance();
    for (int i = 0; i < 5; ++i) {
      KF_CHECK(c(i, i) > 0);
      for (int j = 0; j < i; ++j) {
        KF_CHECK(c(i, j) == c(j, i));
        KF_CHECK(std::abs(c(i, j)) <= std::sqrt(c(i, i) * c(j, j)) * 1.0001);
      }
    }
  }
  kftest::info("worst rel. deviation from truth: %g %g %g %g %g", worst[0],
               worst[1], worst[2], worst[3], worst[4]);
  for (double w : worst)
    KF_CHECK(w < 1e-6);
}

KF_TEST(v0_mother_pulls_Bz) { runMotherPulls(F::Bz); }
KF_TEST(v0_mother_pulls_ByZ) { runMotherPulls(F::ByZ); }

// Primary vertex from two K0S lines alone (NDF 1) and with two charged
// primaries (NDF 5).
KF_TEST(double_k0s_pv_Bz) { runDoubleK0S(F::Bz, 0); }
KF_TEST(double_k0s_pv_ByZ) { runDoubleK0S(F::ByZ, 0); }
KF_TEST(double_k0s_pv_primaries_ByZ) { runDoubleK0S(F::ByZ, 2); }

// Charged mother: helix through the decay vertex.
KF_TEST(charged_mother_pulls_Bz) { runChargedMother(F::Bz); }
KF_TEST(charged_mother_pulls_ByZ) { runChargedMother(F::ByZ); }

// Xi- -> Lambda pi-, Lambda -> p pi-: exact input reproduces the truth at
// every stage.
KF_TEST(xi_chain_exact) {
  const auto field = makeField(F::ByZ);
  TRandom3 rnd(160);
  double worstV = 0, worstPar = 0, worstChi2 = 0;
  for (int e = 0; e < 20; ++e) {
    const XiEvent ev = xiEvent(*field, rnd);
    const XiFit r = fitXi(xiTracks(ev, *field, nullptr), *field);
    KF_CHECK(r.ok);
    if (!r.ok)
      continue;
    worstV = std::max({worstV, (r.lamVtx - ev.lamVtx).Mag(),
                       (r.xiVtx - ev.xiVtx).Mag(), (r.pv - ev.pv).Mag()});
    worstChi2 = std::max(worstChi2, r.chi2Max);
    double tl[5], tx[5], fl[5], fx[5];
    truthXi(ev, *field, tl, tx);
    trackParams(r.lam, fl);
    trackParams(r.xi, fx);
    for (int j = 0; j < 5; ++j)
      worstPar = std::max({worstPar,
                           std::abs(fl[j] - tl[j]) / std::max(std::abs(tl[j]), 1.),
                           std::abs(fx[j] - tx[j]) / std::max(std::abs(tx[j]), 1.)});
    KF_CHECK(r.xi.getCharge() == -1 && r.lam.getCharge() == 0);
    KF_CHECK_NEAR(std::abs(r.mXiFree - kMassXi), 0, 1e-3);
  }
  kftest::info("worst |v - truth| %g mm, rel. parameter deviation %g, chi2 %g",
               worstV, worstPar, worstChi2);
  KF_CHECK(worstV < 1e-3);
  KF_CHECK(worstPar < 1e-6);
  KF_CHECK(worstChi2 < 1e-6);
}

KF_TEST(xi_chain_pulls_Bz) { runXiPulls(F::Bz); }
KF_TEST(xi_chain_pulls_ByZ) { runXiPulls(F::ByZ); }

// Global fit of the whole Xi- chain: exact input -> truth.
KF_TEST(xi_global_exact) {
  const auto field = makeField(F::ByZ);
  TRandom3 rnd(180);
  double worstV = 0, worstChi2 = 0, worstPar = 0;
  for (int e = 0; e < 20; ++e) {
    const XiEvent ev = xiEvent(*field, rnd);
    const XiGlobal g = fitXiGlobal(xiTracks(ev, *field, nullptr), *field);
    KF_CHECK(g.ok);
    if (!g.ok)
      continue;
    KF_CHECK(g.ndf == 7);
    worstChi2 = std::max(worstChi2, g.chi2);
    worstV = std::max({worstV, (g.v[0] - ev.pv).Mag(),
                       (g.v[1] - ev.xiVtx).Mag(), (g.v[2] - ev.lamVtx).Mag()});
    double tl[5], tx[5], fl[5], fx[5];
    truthXi(ev, *field, tl, tx);
    trackParams(g.lam, fl);
    trackParams(g.xi, fx);
    for (int j = 0; j < 5; ++j)
      worstPar = std::max(
          {worstPar, std::abs(fl[j] - tl[j]) / std::max(std::abs(tl[j]), 1.),
           std::abs(fx[j] - tx[j]) / std::max(std::abs(tx[j]), 1.)});
    KF_CHECK(g.xi.getCharge() == -1 && g.lam.getCharge() == 0);
  }
  kftest::info("worst |v - truth| %g mm, rel. parameter deviation %g, chi2 %g",
               worstV, worstPar, worstChi2);
  KF_CHECK(worstV < 1e-3);
  KF_CHECK(worstPar < 1e-6);
  KF_CHECK(worstChi2 < 1e-6);
}

KF_TEST(xi_global_vs_sequential_Bz) { runXiGlobal(F::Bz); }
KF_TEST(xi_global_vs_sequential_ByZ) { runXiGlobal(F::ByZ); }
KF_TEST(double_k0s_global_ByZ) { runDoubleK0SGlobal(F::ByZ); }

// Analytic vs numerical derivatives of the global fit.
KF_TEST(chain_derivatives_Bz) { runDerivativePrecision(F::Bz); }
KF_TEST(chain_derivatives_ByZ) { runDerivativePrecision(F::ByZ); }

KF_TEST_MAIN()
