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

#include "KinFitDecayChain.h"
#include "KinFitLinalg.h"
#include "KinFitTrajectory.h"
#include "KinFitVertexFinderField.h"

#include <TMath.h>
#include <TVector2.h>

#include <cmath>
#include <iostream>
#include <limits>

using kinfit::assign;
using kinfit::invertSPD;
using kinfit::normaliseAngles;

namespace {
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

/** Smallest determinant of the correlation matrix of the fitted vertices
 * accepted by invertSPD(). The vertices of a chain are strongly correlated
 * (each decay vertex lies on its mother's line through the next one, and
 * forward vertices are long along z): on the Xi- toy it is 1e-29..1e-10,
 * median 1e-18, for well-determined fits. The Cholesky decomposition must
 * still succeed (positive definite). */
constexpr double kMinVertexCorrDet = 1e-40;

/** Coordinate axis least aligned with dir (reference for the residual
 * directions, as in KinFitter). */
TVector3 residualAxis(const TVector3 &dir) {
  const double ax = std::abs(dir.X()), ay = std::abs(dir.Y()),
               az = std::abs(dir.Z());
  return ax <= ay && ax <= az   ? TVector3(1, 0, 0)
         : ay <= ax && ay <= az ? TVector3(0, 1, 0)
                                : TVector3(0, 0, 1);
}

/** Distance of the closest approach (pos, dir) from point, projected on
 * e1 = dir x axis / |.| and e2 = dir x e1. */
void residuals(const TVector3 &pos, const TVector3 &dir, const TVector3 &point,
               const TVector3 &axis, double &r0, double &r1) {
  const TVector3 e1 = dir.Cross(axis).Unit();
  const TVector3 e2 = dir.Cross(e1);
  const TVector3 d = pos - point;
  r0 = d.Dot(e1);
  r1 = d.Dot(e2);
}
} // namespace

int KinFitDecayChain::addVertex(int parent, double mass) {
  if (parent >= (int)fVtx.size() || parent < -1)
    return -1;
  Vertex v;
  v.parent = parent;
  v.mass = mass;
  fVtx.push_back(v);
  const int j = (int)fVtx.size() - 1;
  if (parent >= 0)
    fVtx[parent].children.push_back(j);
  return j;
}

int KinFitDecayChain::addTrack(int vertex, const KinFitParticle &track) {
  if (vertex < 0 || vertex >= (int)fVtx.size() || track.isNeutralHit())
    return -1;
  Track t;
  t.vertex = vertex;
  t.charge = track.getCharge();
  const double m2 = track.M2();
  t.mass = m2 > 0 ? std::sqrt(m2) : 0.;
  t.axis = residualAxis(track.Vect().Unit());
  fTracks.push_back(t);
  fCands.push_back(track);
  fVtx[vertex].tracks.push_back((int)fTracks.size() - 1);
  return (int)fTracks.size() - 1;
}

void KinFitDecayChain::setStartVertex(int vertex, const TVector3 &v) {
  if (vertex < 0 || vertex >= (int)fVtx.size())
    return;
  fVtx[vertex].start = v;
  fVtx[vertex].hasStart = true;
}

int KinFitDecayChain::nRows() const {
  int n = 2 * (int)fTracks.size();
  for (const Vertex &v : fVtx)
    n += (v.parent >= 0 ? 2 : 0) + (v.mass > 0 ? 1 : 0);
  return n;
}

void KinFitDecayChain::prepare() {
  const int nT = fTracks.size();
  fY.ResizeTo(5 * nT, 1);
  fV.ResizeTo(5 * nT, 5 * nT);
  fV.Zero();
  for (int k = 0; k < nT; ++k) {
    const KinFitParticle &c = fCands[k];
    fY(5 * k + 0, 0) = 1. / c.P();
    fY(5 * k + 1, 0) = c.Theta();
    fY(5 * k + 2, 0) = c.Phi();
    fY(5 * k + 3, 0) = c.getR();
    fY(5 * k + 4, 0) = c.getZ();
    const TMatrixD &cov = c.getCovariance();
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < 5; ++j)
        fV(5 * k + i, 5 * k + j) = cov(i, j);
  }
  // charges, deepest vertex first (children have larger indices)
  for (int j = (int)fVtx.size() - 1; j >= 0; --j) {
    Vertex &v = fVtx[j];
    v.charge = 0;
    for (int k : v.tracks)
      v.charge += fTracks[k].charge;
    for (int c : v.children)
      v.charge += fVtx[c].charge;
  }
}

KinFitDecayChain::Approach
KinFitDecayChain::trackApproach(const TMatrixD &a, int k, const TVector3 &v,
                                double sStart) const {
  Approach r;
  const int o = 5 * k;
  const KinFitTrajectory t = KinFitTrajectory::fromTrackParameters(
      a(o, 0), a(o + 1, 0), a(o + 2, 0), a(o + 3, 0), a(o + 4, 0),
      fTracks[k].charge, fField.get());
  r.s = t.closestApproach(v, r.pos, r.dir, sStart);
  r.ok = std::isfinite(r.s) && std::isfinite(r.pos.X());
  return r;
}

std::vector<KinFitDecayChain::Approach>
KinFitDecayChain::approaches(const TMatrixD &a, const TMatrixD &xi) const {
  std::vector<Approach> ap(fTracks.size());
  for (size_t k = 0; k < fTracks.size(); ++k)
    ap[k] = trackApproach(a, k, vertexAt(xi, fTracks[k].vertex), kNaN);
  return ap;
}

std::vector<KinFitDecayChain::Mother>
KinFitDecayChain::mothers(const TMatrixD &a, const TMatrixD &xi,
                          const std::vector<Approach> &ap) const {
  std::vector<Mother> m(fVtx.size());
  for (int j = (int)fVtx.size() - 1; j >= 0; --j) {
    const Vertex &v = fVtx[j];
    Mother &mj = m[j];
    mj.ok = true;
    for (int k : v.tracks) {
      const double p = 1. / a(5 * k, 0);
      mj.p += p * ap[k].dir;
      mj.E += std::sqrt(p * p + fTracks[k].mass * fTracks[k].mass);
      mj.ok = mj.ok && ap[k].ok;
    }
    for (int c : v.children) {
      // the child's momentum where its trajectory passes this vertex
      mj.p += m[c].p.Mag() * m[c].toParent.dir;
      mj.E += m[c].E;
      mj.ok = mj.ok && m[c].ok && m[c].toParent.ok;
    }
    if (v.parent >= 0 && mj.p.Mag2() > 0) {
      const KinFitTrajectory t(vertexAt(xi, j), mj.p, v.charge, fField.get());
      Approach &r = mj.toParent;
      r.s = t.closestApproach(vertexAt(xi, v.parent), r.pos, r.dir);
      r.ok = std::isfinite(r.s) && std::isfinite(r.pos.X());
    }
  }
  return m;
}

TMatrixD KinFitDecayChain::assemble(const TMatrixD &a, const TMatrixD &xi,
                                    const std::vector<Approach> &ap,
                                    bool &ok) const {
  TMatrixD f(nRows(), 1);
  ok = true;
  int row = 0;
  for (size_t k = 0; k < fTracks.size(); ++k) {
    double r0 = 0, r1 = 0;
    if (ap[k].ok)
      residuals(ap[k].pos, ap[k].dir, vertexAt(xi, fTracks[k].vertex),
                fTracks[k].axis, r0, r1);
    ok = ok && ap[k].ok;
    f(row++, 0) = r0;
    f(row++, 0) = r1;
  }
  const std::vector<Mother> m = mothers(a, xi, ap);
  for (size_t j = 0; j < fVtx.size(); ++j) {
    const Vertex &v = fVtx[j];
    ok = ok && m[j].ok;
    if (v.parent >= 0) {
      double r0 = 0, r1 = 0;
      const Approach &r = m[j].toParent;
      if (r.ok)
        residuals(r.pos, r.dir, vertexAt(xi, v.parent), v.axis, r0, r1);
      ok = ok && r.ok;
      f(row++, 0) = r0;
      f(row++, 0) = r1;
    }
    if (v.mass > 0)
      f(row++, 0) = m[j].E * m[j].E - m[j].p.Mag2() - v.mass * v.mass;
  }
  return f;
}

TMatrixD KinFitDecayChain::constraints(const TMatrixD &a,
                                       const TMatrixD &xi) const {
  // vertex charges are set by prepare() (also before the first fit)
  KinFitDecayChain tmp(*this);
  tmp.prepare();
  bool ok;
  return tmp.assemble(a, xi, tmp.approaches(a, xi), ok);
}

bool KinFitDecayChain::derivatives(const TMatrixD &a, const TMatrixD &xi,
                                   TMatrixD &D, TMatrixD &E) const {
  KinFitDecayChain tmp(*this);
  tmp.prepare();
  TMatrixD f;
  return tmp.evaluate(a, xi, f, &D, &E);
}

bool KinFitDecayChain::motherLocal(int j, const TVector3 &v,
                                   const TVector3 &P, const TVector3 &vp,
                                   double out[5]) const {
  const KinFitTrajectory t(v, P, fVtx[j].charge, fField.get());
  TVector3 pos, dir;
  const double s = t.closestApproach(vp, pos, dir);
  if (!std::isfinite(s) || !std::isfinite(pos.X()))
    return false;
  residuals(pos, dir, vp, fVtx[j].axis, out[0], out[1]);
  out[2] = dir.X();
  out[3] = dir.Y();
  out[4] = dir.Z();
  return true;
}

bool KinFitDecayChain::evaluateAnalytic(const TMatrixD &a, const TMatrixD &xi,
                                        TMatrixD &f, TMatrixD &D,
                                        TMatrixD &E) const {
  const int ny = a.GetNrows(), nx = xi.GetNrows(), n = ny + nx;
  const int nT = fTracks.size(), nV = fVtx.size();
  const int rows = nRows();
  f.ResizeTo(rows, 1);
  TMatrixD J(rows, n); // d f / d(a, xi)
  // --- tracks: residuals at their vertex, momentum there ---
  std::vector<TVector3> pk(nT);
  std::vector<double> Ek(nT);
  std::vector<TMatrixD> dPk(nT, TMatrixD(3, n));
  std::vector<std::vector<double>> dEk(nT, std::vector<double>(n, 0.));
  for (int k = 0; k < nT; ++k) {
    const int o = 5 * k, vo = ny + 3 * fTracks[k].vertex;
    const TVector3 v = vertexAt(xi, fTracks[k].vertex);
    const KinFitTrajectory t = KinFitTrajectory::fromTrackParameters(
        a(o, 0), a(o + 1, 0), a(o + 2, 0), a(o + 3, 0), a(o + 4, 0),
        fTracks[k].charge, fField.get());
    KinFitTrajectory::Approach ap;
    t.closestApproachJacobian({v.X(), v.Y(), v.Z()}, ap);
    if (!std::isfinite(ap.s) || !std::isfinite(ap.pos[0]))
      return false;
    double res[2], dRes[2][8];
    kinfit::approachResiduals(ap, v, fTracks[k].axis, res, dRes);
    for (int r = 0; r < 2; ++r) {
      f(2 * k + r, 0) = res[r];
      for (int m = 0; m < 5; ++m)
        J(2 * k + r, o + m) = dRes[r][m];
      for (int c = 0; c < 3; ++c)
        J(2 * k + r, vo + c) = dRes[r][5 + c];
    }
    const double p = 1. / a(o, 0), mass = fTracks[k].mass;
    pk[k].SetXYZ(p * ap.dir[0], p * ap.dir[1], p * ap.dir[2]);
    Ek[k] = std::sqrt(p * p + mass * mass);
    for (int i = 0; i < 3; ++i) {
      for (int m = 0; m < 5; ++m)
        dPk[k](i, o + m) = p * ap.dDir[i][m];
      dPk[k](i, o) -= p * p * ap.dir[i]; // dp/d(1/p) = -p^2
      for (int c = 0; c < 3; ++c)
        dPk[k](i, vo + c) = p * ap.dDir[i][5 + c];
    }
    dEk[k][o] = -p * p * p / Ek[k];
  }

  // --- mothers, deepest first ---
  std::vector<TVector3> P(nV);
  std::vector<double> Ev(nV, 0.);
  std::vector<TMatrixD> dP(nV, TMatrixD(3, n));
  std::vector<std::vector<double>> dE(nV, std::vector<double>(n, 0.));
  // per vertex with a parent: local values (r0, r1, dir) and their total
  // derivatives
  std::vector<double> loc(5 * nV, 0.);
  std::vector<TMatrixD> dLoc(nV, TMatrixD(5, n));
  for (int j = nV - 1; j >= 0; --j) {
    const Vertex &vt = fVtx[j];
    for (int k : vt.tracks) {
      P[j] += pk[k];
      Ev[j] += Ek[k];
      dP[j] += dPk[k];
      for (int i = 0; i < n; ++i)
        dE[j][i] += dEk[k][i];
    }
    for (int c : vt.children) {
      const double pc = P[c].Mag();
      const TVector3 u = P[c].Unit();
      const double dir[3] = {loc[5 * c + 2], loc[5 * c + 3], loc[5 * c + 4]};
      for (int i = 0; i < 3; ++i) {
        P[j][i] += pc * dir[i];
        for (int col = 0; col < n; ++col) {
          const double dpc = u.X() * dP[c](0, col) + u.Y() * dP[c](1, col) +
                             u.Z() * dP[c](2, col);
          dP[j](i, col) += dir[i] * dpc + pc * dLoc[c](2 + i, col);
        }
      }
      Ev[j] += Ev[c];
      for (int i = 0; i < n; ++i)
        dE[j][i] += dE[c][i];
    }
    if (vt.parent < 0)
      continue;
    // local derivatives of the mother trajectory w.r.t. (v_j, P_j, v_par)
    const TVector3 v = vertexAt(xi, j), vp = vertexAt(xi, vt.parent);
    if (P[j].Mag2() == 0 || !motherLocal(j, v, P[j], vp, &loc[5 * j]))
      return false;
    double G[5][9];
    const double hP = 1e-6 * P[j].Mag(), hV = 1e-4;
    for (int m = 0; m < 9; ++m) {
      TVector3 v1(v), v2(v), P1(P[j]), P2(P[j]), q1(vp), q2(vp);
      const double h = (m >= 3 && m < 6) ? hP : hV;
      if (m < 3) {
        v1[m] += h;
        v2[m] -= h;
      } else if (m < 6) {
        P1[m - 3] += h;
        P2[m - 3] -= h;
      } else {
        q1[m - 6] += h;
        q2[m - 6] -= h;
      }
      double o1[5], o2[5];
      if (!motherLocal(j, v1, P1, q1, o1) || !motherLocal(j, v2, P2, q2, o2))
        return false;
      for (int r = 0; r < 5; ++r)
        G[r][m] = (o1[r] - o2[r]) / (2 * h);
    }
    for (int r = 0; r < 5; ++r) {
      for (int c = 0; c < 3; ++c) {
        dLoc[j](r, ny + 3 * j + c) += G[r][c];
        dLoc[j](r, ny + 3 * vt.parent + c) += G[r][6 + c];
      }
      for (int col = 0; col < n; ++col)
        dLoc[j](r, col) += G[r][3] * dP[j](0, col) +
                           G[r][4] * dP[j](1, col) + G[r][5] * dP[j](2, col);
    }
  }

  // --- pointing and mass rows (order as assemble()) ---
  int row = 2 * nT;
  for (int j = 0; j < nV; ++j) {
    const Vertex &vt = fVtx[j];
    if (vt.parent >= 0)
      for (int r = 0; r < 2; ++r, ++row) {
        f(row, 0) = loc[5 * j + r];
        for (int col = 0; col < n; ++col)
          J(row, col) = dLoc[j](r, col);
      }
    if (vt.mass > 0) {
      f(row, 0) = Ev[j] * Ev[j] - P[j].Mag2() - vt.mass * vt.mass;
      for (int col = 0; col < n; ++col)
        J(row, col) = 2 * Ev[j] * dE[j][col] -
                      2 * (P[j].X() * dP[j](0, col) +
                           P[j].Y() * dP[j](1, col) + P[j].Z() * dP[j](2, col));
      ++row;
    }
  }
  D.ResizeTo(rows, ny);
  E.ResizeTo(rows, nx);
  D = J.GetSub(0, rows - 1, 0, ny - 1);
  E = J.GetSub(0, rows - 1, ny, n - 1);
  return true;
}

bool KinFitDecayChain::evaluate(const TMatrixD &a, const TMatrixD &xi,
                                TMatrixD &f, TMatrixD *D, TMatrixD *E) const {
  if (!fNumerical && D && E)
    return evaluateAnalytic(a, xi, f, *D, *E);
  const std::vector<Approach> ap = approaches(a, xi);
  bool ok;
  assign(f, assemble(a, xi, ap, ok));
  if (!ok)
    return false;
  const int n = f.GetNrows();
  // Central differences; a parameter of track k changes only its own
  // approach, a vertex coordinate only those of the tracks at that vertex
  // (the mothers are recomputed in assemble()).
  if (D) {
    D->ResizeTo(n, a.GetNrows());
    for (size_t k = 0; k < fTracks.size(); ++k) {
      const TVector3 vk = vertexAt(xi, fTracks[k].vertex);
      for (int j = 0; j < 5; ++j) {
        const int i = 5 * k + j;
        const double s = fV(i, i) > 0 ? std::sqrt(fV(i, i)) : 0.;
        const double h =
            s > 0 ? 1e-3 * s : 1e-7 * std::max(std::abs(a(i, 0)), 1.);
        TMatrixD ap1(a), am1(a);
        ap1(i, 0) += h;
        am1(i, 0) -= h;
        std::vector<Approach> app(ap), apm(ap);
        app[k] = trackApproach(ap1, k, vk, ap[k].s);
        apm[k] = trackApproach(am1, k, vk, ap[k].s);
        bool okp, okm;
        const TMatrixD fp = assemble(ap1, xi, app, okp);
        const TMatrixD fm = assemble(am1, xi, apm, okm);
        if (!okp || !okm)
          return false;
        for (int r = 0; r < n; ++r)
          (*D)(r, i) = (fp(r, 0) - fm(r, 0)) / (2 * h);
      }
    }
  }
  if (E) {
    E->ResizeTo(n, xi.GetNrows());
    const double h = 1e-3; // mm
    for (size_t j = 0; j < fVtx.size(); ++j)
      for (int c = 0; c < 3; ++c) {
        const int i = 3 * j + c;
        TMatrixD xp(xi), xm(xi);
        xp(i, 0) += h;
        xm(i, 0) -= h;
        std::vector<Approach> app(ap), apm(ap);
        for (int k : fVtx[j].tracks) {
          app[k] = trackApproach(a, k, vertexAt(xp, j), ap[k].s);
          apm[k] = trackApproach(a, k, vertexAt(xm, j), ap[k].s);
        }
        bool okp, okm;
        const TMatrixD fp = assemble(a, xp, app, okp);
        const TMatrixD fm = assemble(a, xm, apm, okm);
        if (!okp || !okm)
          return false;
        for (int r = 0; r < n; ++r)
          (*E)(r, i) = (fp(r, 0) - fm(r, 0)) / (2 * h);
      }
  }
  return true;
}

bool KinFitDecayChain::startValues(TMatrixD &xi) const {
  const int nV = fVtx.size();
  xi.ResizeTo(3 * nV, 1);
  xi.Zero();
  for (int j = nV - 1; j >= 0; --j) {
    const Vertex &v = fVtx[j];
    TVector3 est;
    if (v.hasStart) {
      est = v.start;
    } else {
      // the vertex's tracks and its children's mothers (built at their
      // already estimated vertices)
      std::vector<KinFitParticle> parts;
      for (int k : v.tracks)
        parts.push_back(fCands[k]);
      if (!v.children.empty()) {
        const std::vector<Mother> m = mothers(fY, xi, approaches(fY, xi));
        for (int c : v.children) {
          if (!m[c].ok || m[c].p.Mag2() == 0)
            return false;
          double par[5];
          if (!KinFitTrajectory(vertexAt(xi, c), m[c].p, fVtx[c].charge,
                                fField.get())
                   .trackParameters(par[0], par[1], par[2], par[3], par[4]))
            return false;
          TLorentzVector lv;
          const double p = 1. / par[0];
          lv.SetXYZM(p * std::sin(par[1]) * std::cos(par[2]),
                     p * std::sin(par[1]) * std::sin(par[2]),
                     p * std::cos(par[1]), 0.);
          KinFitParticle mp(lv, par[3], par[4]);
          mp.setCharge(fVtx[c].charge);
          parts.push_back(mp);
        }
      }
      if (parts.empty())
        return false;
      bool have = false;
      if (parts.size() >= 2) {
        KinFitVertexFinderField finder(parts, fField.get());
        if (finder.hasEstimate()) {
          est = finder.getVertex();
          have = true;
        }
      }
      if (!have) { // reference point (PCA to the z axis) of the first
        const KinFitParticle &p0 = parts[0];
        est.SetXYZ(-p0.getR() * std::sin(p0.Phi()),
                   p0.getR() * std::cos(p0.Phi()), p0.getZ());
      }
    }
    for (int c = 0; c < 3; ++c)
      xi(3 * j + c, 0) = est[c];
  }
  return true;
}

bool KinFitDecayChain::getStartValues(TMatrixD &a, TMatrixD &xi) const {
  KinFitDecayChain tmp(*this);
  tmp.prepare();
  assign(a, tmp.fY);
  return tmp.startValues(xi);
}

bool KinFitDecayChain::fit() {
  fConverged = false;
  fChi2 = 1e6;
  fProb = 0;
  if (fVtx.empty() || fTracks.empty())
    return false;
  prepare();
  fNdf = nRows() - 3 * (int)fVtx.size();
  if (fNdf < 1) {
    std::cerr << "KinFitDecayChain::fit(): NDF = " << fNdf << std::endl;
    return false;
  }
  TMatrixD xi0;
  if (!startValues(xi0)) {
    if (fVerbose > 0)
      std::cout << "KinFitDecayChain::fit(): no start values" << std::endl;
    return false;
  }
  // residual axes of the mothers from their start momenta (fixed)
  const std::vector<Mother> m = mothers(fY, xi0, approaches(fY, xi0));
  for (size_t j = 0; j < fVtx.size(); ++j)
    if (m[j].p.Mag2() > 0)
      fVtx[j].axis = residualAxis(m[j].p.Unit());
  return fitFrom(xi0);
}

bool KinFitDecayChain::fitFrom(const TMatrixD &xi0) {
  const TMatrixD alpha0(fY), V0(fV);
  TMatrixD alpha(alpha0), xi(xi0);
  TMatrixD d, D, Ex;
  if (!evaluate(alpha, xi, d, &D, &Ex)) {
    if (fVerbose > 0)
      std::cout << "KinFitDecayChain::fit(): constraints not computable at "
                   "the start values"
              << std::endl;
    return false;
  }
  double chi2 = 1e6, prevDelta = 0, damping = 1.;
  int nFlips = 0;
  const int ny = alpha.GetNrows();

  for (int it = 0; it < fNumIterations; ++it) {
    fIteration = it;
    // linearised constraint r = f(alpha) + D (alpha0 - alpha)
    const TMatrixD r = d + D * (alpha0 - alpha);
    const TMatrixD DT(TMatrixD::kTransposed, D);
    const TMatrixD V0DT = V0 * DT;
    const TMatrixD S = D * V0DT;
    TMatrixD SB(S);
    if (!invertSPD(SB)) {
      if (fVerbose > 0)
        std::cout << "KinFitDecayChain::fit(): D V D^T singular" << std::endl;
      return false;
    }
    const TMatrixD ET(TMatrixD::kTransposed, Ex);
    TMatrixD VDD = ET * SB * Ex;
    if (!invertSPD(VDD, kMinVertexCorrDet)) {
      if (fVerbose > 0) {
        std::cout << "KinFitDecayChain::fit(): vertices not determined"
                  << std::endl;
        if (fVerbose > 1) {
          Ex.Print();
          (ET * SB * Ex).Print();
        }
      }
      return false;
    }
    const TMatrixD xiNew = xi - VDD * ET * SB * r;
    const TMatrixD lambda = SB * (r + Ex * (xiNew - xi));
    const TMatrixD alphaNew = alpha0 - V0DT * lambda;

    TMatrixD dNew, DNew, ENew;
    if (!evaluate(alphaNew, xiNew, dNew, nullptr, nullptr))
      return false;
    const TMatrixD lT(TMatrixD::kTransposed, lambda);
    const double chi2New = (lT * S * lambda)(0, 0) + 2. * (lT * dNew)(0, 0);

    double stepNorm = 0;
    for (int i = 0; i < ny; ++i)
      if (V0(i, i) > 0)
        stepNorm += std::pow(alphaNew(i, 0) - alpha(i, 0), 2) / V0(i, i);
    for (int i = 0; i < xi.GetNrows(); ++i)
      stepNorm += std::pow(xiNew(i, 0) - xi(i, 0), 2); // mm^2
    stepNorm = std::sqrt(stepNorm);
    const bool converged = std::abs(chi2New - chi2) < 1e-4 &&
                           (damping == 1. || stepNorm < 1e-3);

    // step damping against oscillation (as KinFitter)
    const double delta = chi2New - chi2;
    if (it > 0 && delta * prevDelta < 0 && std::abs(delta) > 1e-4 &&
        ++nFlips >= 2) {
      damping = std::max(0.5 * damping, 1. / 16.);
      nFlips = 0;
    }
    prevDelta = delta;
    chi2 = chi2New;
    if (converged || damping == 1.) {
      assign(alpha, alphaNew);
      assign(xi, xiNew);
    } else {
      alpha += damping * (alphaNew - alpha);
      xi += damping * (xiNew - xi);
    }
    if (fVerbose > 0)
      std::cout << "KinFitDecayChain: iteration " << it << " chi2 " << chi2
                << " step " << stepNorm << std::endl;
    if (converged) {
      fConverged = true;
      break;
    }
    if (!evaluate(alpha, xi, d, &D, &Ex))
      return false;
  }

  // covariance at the final point
  if (!evaluate(alpha, xi, d, &D, &Ex))
    return false;
  const TMatrixD DT(TMatrixD::kTransposed, D);
  const TMatrixD V0DT = V0 * DT;
  TMatrixD VD = D * V0DT;
  if (!invertSPD(VD))
    return false;
  const TMatrixD DV0(TMatrixD::kTransposed, V0DT);
  assign(fVFit, V0 - V0DT * VD * DV0);
  const TMatrixD ET(TMatrixD::kTransposed, Ex);
  TMatrixD VxFit = ET * VD * Ex;
  if (!invertSPD(VxFit, kMinVertexCorrDet))
    return false;
  const TMatrixD G = V0DT * VD * Ex;
  const TMatrixD GT(TMatrixD::kTransposed, G);
  fVFit += G * VxFit * GT;
  assign(fVx, VxFit);
  assign(fVxy, -1. * (VxFit * GT));
  assign(fYFit, alpha);
  assign(fX, xi);
  fChi2 = chi2;
  fProb = TMath::Prob(chi2, fNdf);

  fPull.assign(ny, -10000.);
  for (int i = 0; i < ny; ++i) {
    const double den = V0(i, i) - fVFit(i, i);
    if (den > 0)
      fPull[i] = (alpha0(i, 0) - alpha(i, 0)) / std::sqrt(den);
  }
  updateTracks();
  return fConverged;
}

void KinFitDecayChain::updateTracks() {
  fFitted = fCands;
  const std::vector<Approach> ap = approaches(fYFit, fX);
  for (size_t k = 0; k < fTracks.size(); ++k) {
    KinFitParticle &c = fFitted[k];
    const int o = 5 * k;
    TMatrixD cov(5, 5);
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < 5; ++j)
        cov(i, j) = fVFit(o + i, o + j);
    const double p = 1. / fYFit(o, 0);
    double theta = fYFit(o + 1, 0), phi = fYFit(o + 2, 0), R = fYFit(o + 3, 0);
    normaliseAngles(theta, phi, R, cov);
    c.SetXYZM(p * std::sin(theta) * std::cos(phi),
              p * std::sin(theta) * std::sin(phi), p * std::cos(theta),
              fTracks[k].mass);
    c.setMomentum(p);
    c.setThetaRad(theta);
    c.setPhiRad(phi);
    c.setR(R);
    c.setZ(fYFit(o + 4, 0));
    c.setCovariance(cov);
    if (ap[k].ok) // four-momentum at the vertex
      c.SetVectM(p * ap[k].dir, fTracks[k].mass);
    const TVector3 v = vertexAt(fX, fTracks[k].vertex);
    c.setVertexX(v.X());
    c.setVertexY(v.Y());
    c.setVertexZ(v.Z());
  }
}

TVector3 KinFitDecayChain::getVertex(int j) const {
  if (j < 0 || 3 * j + 2 >= fX.GetNrows())
    return TVector3(-1000, -1000, -1000);
  return vertexAt(fX, j);
}

TMatrixD KinFitDecayChain::getVertexCovariance(int vi, int vj) const {
  TMatrixD c(3, 3);
  if (vi < 0 || vj < 0 || 3 * std::max(vi, vj) + 2 >= fVx.GetNrows())
    return c;
  for (int a = 0; a < 3; ++a)
    for (int b = 0; b < 3; ++b)
      c(a, b) = fVx(3 * vi + a, 3 * vj + b);
  return c;
}

TMatrixD KinFitDecayChain::getVertexCovariance(int j) const {
  return getVertexCovariance(j, j);
}

TMatrixD KinFitDecayChain::getFullCovariance() const {
  const int ny = fYFit.GetNrows(), nx = fX.GetNrows();
  TMatrixD C(ny + nx, ny + nx);
  if (fVFit.GetNrows() != ny || fVx.GetNrows() != nx)
    return C;
  for (int i = 0; i < ny; ++i)
    for (int j = 0; j < ny; ++j)
      C(i, j) = fVFit(i, j);
  for (int i = 0; i < nx; ++i) {
    for (int j = 0; j < nx; ++j)
      C(ny + i, ny + j) = fVx(i, j);
    for (int j = 0; j < ny; ++j)
      C(ny + i, j) = C(j, ny + i) = fVxy(i, j);
  }
  return C;
}

bool KinFitDecayChain::motherParameters(const TMatrixD &a, const TMatrixD &xi,
                                        int j, double out[5], double &E,
                                        TVector3 &p) const {
  const std::vector<Mother> m = mothers(a, xi, approaches(a, xi));
  if (!m[j].ok || m[j].p.Mag2() == 0)
    return false;
  E = m[j].E;
  p = m[j].p;
  return KinFitTrajectory(vertexAt(xi, j), m[j].p, fVtx[j].charge,
                          fField.get())
      .trackParameters(out[0], out[1], out[2], out[3], out[4]);
}

bool KinFitDecayChain::getMother(int j, KinFitParticle &mother,
                                 double mass) const {
  const int ny = fYFit.GetNrows(), nx = fX.GetNrows();
  if (j < 0 || j >= (int)fVtx.size() || nx != 3 * (int)fVtx.size() ||
      fVx.GetNrows() != nx)
    return false;
  const TMatrixD C = getFullCovariance();
  double eta[5], E;
  TVector3 P;
  if (!motherParameters(fYFit, fX, j, eta, E, P))
    return false;
  TMatrixD J(5, ny + nx);
  for (int i = 0; i < ny + nx; ++i) {
    if (!(C(i, i) > 0))
      continue;
    const double h = 1e-3 * std::sqrt(C(i, i));
    TMatrixD ap(fYFit), am(fYFit), xp(fX), xm(fX);
    if (i < ny) {
      ap(i, 0) += h;
      am(i, 0) -= h;
    } else {
      xp(i - ny, 0) += h;
      xm(i - ny, 0) -= h;
    }
    double ep[5], em[5], dummyE;
    TVector3 dummyP;
    if (!motherParameters(ap, xp, j, ep, dummyE, dummyP) ||
        !motherParameters(am, xm, j, em, dummyE, dummyP))
      return false;
    for (int r = 0; r < 5; ++r) {
      double dd = ep[r] - em[r];
      if (r == 2)
        dd = TVector2::Phi_mpi_pi(dd);
      J(r, i) = dd / (2 * h);
    }
  }
  TMatrixD cov = J * C * TMatrixD(TMatrixD::kTransposed, J);
  for (int a = 0; a < 5; ++a)
    for (int b = 0; b < a; ++b)
      cov(a, b) = cov(b, a) = 0.5 * (cov(a, b) + cov(b, a));
  const double m2 = E * E - P.Mag2();
  const double m = mass >= 0 ? mass : (m2 > 0 ? std::sqrt(m2) : 0.);
  const double p = 1. / eta[0];
  TLorentzVector lv;
  lv.SetXYZM(p * std::sin(eta[1]) * std::cos(eta[2]),
             p * std::sin(eta[1]) * std::sin(eta[2]), p * std::cos(eta[1]), m);
  mother = KinFitParticle(lv, eta[3], eta[4]);
  mother.setCharge(fVtx[j].charge);
  mother.setCovariance(cov);
  const TVector3 v = vertexAt(fX, j);
  mother.setVertexX(v.X());
  mother.setVertexY(v.Y());
  mother.setVertexZ(v.Z());
  return true;
}
