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
 * KinFitDecayChain.h
 *
 * Global fit of a decay tree with several vertices, e.g.
 *
 *   PV:  Xi-  + charged primaries
 *   Xi- -> Lambda pi-
 *   Lambda -> p pi-
 *
 * or two V0s from one primary vertex. All vertices are fitted at once with
 * the measured tracks (Lagrange multipliers, as KinFitter):
 *
 *  - every track passes through its vertex (2 equations; its trajectory in
 *    the field, closest approach as in KinFitter's common vertex);
 *  - the decaying particle of a vertex with a parent vertex (momentum = sum
 *    of its daughters' momenta at the vertex, charge = sum of charges) has
 *    a trajectory through its decay vertex that passes through the parent
 *    vertex (2 equations: a line for a neutral, a helix in the field for a
 *    charged mother);
 *  - optional mass constraint per vertex: invariant mass of the daughters
 *    (tracks and decaying children, E = sum of daughter energies) = m.
 *
 * Unknowns: 3 coordinates per vertex. Measured: (1/p, theta, phi, R, Z) of
 * every track, as in KinFitter. Neutral hits are not supported.
 *
 * Usage (Xi- chain):
 *
 *   KinFitDecayChain c;
 *   c.setField(field);
 *   const int pv = c.addVertex();
 *   const int xi = c.addVertex(pv, mXi);      // produced at pv, m(Xi)
 *   const int la = c.addVertex(xi, mLambda);  // produced at xi
 *   c.addTrack(pv, prim1); c.addTrack(pv, prim2);
 *   c.addTrack(xi, piXi);
 *   c.addTrack(la, proton); c.addTrack(la, piLambda);
 *   c.fit();
 *   c.getVertex(la); c.getMother(xi, xiTrack); ...
 *
 * Vertices are added parent first (the parent index must exist), so the
 * tree has no cycles. Derivatives: central differences of the constraint
 * functions, re-evaluating only the tracks a parameter belongs to.
 *
 * Units: MeV/c, MeV/c^2, mm, rad, T.
 */

#pragma once

#include "KinFitField.h"
#include "KinFitParticle.h"

#include <TMatrixD.h>
#include <TObject.h>
#include <TVector3.h>

#include <memory>
#include <vector>

class KinFitDecayChain : public TObject {
public:
  KinFitDecayChain() = default;
  ~KinFitDecayChain() override = default;

  /** @brief Magnetic field for the track model (copied). Default: B = 0. */
  void setField(const KinFitField &field) { fField.reset(field.clone()); }

  /** @brief Add a vertex.
   * @param parent vertex where the decaying particle of this vertex was
   *        produced (-1: none, e.g. the primary vertex). Must exist.
   * @param mass > 0: constrain the invariant mass of this vertex's
   *        daughters to it
   * @return vertex index, -1 if the parent does not exist */
  int addVertex(int parent = -1, double mass = -1.);

  /** @brief Track (1/p, theta, phi, R, Z with 5x5 covariance and charge;
   * charge 0 = straight line) from vertex `vertex`.
   * @return track index, -1 for a bad vertex index or a neutral hit */
  int addTrack(int vertex, const KinFitParticle &track);

  /** @brief Start value of a vertex instead of the estimate. */
  void setStartVertex(int vertex, const TVector3 &v);

  /** @brief Derivatives of the constraints. Analytic (default): track
   * rows from KinFitTrajectory::closestApproachJacobian (closed form for
   * uniform fields; Runge-Kutta differences at fixed step count for maps,
   * as in KinFitter), mother rows by the chain rule through the daughters'
   * momenta, with the derivatives of each mother trajectory w.r.t. its own
   * state (decay vertex, momentum, parent vertex: 9 inputs) by central
   * differences. setNumericalDerivatives(true): central differences of
   * the whole constraint vector for every measured parameter and vertex
   * coordinate instead (slower, same results; for cross-checks). */
  void setNumericalDerivatives(bool val = true) { fNumerical = val; }
  bool getNumericalDerivatives() const { return fNumerical; }

  void setNumberOfIterations(int n) { fNumIterations = n; }
  void setVerbosity(int v) { fVerbose = v; }

  /** @brief Fit all vertices at once.
   * Start values (unless set): vertices from the deepest one up, each from
   * KinFitVertexFinderField with its tracks and the decaying particles of
   * its children (built at their start vertices).
   * @return true if converged */
  bool fit();

  double getChi2() const { return fChi2; }
  double getProb() const { return fProb; }
  int getNDF() const { return fNdf; }
  int getIteration() const { return fIteration; }
  bool isConverged() const { return fConverged; }

  int getNumberOfVertices() const { return (int)fVtx.size(); }
  int getNumberOfTracks() const { return (int)fTracks.size(); }

  /** @brief Fitted vertex [mm] and its 3x3 covariance. */
  TVector3 getVertex(int vertex) const;
  TMatrixD getVertexCovariance(int vertex) const;
  /** @brief 3x3 covariance between two fitted vertices (cov(v_i, v_j)). */
  TMatrixD getVertexCovariance(int vi, int vj) const;

  /** @brief Fitted track k: parameters at its reference point with the
   * 5x5 fitted covariance, four-momentum at its vertex, vertex set. */
  const KinFitParticle &getTrack(int k) const { return fFitted.at(k); }

  /** @brief Pull of measured parameter i (5 per track, order of addTrack;
   * -10000 if undefined). */
  double getPull(int i) const {
    return (i >= 0 && i < (int)fPull.size()) ? fPull[i] : -10000.;
  }

  /** @brief Decaying particle of `vertex` as a track: momentum = sum of
   * its daughters at the vertex, parameters (1/p, theta, phi, R, Z) of its
   * trajectory through the vertex at the PCA to the z axis (as
   * KinFitter::getVertexMother), 5x5 covariance from the full fitted
   * covariance. Its vertex is set to the fitted decay vertex.
   * @param mass mass hypothesis; < 0: invariant mass of the daughters */
  bool getMother(int vertex, KinFitParticle &mother, double mass = -1.) const;

  /** @brief Full fitted covariance of the track parameters (5 per track)
   * and of the vertex coordinates after them (3 per vertex). */
  TMatrixD getFullCovariance() const;

  /** @brief Constraint values at (measured parameters a, vertices xi) and
   * their derivatives, for tests (a: 5 per track; xi: 3 per vertex). */
  TMatrixD constraints(const TMatrixD &a, const TMatrixD &xi) const;
  /** @brief Derivatives of constraints() w.r.t. a (D) and xi (E) as used
   * by the fit (see setNumericalDerivatives). */
  bool derivatives(const TMatrixD &a, const TMatrixD &xi, TMatrixD &D,
                   TMatrixD &E) const;
  /** @brief Measured parameters and start values of the vertices. */
  bool getStartValues(TMatrixD &a, TMatrixD &xi) const;

private:
  struct Vertex {
    int parent = -1;
    double mass = -1.;
    bool hasStart = false;
    TVector3 start;
    std::vector<int> tracks, children;
    double charge = 0;
    TVector3 axis{0, 0, 1}; //! residual axis of the mother line (fixed)
  };
  struct Track {
    int vertex = -1;
    double charge = 0, mass = 0;
    TVector3 axis; // residual axis (fixed)
  };
  /** Closest approach of a trajectory to a point. */
  struct Approach {
    bool ok = false;
    double s = 0;
    TVector3 pos, dir;
  };
  /** Decaying particle of a vertex: momentum and energy at its decay
   * vertex, and the closest approach of its trajectory to the parent
   * vertex (pointing residuals, momentum there). */
  struct Mother {
    bool ok = false;
    TVector3 p;
    double E = 0;
    Approach toParent;
  };

  std::shared_ptr<const KinFitField> fField; //!
  std::vector<Vertex> fVtx;  //! (not stored: a fit setup, not data)
  std::vector<Track> fTracks; //!
  std::vector<KinFitParticle> fCands, fFitted;
  int fNumIterations = 30;
  int fVerbose = 0;
  bool fNumerical = false; // default: analytic derivatives

  TMatrixD fY, fV;          // measured parameters and covariance
  TMatrixD fYFit, fX;       //! fitted parameters and vertices
  TMatrixD fVFit, fVx, fVxy; //! fitted covariances (fVxy = cov(x, y))
  std::vector<double> fPull;
  double fChi2 = 1e6, fProb = 0;
  int fNdf = 0, fIteration = 0;
  bool fConverged = false;

  int nRows() const;
  /** Closest approach of track k (parameters at a) to vertex point v,
   * Newton search from sStart (NaN: straight-line estimate). */
  Approach trackApproach(const TMatrixD &a, int k, const TVector3 &v,
                         double sStart) const;
  /** All tracks' approaches to their vertices. */
  std::vector<Approach> approaches(const TMatrixD &a,
                                   const TMatrixD &xi) const;
  /** Mothers of all vertices (deepest first) from the track approaches. */
  std::vector<Mother> mothers(const TMatrixD &a, const TMatrixD &xi,
                              const std::vector<Approach> &ap) const;
  /** Trajectory parameters (1/p, theta, phi, R, Z) of the mother of
   * `vertex` at (a, xi); also its four-momentum sum. */
  bool motherParameters(const TMatrixD &a, const TMatrixD &xi, int vertex,
                        double out[5], double &E, TVector3 &p) const;
  static TVector3 vertexAt(const TMatrixD &xi, int j) {
    return TVector3(xi(3 * j, 0), xi(3 * j + 1, 0), xi(3 * j + 2, 0));
  }
  /** Fill charges of the vertices, residual axes, y and V. */
  void prepare();
  bool fitFrom(const TMatrixD &xi0);
  /** Constraint vector from precomputed approaches. */
  TMatrixD assemble(const TMatrixD &a, const TMatrixD &xi,
                    const std::vector<Approach> &ap, bool &ok) const;
  /** Constraints and their derivatives w.r.t. a (D) and xi (E). */
  bool evaluate(const TMatrixD &a, const TMatrixD &xi, TMatrixD &f,
                TMatrixD *D, TMatrixD *E) const;
  /** evaluate() with analytic derivatives (see setNumericalDerivatives). */
  bool evaluateAnalytic(const TMatrixD &a, const TMatrixD &xi, TMatrixD &f,
                        TMatrixD &D, TMatrixD &E) const;
  /** Mother trajectory of vertex j through v with momentum P, closest
   * approach to the parent point vp: residuals (2) and direction there (3). */
  bool motherLocal(int j, const TVector3 &v, const TVector3 &P,
                   const TVector3 &vp, double out[5]) const;
  bool startValues(TMatrixD &xi) const;
  void updateTracks();

  ClassDefOverride(KinFitDecayChain, 1)
};
