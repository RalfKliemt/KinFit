#!/usr/bin/env python3
"""Exclusive hyperon analysis with KinFit on CBM simulation, without CbmRoot.

Python version of the notebook pKKXi1690m.ipynb, for the channels

  pKL         p p -> p K+ Lambda,               Lambda -> p pi-
  pKKXi1690m  p p -> p K+ K+ Xi(1690)-,  Xi- -> Lambda K-,  Lambda -> p pi-
  pKKXi1690z  p p -> p K+ K0... (not in the data here; see CHANNELS)

Steps per event (as in the notebook, with the field instead of the MC
extrapolation):

 1. Tracks: STS state at the first hit (reader.py), converted to KinFit
    parameters by following the track through the field of the run
    (field.py; field map named in the run's par.root).
 2. Lambda -> p pi-: every (+, -) track pair.
      fitV   mass + common vertex in the field (secondary vertex, 2C)
      fit    mass only (1C), tracks taken at the fitted vertex
    Candidates with a converged vertex fit and chi2(fitV) < --lambda-chi2
    are kept (ntuple nL: all pairs).
 3. Xi(1690)- -> Lambda K- (pKKXi channels; ntuple nXi).
 4. Exclusive combinations without shared tracks (ntuple n), each with
      a primary-vertex fit of the primary tracks in the field,
      4C   four-momentum of beam + target (tracks at their vertices:
           primaries at the fitted primary vertex, Lambda daughters at the
           Lambda vertex; fit without field),
      5C   4C + Lambda mass.
    Best combination per event: smallest 4C chi2 (ntuple nbest).

Units: KinFit in MeV/c and mm; ntuple columns in GeV (as in the notebook).

  python3 analysis.py --field-map-dir $VMCWORKDIR/input --runs 1-20
"""

import argparse
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from kinfit_cbm.field import cbm_field  # noqa: E402
from kinfit_cbm.ntuple import Ntuple  # noqa: E402
from kinfit_cbm.reader import GEV, CbmReader, mass_of  # noqa: E402
from kinfit_cbm.setup import ROOT  # noqa: E402
from kinfit_cbm.timing import TIMER  # noqa: E402

# --------------------------------------------------------------------------
# Particles and channels
# --------------------------------------------------------------------------

PDT = ROOT.TDatabasePDG.Instance()
for name, pdg, q in (("Xi(1690)0", 9113322, 0), ("Xi(1690)-", 9113312, -1)):
    if not PDT.GetParticle(pdg):
        PDT.AddParticle(name, name, 1.690, False, 0.02, 3 * q, "Baryon", pdg)

PROTON, PIM, KP, KM, LAMBDA, XI1690M = 2212, -211, 321, -321, 3122, 9113312

# primaries: PDG codes of the tracks from the production vertex;
# xi: (PDG of the resonance, PDG of its track daughter) or None
CHANNELS = {
    "pKL": {"primaries": [PROTON, KP], "xi": None},
    "pKKXi1690m": {"primaries": [PROTON, KP, KP], "xi": (XI1690M, KM)},
}

TARGET_Z = -440.  # mm (target centre, transport config)


# --------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------

def lv_gev(lv):
    return ROOT.TLorentzVector(lv.Px() / GEV, lv.Py() / GEV, lv.Pz() / GEV,
                               lv.E() / GEV)


def store_lv(ntp, pre, lv):
    """Like toolset.storeLv; lv in MeV, stored in GeV."""
    g = lv_gev(lv)
    ntp.Column(f"{pre}px", g.Px())
    ntp.Column(f"{pre}py", g.Py())
    ntp.Column(f"{pre}pz", g.Pz())
    ntp.Column(f"{pre}e", g.E())
    ntp.Column(f"{pre}p", g.P())
    ntp.Column(f"{pre}tht", g.Theta() * ROOT.TMath.RadToDeg())
    ntp.Column(f"{pre}phi", g.Phi() * ROOT.TMath.RadToDeg())
    ntp.Column(f"{pre}pt", g.Pt())
    ntp.Column(f"{pre}m", g.M())


def store_v3(ntp, pre, v):
    """Vertex in cm (CBM convention), v in mm; None -> defaults."""
    for c, x in zip("xyz", (v.X(), v.Y(), v.Z()) if v else (None,) * 3):
        ntp.Column(f"{pre}{c}", x / 10. if x is not None else -999.)


def store_fit(ntp, pre, fit):
    ntp.Column(f"{pre}conv", fit["conv"])
    ntp.Column(f"{pre}chi2", fit["chi2"])
    ntp.Column(f"{pre}prob", fit["prob"])
    ntp.Column(f"{pre}ndf", fit["ndf"])


def run_fit(label, particles, setup, field=None, start=None, vertex=False,
            region=None):
    """KinFitter on `particles` with constraints added by setup(fitter).
    Returns dict(conv, chi2, prob, ndf, daughters [KinFitParticle],
    vertex [TVector3 or None])."""
    f = ROOT.KinFitter(particles)
    if field is not None:
        f.setField(field)
    if start is not None:
        f.setStartVertex(start)
    if region is not None:
        f.setVertexRegion(*region)
    setup(f)
    ok = False
    t0 = time.perf_counter()
    try:
        ok = f.fit()
    except Exception as e:  # noqa: BLE001  (std::exception from C++)
        print(f"  fit exception: {e}")
    dt = time.perf_counter() - t0
    TIMER.add(f"fit {label}", dt)
    TIMER.add(f"fit {label} ({'converged' if ok else 'failed'})", dt)
    r = {"conv": bool(ok and f.isConverged()), "chi2": f.getChi2(),
         "prob": f.getProb(), "ndf": f.getNDF(), "vertex": None,
         "daughters": [ROOT.KinFitParticle(f.getDaughter(i))
                       for i in range(len(particles))]}
    if vertex and r["conv"]:
        r["vertex"] = ROOT.TVector3(f.getVertex())
    return r


def empty_fit(n):
    return {"conv": False, "chi2": -1., "prob": -1., "ndf": -1,
            "vertex": None, "daughters": [ROOT.KinFitParticle()] * n}


def tlv(p):
    """TLorentzVector of a KinFitParticle (copy)."""
    return ROOT.TLorentzVector(p.Px(), p.Py(), p.Pz(), p.E())


class Leaf:
    """A track with a PID hypothesis."""

    def __init__(self, track, pdg, mc):
        self.track, self.pdg, self.mass = track, pdg, mass_of(pdg)
        self.mc = mc

    def tracks(self):
        return {self.track.index}

    def leaves(self):
        return [self]

    def mc_pdg(self):
        t = self.track.mc
        return self.mc.pdg[t] if self.mc and 0 <= t < len(self.mc) else 0

    def mc_mother(self):
        t = self.track.mc
        return self.mc.mother[t] if self.mc and 0 <= t < len(self.mc) else -2


class Composite:
    def __init__(self, pdg, daughters, **kw):
        self.pdg, self.daughters = pdg, daughters
        self.__dict__.update(kw)

    def tracks(self):
        s = set()
        for d in self.daughters:
            s |= d.tracks()
        return s

    def leaves(self):
        return [lf for d in self.daughters for lf in d.leaves()]


def store_mc_leaf(ntp, pre, leaf):
    mc = leaf.mc
    t = leaf.track.mc
    ntp.Column(f"{pre}itrack", leaf.track.index)
    ntp.Column(f"{pre}q", leaf.track.charge)
    ntp.Column(f"{pre}pdg", leaf.pdg)
    if mc and 0 <= t < len(mc):
        ntp.Column(f"{pre}mcidx", t)
        ntp.Column(f"{pre}mcpid", mc.pdg[t])
        ntp.Column(f"{pre}mcmothid", mc.mother[t])
        ntp.Column(f"{pre}mcmothpid", mc.mother_pdg(t))
        store_lv(ntp, f"{pre}mc", mc.lorentz(t))
        sx, sy, sz = mc.start[t]
        store_v3(ntp, f"{pre}mcv", ROOT.TVector3(sx, sy, sz))
    else:
        for c in ("mcidx", "mcpid", "mcmothid", "mcmothpid"):
            ntp.Column(f"{pre}{c}", -1)
        store_lv(ntp, f"{pre}mc", ROOT.TLorentzVector())
        store_v3(ntp, f"{pre}mcv", None)


def lambda_truth(lam):
    """Both daughters correctly identified and from the same MC Lambda."""
    p, pi = lam.daughters
    if p.mc_pdg() != PROTON or pi.mc_pdg() != PIM:
        return False
    m = p.mc_mother()
    return m >= 0 and m == pi.mc_mother() and p.mc.pdg[m] == LAMBDA


# --------------------------------------------------------------------------
# Analysis
# --------------------------------------------------------------------------

class Analysis:
    def __init__(self, args, field, out):
        self.args = args
        self.field = field
        self.chan = CHANNELS[args.channel]
        T = float(args.energy) * GEV  # beam kinetic energy
        mp = mass_of(PROTON)
        beam = ROOT.TLorentzVector(0, 0, math.sqrt(T * T + 2 * T * mp), T + mp)
        target = ROOT.TLorentzVector(0, 0, 0, mp)
        self.initsys = beam + target
        self.mL = mass_of(LAMBDA)
        self.target = ROOT.TVector3(0., 0., args.target_z)
        # vertex regions [mm]: fits leaving them fail early (wrong pairs)
        z0 = args.target_z
        self.lam_region = (ROOT.TVector3(-1000., -1000., z0 - 200.),
                           ROOT.TVector3(1000., 1000., 1000.))
        self.pv_region = (ROOT.TVector3(-50., -50., z0 - 200.),
                          ROOT.TVector3(50., 50., z0 + 200.))
        self.ntpL = Ntuple("nL", "Lambda0 [p pi-] inclusive", out)
        self.ntpXi = Ntuple("nXi", "Xi1690- [Lambda [p pi-] K-] inclusive",
                            out)
        self.ntp = Ntuple("n", f"{args.channel} exclusive", out)
        self.ntpbest = Ntuple("nbest", f"{args.channel} exclusive, best "
                              "candidate per event", out)
        self.event_times = []  # wall time per event (read + analysis)

    # ---- Lambda -> p pi- -------------------------------------------------
    def lambdas(self, ev, pos, neg):
        out = []
        for tp in pos:
            for tm in neg:
                d0, d1 = Leaf(tp, PROTON, ev.mc), Leaf(tm, PIM, ev.mc)
                k0 = tp.kinfit(d0.mass, self.field)
                k1 = tm.kinfit(d1.mass, self.field)
                if k0 is None or k1 is None:
                    continue
                # mass + common vertex in the field (2C)
                fitV = run_fit("Lambda mass+vtx", [k0, k1],
                               lambda f: f.addMassVtxConstraint(self.mL),
                               self.field, vertex=True,
                               region=self.lam_region)
                v = fitV["vertex"]
                # mass only (1C), tracks at the fitted vertex (or the PCA)
                a0 = tp.kinfit(d0.mass, self.field, v) if v else k0
                a1 = tm.kinfit(d1.mass, self.field, v) if v else k1
                if a0 is None or a1 is None:
                    a0, a1 = k0, k1
                fit = run_fit("Lambda mass", [a0, a1],
                              lambda f: f.addMassConstraint(self.mL))
                lam = Composite(LAMBDA, [d0, d1], vertex=v, fitV=fitV,
                                fit=fit, at=(a0, a1), pca=(k0, k1))
                self.store_lambda(self.ntpL, "", lam)
                self.ntpL.DumpData()
                if fitV["conv"] and 0 <= fitV["chi2"] < self.args.lambda_chi2:
                    out.append(lam)
        return out

    def store_lambda(self, ntp, pre, lam):
        k0, k1 = lam.pca
        a0, a1 = lam.at
        store_lv(ntp, f"{pre}", tlv(k0) + tlv(k1))        # tracks at PCA
        store_lv(ntp, f"{pre}d0", tlv(k0))
        store_lv(ntp, f"{pre}d1", tlv(k1))
        store_lv(ntp, f"{pre}vtx", tlv(a0) + tlv(a1))     # at fitted vertex
        store_fit(ntp, f"{pre}fit", lam.fit)
        f0, f1 = lam.fit["daughters"]
        store_lv(ntp, f"{pre}fit", tlv(f0) + tlv(f1))
        store_lv(ntp, f"{pre}d0fit", tlv(f0))
        store_lv(ntp, f"{pre}d1fit", tlv(f1))
        store_fit(ntp, f"{pre}fitV", lam.fitV)
        g0, g1 = lam.fitV["daughters"]
        store_lv(ntp, f"{pre}fitV", tlv(g0) + tlv(g1))
        store_lv(ntp, f"{pre}d0fitV", tlv(g0))
        store_lv(ntp, f"{pre}d1fitV", tlv(g1))
        store_v3(ntp, f"{pre}fitVv", lam.vertex)
        for i, d in enumerate(lam.daughters):
            store_mc_leaf(ntp, f"{pre}d{i}", d)
        ntp.Column(f"{pre}mctruth", lambda_truth(lam))

    # ---- exclusive -------------------------------------------------------
    def combinations(self, ev, by_pid, lambdas):
        """All exclusive combinations: primaries (one track each, identical
        PIDs in increasing track order) + Lambda (or Xi)."""
        prims = self.chan["primaries"]
        xi = self.chan["xi"]
        heads = []
        if xi:
            for lam in lambdas:
                for t in by_pid[xi[1]]:
                    if t.index in lam.tracks():
                        continue
                    heads.append(Composite(xi[0], [lam, Leaf(t, xi[1], ev.mc)]))
        else:
            heads = lambdas

        def rec(i, used, chosen):
            if i == len(prims):
                yield list(chosen)
                return
            for t in by_pid[prims[i]]:
                if t.index in used:
                    continue
                # identical PIDs: one ordering only
                if i > 0 and prims[i - 1] == prims[i] and \
                        t.index <= chosen[-1].track.index:
                    continue
                chosen.append(Leaf(t, prims[i], ev.mc))
                yield from rec(i + 1, used | {t.index}, chosen)
                chosen.pop()

        for head in heads:
            for prim in rec(0, set(head.tracks()), []):
                yield head, prim

    def exclusive(self, ev, by_pid, lambdas):
        best, best_row = None, None
        for head, prim in self.combinations(ev, by_pid, lambdas):
            lam = head if head.pdg == LAMBDA else head.daughters[0]
            km = None if head.pdg == LAMBDA else head.daughters[1]
            prim_leaves = prim + ([km] if km else [])
            # primary vertex: common vertex of the primary tracks in the field
            kp = [lf.track.kinfit(lf.mass, self.field) for lf in prim_leaves]
            if any(k is None for k in kp):
                continue
            pv_fit = run_fit("primary vertex", kp, lambda f: f.addCommonVertexConstraint(),
                             self.field, self.target, vertex=True,
                             region=self.pv_region)
            pv = pv_fit["vertex"] if pv_fit["conv"] else self.target
            # tracks at their vertices, fit without field
            ins = [lam.at[0], lam.at[1]]
            ins += [lf.track.kinfit(lf.mass, self.field, pv)
                    for lf in prim_leaves]
            if any(k is None for k in ins):
                continue
            # order as in the notebook: Lambda daughters, (K-), primaries
            order = ins[:2] + (ins[-1:] if km else []) + \
                (ins[2:-1] if km else ins[2:])
            fit4 = run_fit("4C", order, lambda f: f.add4Constraint(self.initsys))

            def setup5(f):
                f.add4Constraint(self.initsys)
                f.setUseCandInFit(0)
                f.setUseCandInFit(1)
                f.addMassConstraint(self.mL)
            fit5 = run_fit("5C", order, setup5)

            self.store_exclusive(self.ntp, head, prim, lam, km, pv_fit, pv,
                                 order, fit4, fit5)
            row = dict(self.ntp._row)
            self.ntp.DumpData()
            score = fit4["chi2"] if fit4["conv"] and fit4["chi2"] >= 0 \
                else float("inf")
            if best is None or score < best:
                best, best_row = score, row
        if best_row is not None:
            self.ntpbest._row = best_row
            self.ntpbest.DumpData()

    def store_exclusive(self, ntp, head, prim, lam, km, pv_fit, pv, order,
                        fit4, fit5):
        """Columns like the notebook: system '', d0..d(n-1) primaries,
        last daughter the Lambda (pKL) or Xi (d0 Lambda, d1 K-)."""
        nprim = len(prim)
        reco = {}  # node prefix -> TLorentzVector (tracks at their vertex)
        n_l = 2
        lam_lv = tlv(order[0]) + tlv(order[1])
        hp = f"d{nprim}"
        if km:
            reco[f"{hp}d0d0"], reco[f"{hp}d0d1"] = tlv(order[0]), tlv(order[1])
            reco[f"{hp}d0"] = lam_lv
            reco[f"{hp}d1"] = tlv(order[2])
            reco[hp] = lam_lv + tlv(order[2])
            n_l = 3
        else:
            reco[f"{hp}d0"], reco[f"{hp}d1"] = tlv(order[0]), tlv(order[1])
            reco[hp] = lam_lv
        for i in range(nprim):
            reco[f"d{i}"] = tlv(order[n_l + i])
        tot = ROOT.TLorentzVector()
        for i in range(nprim):
            tot += reco[f"d{i}"]
        tot += reco[hp]
        reco[""] = tot

        def node_lvs(daus):
            lvs = {}
            if km:
                lvs[f"{hp}d0d0"], lvs[f"{hp}d0d1"] = tlv(daus[0]), tlv(daus[1])
                lvs[f"{hp}d0"] = lvs[f"{hp}d0d0"] + lvs[f"{hp}d0d1"]
                lvs[f"{hp}d1"] = tlv(daus[2])
                lvs[hp] = lvs[f"{hp}d0"] + lvs[f"{hp}d1"]
            else:
                lvs[f"{hp}d0"], lvs[f"{hp}d1"] = tlv(daus[0]), tlv(daus[1])
                lvs[hp] = lvs[f"{hp}d0"] + lvs[f"{hp}d1"]
            s = lvs[hp]
            for i in range(nprim):
                lvs[f"d{i}"] = tlv(daus[n_l + i])
                s = s + lvs[f"d{i}"]
            lvs[""] = s
            return lvs

        for k, lv in reco.items():
            store_lv(ntp, k, lv)
        store_lv(ntp, "pp", self.initsys)
        for tag, fit in (("4", fit4), ("5", fit5)):
            store_fit(ntp, f"fit{tag}C", fit)
            for k, lv in node_lvs(fit["daughters"]).items():
                store_lv(ntp, f"fit{tag}c{k}", lv)
        # vertices
        store_fit(ntp, "pvfit", pv_fit)
        store_v3(ntp, "pv", pv)
        store_v3(ntp, "lamv", lam.vertex)
        store_fit(ntp, "lamfitV", lam.fitV)
        # MC
        leaves = prim + [lam.daughters[0], lam.daughters[1]] + \
            ([km] if km else [])
        prefixes = [f"d{i}" for i in range(nprim)] + \
            ([f"{hp}d0d0", f"{hp}d0d1", f"{hp}d1"] if km else
             [f"{hp}d0", f"{hp}d1"])
        for pre, lf in zip(prefixes, leaves):
            store_mc_leaf(ntp, pre, lf)
        prim_ok = all(lf.mc_pdg() == lf.pdg and lf.mc_mother() == 0
                      for lf in prim + ([km] if km else []))
        ntp.Column("mclamtruth", lambda_truth(lam))
        ntp.Column("mctruth", prim_ok and lambda_truth(lam))

    # ---- event -----------------------------------------------------------
    def event(self, ev):
        tracks = ev.tracks
        nfinal = len(self.chan["primaries"]) + 2 + (1 if self.chan["xi"] else 0)
        if len(tracks) < nfinal:
            return
        pos = [t for t in tracks if t.charge > 0]
        neg = [t for t in tracks if t.charge < 0]
        with TIMER("stage: Lambda candidates"):
            lambdas = self.lambdas(ev, pos, neg)
        if not lambdas:
            return
        by_pid = {PROTON: pos, KP: pos, KM: neg}
        if self.chan["xi"]:
            for lam in lambdas:
                for t in neg:
                    if t.index in lam.tracks():
                        continue
                    kmLeaf = Leaf(t, KM, ev.mc)
                    km = t.kinfit(kmLeaf.mass, self.field)
                    if km is None:
                        continue
                    lv = tlv(lam.fit["daughters"][0]) + \
                        tlv(lam.fit["daughters"][1])
                    xi = lv + tlv(km)
                    store_lv(self.ntpXi, "fit", xi)
                    store_lv(self.ntpXi, "fitd0", lv)
                    store_lv(self.ntpXi, "fitd1", tlv(km))
                    store_lv(self.ntpXi, "", tlv(lam.at[0]) + tlv(lam.at[1]) +
                             tlv(km))
                    store_lv(self.ntpXi, "d0", tlv(lam.at[0]) + tlv(lam.at[1]))
                    store_mc_leaf(self.ntpXi, "d1", kmLeaf)
                    self.ntpXi.Column("mclamtruth", lambda_truth(lam))
                    self.ntpXi.DumpData()
        with TIMER("stage: exclusive"):
            self.exclusive(ev, by_pid, lambdas)


def parse_runs(s):
    runs = []
    for part in s.split(","):
        if "-" in part:
            a, b = part.split("-")
            runs += list(range(int(a), int(b) + 1))
        elif part:
            runs.append(int(part))
    return runs


def main():
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datadir", default=os.path.join(HERE, "data"))
    ap.add_argument("--channel", default="pKL", choices=sorted(CHANNELS))
    ap.add_argument("--energy", default="10.0",
                    help="beam kinetic energy [GeV], = data subdirectory")
    ap.add_argument("--runs", default="1", help="e.g. 1-20 or 1,3,5")
    ap.add_argument("--events", type=int, default=-1,
                    help="max. events in total (-1: all)")
    ap.add_argument("--first", type=int, default=0,
                    help="first event (entry in the chain)")
    ap.add_argument("--slow", type=float, default=0,
                    help="report events that take longer than this [s]")
    ap.add_argument("--field-map-dir", default=None,
                    help="directory with the CBM field map file "
                    "(default: $KINFIT_FIELD_MAP_DIR, $VMCWORKDIR/input, "
                    "data/fieldmaps)")
    ap.add_argument("--field-scale", type=float, default=None,
                    help="override the scale factor from the parameters")
    ap.add_argument("--no-field", action="store_true",
                    help="B = 0 (straight tracks), for comparison")
    ap.add_argument("--lambda-chi2", type=float, default=26.5,
                    help="max. chi2 of the Lambda mass+vertex fit (2 ndf)")
    ap.add_argument("--target-z", type=float, default=TARGET_Z,
                    help="target centre z [mm] (primary-vertex start value)")
    ap.add_argument("--out", default=None,
                    help="output file (default ntp-<channel>-<energy>.root)")
    args = ap.parse_args()

    reader = CbmReader(args.datadir, args.channel, args.energy,
                       parse_runs(args.runs), max_events=args.events,
                       reference_z=args.target_z)
    if args.no_field:
        field = ROOT.KinFitFieldUniform()
        print("[field] B = 0")
    else:
        field, _ = cbm_field(reader.par_file(), args.field_map_dir,
                             args.field_scale)

    out_name = args.out or f"ntp-{args.channel}-{args.energy}.root"
    out = ROOT.TFile(out_name, "RECREATE", "", 101)
    ana = Analysis(args, field, out)
    n = reader.entries()
    print(f"{args.channel} {args.energy} GeV: runs {reader.runs}, {n} events, "
          f"sqrt(s) = {ana.initsys.M() / GEV:.4f} GeV, "
          f"p_beam = {ana.initsys.P() / GEV:.4f} GeV/c")
    t0 = time.time()
    for i in range(args.first, n):
        if i % 200 == 0:
            el = time.time() - t0
            print(f"  event {i}/{n}  ({el:.0f} s, nL {ana.ntpL.entries()}, "
                  f"n {ana.ntp.entries()}, nbest {ana.ntpbest.entries()})",
                  flush=True)
        te = time.perf_counter()
        ev = reader.read(i)
        with TIMER("event"):
            ana.event(ev)
        dt = time.perf_counter() - te
        ana.event_times.append(dt)
        if args.slow > 0 and dt > args.slow:
            print(f"  slow event {i}: {dt:.1f} s", flush=True)
    wall = time.time() - t0
    nproc = n - args.first
    for t in (ana.ntpL, ana.ntpXi, ana.ntp, ana.ntpbest):
        t.Write(out)
    TIMER.write(out, nproc, wall)
    out.Close()
    print(f"done: {nproc} events in {wall:.0f} s -> {out_name}; "
          f"{reader.n_bad_cov} tracks with a corrupt covariance skipped")
    TIMER.report(nproc, wall)
    et = sorted(ana.event_times)
    if et:
        q = lambda f: 1e3 * et[min(int(f * len(et)), len(et) - 1)]  # noqa
        print(f"  time per event [ms]: median {q(0.5):.2f}, 90% {q(0.9):.2f}, "
              f"99% {q(0.99):.1f}, max {1e3 * et[-1]:.0f}")


if __name__ == "__main__":
    main()
