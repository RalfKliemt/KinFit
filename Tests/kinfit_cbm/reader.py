"""Event loop over CBM reco (+ transport) files without CbmRoot.

Branches are read with TTreeFormula, which works on the emulated CBM
classes. Track model: the STS track parameters at the first hit
(CbmStsTrack::fParamFirst, a FairTrackParam: x, y, tx, ty, q/p at z), as
KinFitTrackStateZ in KinFit units (mm, MeV/c). GlobalTrack parameters are
not filled in these files; the global track is used for the STS / TOF
indices.

Data layout: <datadir>/<channel>/<energy>/{reco,tra,raw}/<run>/<run>.*.root
"""

import math
import os

from .setup import ROOT, load_kinfit
from .timing import TIMER

CM = 10.     # cm -> mm
GEV = 1000.  # GeV -> MeV

# FairTrackParam::fCovMatrix[15]: upper triangle of (x, y, tx, ty, q/p),
# row by row.
_TRI = [(i, j) for i in range(5) for j in range(i, 5)]
# unit conversion of (x, y, tx, ty, q/p): cm -> mm, 1/GeV -> 1/MeV
_UNIT = (CM, CM, 1., 1., 1. / GEV)


class Track:
    """One reconstructed (global) track."""
    __slots__ = ("index", "sts", "state", "charge", "p", "chi2", "ndf",
                 "nhits", "mc", "tof_hit", "tof_time", "tof_length",
                 "_kin")

    def __init__(self):
        self._kin = {}

    def kinfit(self, mass, field, at=None):
        """KinFitParticle for a mass hypothesis: at the PCA to the z axis
        (at=None) or the tangent line at the closest approach to point `at`
        (TVector3, mm). The transport is cached per (field, at): the mass
        only enters the energy. None if the conversion fails."""
        key = (id(field), None if at is None else
               (round(at.X(), 6), round(at.Y(), 6), round(at.Z(), 6)))
        if key not in self._kin:
            kp = ROOT.KinFitParticle()
            with TIMER("track -> KinFit (PCA)" if at is None else
                       "track -> KinFit (at vertex)"):
                ok = (self.state.toParticle(kp, 0., field) if at is None else
                      self.state.toParticleAt(kp, 0., field, at))
            self._kin[key] = kp if ok else None
        base = self._kin[key]
        if base is None:
            return None
        lv = ROOT.TLorentzVector()
        lv.SetVectM(base.Vect(), mass)
        kp = ROOT.KinFitParticle(lv, base.getR(), base.getZ())
        kp.setCharge(base.getCharge())
        kp.setCovariance(base.getCovariance())
        kp.setTrackId(self.index)
        return kp


class McTracks:
    """MC tracks of one event (mm, MeV/c)."""

    def __init__(self, pdg, mother, p, start):
        self.pdg, self.mother, self.p, self.start = pdg, mother, p, start

    def __len__(self):
        return len(self.pdg)

    def lorentz(self, i):
        lv = ROOT.TLorentzVector()
        px, py, pz = self.p[i]
        pdg = ROOT.TDatabasePDG.Instance().GetParticle(self.pdg[i])
        m = pdg.Mass() * GEV if pdg else 0.
        lv.SetXYZM(px, py, pz, m)
        return lv

    def mother_pdg(self, i):
        m = self.mother[i] if 0 <= i < len(self.mother) else -1
        return self.pdg[m] if 0 <= m < len(self.pdg) else 0


class Event:
    def __init__(self, entry):
        self.entry = entry
        self.tracks = []
        self.pv = None        # reconstructed primary vertex, TVector3 [mm]
        self.pv_ntracks = 0
        self.mc = None        # McTracks or None


class CbmReader:
    """Iterate over events of one or more runs.

    reader = CbmReader("data", "pKL", "10.0", runs=range(1, 21))
    for ev in reader: ...
    """

    def __init__(self, datadir, channel, energy, runs=(1,), with_mc=True,
                 max_events=-1, reference_z=-440.):
        """reference_z [mm]: tracks are parametrised at their PCA to the z
        axis nearest to this plane (the target; low-pT tracks can pass the
        axis twice in the dipole field). None: nearest to the first hit."""
        load_kinfit()
        base = os.path.join(datadir, channel, energy)
        self.reco = ROOT.TChain("cbmsim")
        self.tra = ROOT.TChain("cbmsim")
        self.runs = []
        for r in runs:
            rf = os.path.join(base, "reco", str(r), f"{r}.reco.root")
            tf = os.path.join(base, "tra", str(r), f"{r}.tra.root")
            if not os.path.exists(rf):
                continue
            self.reco.Add(rf)
            self.tra.Add(tf)
            self.runs.append(r)
        if not self.runs:
            raise FileNotFoundError(f"no reco files under {base}/reco")
        self.base = base
        self.with_mc = with_mc
        if with_mc:
            self.reco.AddFriend(self.tra, "mc")
        self.max_events = max_events
        self.reference_z = reference_z
        self.n_bad_cov = 0
        self._f = {}
        names = {
            "gsts": "GlobalTrack.fStsTrack", "gtof": "GlobalTrack.fTofHit",
            "glen": "GlobalTrack.fLength",
            "x": "StsTrack.fParamFirst.fX", "y": "StsTrack.fParamFirst.fY",
            "z": "StsTrack.fParamFirst.fZ", "tx": "StsTrack.fParamFirst.fTx",
            "ty": "StsTrack.fParamFirst.fTy",
            "qp": "StsTrack.fParamFirst.fQp",
            "cov": "StsTrack.fParamFirst.fCovMatrix",
            "chi2": "StsTrack.fChiSq", "ndf": "StsTrack.fNDF",
            "nsts": "StsTrack.fHitIndex@.size()",
            "nmvd": "StsTrack.fMvdHitIndex@.size()",
            "tofT": "TofHit.fTime",
            "pvx": "PrimaryVertex.fX", "pvy": "PrimaryVertex.fY",
            "pvz": "PrimaryVertex.fZ", "pvn": "PrimaryVertex.fNTracks",
        }
        if with_mc:
            names.update({
                "mi": "StsTrackMatch.fMatchedIndex",
                "nl": "StsTrackMatch.fLinks@.size()",
                "li": "StsTrackMatch.fLinks.fIndex",
                "mpdg": "mc.MCTrack.fPdgCode", "mmoth": "mc.MCTrack.fMotherId",
                "mpx": "mc.MCTrack.fPx", "mpy": "mc.MCTrack.fPy",
                "mpz": "mc.MCTrack.fPz", "mx": "mc.MCTrack.fStartX",
                "my": "mc.MCTrack.fStartY", "mz": "mc.MCTrack.fStartZ",
            })
        for k, e in names.items():
            f = ROOT.TTreeFormula(k, e, self.reco)
            if not f.GetNdim():
                raise RuntimeError(f"cannot read '{e}' from the reco files")
            f.SetQuickLoad(True)
            self._f[k] = f
        self.reco.SetNotify(_FormulaNotify(list(self._f.values())))

    def par_file(self, run=None):
        r = self.runs[0] if run is None else run
        return os.path.join(self.base, "tra", str(r), f"{r}.par.root")

    def entries(self):
        n = self.reco.GetEntries()
        return n if self.max_events < 0 else min(n, self.max_events)

    def _vals(self, key):
        f = self._f[key]
        n = f.GetNdata()
        return [f.EvalInstance(i) for i in range(n)]

    def read(self, entry):
        with TIMER("read event"):
            return self._read(entry)

    def _read(self, entry):
        self.reco.LoadTree(entry)
        self.reco.GetEntry(entry)
        ev = Event(entry)
        v = {k: self._vals(k) for k in self._f}
        if v["pvz"]:
            ev.pv = ROOT.TVector3(CM * v["pvx"][0], CM * v["pvy"][0],
                                  CM * v["pvz"][0])
            ev.pv_ntracks = int(v["pvn"][0])
        if self.with_mc:
            mc = McTracks(
                [int(x) for x in v["mpdg"]], [int(x) for x in v["mmoth"]],
                [(GEV * a, GEV * b, GEV * c)
                 for a, b, c in zip(v["mpx"], v["mpy"], v["mpz"])],
                [(CM * a, CM * b, CM * c)
                 for a, b, c in zip(v["mx"], v["my"], v["mz"])])
            ev.mc = mc
            # matched MC index per STS track: links are concatenated
            stsMc, off = [], 0
            for its, nl in enumerate(v["nl"]):
                nl = int(nl)
                mi = int(v["mi"][its])
                stsMc.append(int(v["li"][off + mi]) if 0 <= mi < nl else -1)
                off += nl
        nsts = len(v["z"])
        for ig, its in enumerate(v["gsts"]):
            its = int(its)
            if its < 0 or its >= nsts:
                continue
            t = Track()
            t.index = ig
            t.sts = its
            qp = v["qp"][its]
            if qp == 0:
                continue
            cov = ROOT.TMatrixD(5, 5)
            c = v["cov"][15 * its:15 * its + 15]
            for k, (i, j) in enumerate(_TRI):
                cov[i][j] = cov[j][i] = c[k] * _UNIT[i] * _UNIT[j]
            if min(cov[i][i] for i in range(5)) <= 0:
                self.n_bad_cov += 1  # corrupt covariance: skip the track
                continue
            t.state = ROOT.KinFitTrackStateZ(
                CM * v["x"][its], CM * v["y"][its], CM * v["z"][its],
                v["tx"][its], v["ty"][its], qp / GEV, cov)
            if self.reference_z is not None:
                t.state.setReferenceZ(self.reference_z)
            t.charge = 1 if qp > 0 else -1
            t.p = GEV / abs(qp)
            t.chi2 = v["chi2"][its]
            t.ndf = int(v["ndf"][its])
            t.nhits = int(v["nsts"][its]) + int(v["nmvd"][its])
            t.tof_hit = int(v["gtof"][ig])
            t.tof_time = (v["tofT"][t.tof_hit]
                          if 0 <= t.tof_hit < len(v["tofT"]) else -1.)
            t.tof_length = CM * v["glen"][ig]
            t.mc = stsMc[its] if self.with_mc else -1
            ev.tracks.append(t)
        return ev

    def __iter__(self):
        for i in range(self.entries()):
            yield self.read(i)


# TTreeFormula objects must be told when a TChain switches files.
ROOT.gInterpreter.Declare(r'''
#include <TObject.h>
#include <TTreeFormula.h>
#include <vector>
namespace kinfit_cbm {
struct FormulaNotify : public TObject {
  std::vector<TTreeFormula *> f;
  Bool_t Notify() override {
    for (auto *x : f) x->UpdateFormulaLeaves();
    return true;
  }
};
}
''')


def _FormulaNotify(formulas):
    n = ROOT.kinfit_cbm.FormulaNotify()
    for f in formulas:
        n.f.push_back(f)
    _keep.append(n)
    return n


_keep = []


def mass_of(pdg):
    """PDG mass in MeV/c^2."""
    p = ROOT.TDatabasePDG.Instance().GetParticle(pdg)
    if not p:
        raise ValueError(f"unknown PDG code {pdg}")
    return p.Mass() * GEV


def charge_of(pdg):
    p = ROOT.TDatabasePDG.Instance().GetParticle(pdg)
    return int(round(p.Charge() / 3.)) if p else 0


def safe_sqrt(x):
    return math.sqrt(x) if x > 0 else 0.
