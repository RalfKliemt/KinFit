#!/usr/bin/env python3
"""Check the field and the track conversion against the MC truth.

For MC-matched primary tracks (start inside the target region) the
reconstructed STS state at the first hit is followed through the field to
its PCA to the z axis (KinFitTrackStateZ::toParticle) and compared with the
MC truth, transported the same way from its start point. With the right field
the pulls (reco - truth) / sigma of (1/p, theta, phi, R, Z) are centred at 0
with width ~1; with B = 0 the angles and R are far off.

  python3 check_field.py --field-map-dir $VMCWORKDIR/input [--events 500]
"""

import argparse
import ctypes
import math

from kinfit_cbm.field import cbm_field
from kinfit_cbm.reader import CbmReader, charge_of, mass_of
from kinfit_cbm.setup import ROOT

NAMES = ("1/p", "theta", "phi", "R", "Z")


def stats(xs):
    xs = sorted(xs)
    n = len(xs)
    if n < 5:
        return f"n={n}"
    mean = sum(xs) / n
    rms = math.sqrt(sum((x - mean) ** 2 for x in xs) / n)
    # robust width: half the 16-84 % interval
    w = 0.5 * (xs[int(0.84 * n)] - xs[int(0.16 * n)])
    return f"n={n:5d} mean {mean:+7.3f} rms {rms:7.3f} w68 {w:6.3f}"


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datadir", default="data")
    ap.add_argument("--channel", default="pKL")
    ap.add_argument("--energy", default="10.0")
    ap.add_argument("--run", type=int, default=1)
    ap.add_argument("--events", type=int, default=500)
    ap.add_argument("--field-map-dir", default=None)
    args = ap.parse_args()

    reader = CbmReader(args.datadir, args.channel, args.energy, [args.run],
                       max_events=args.events)
    field, par = cbm_field(reader.par_file(), args.field_map_dir)
    zero = ROOT.KinFitFieldUniform()

    pulls = {"field": [[] for _ in range(5)], "B=0": [[] for _ in range(5)]}
    nmatched = ntracks = 0
    for ev in reader:
        for t in ev.tracks:
            ntracks += 1
            if t.mc < 0 or t.mc >= len(ev.mc):
                continue
            nmatched += 1
            sx, sy, sz = ev.mc.start[t.mc]
            # primaries from the target (z = -440 mm, 50 mm thick)
            if ev.mc.mother[t.mc] != 0 or abs(sz + 440.) > 30.:
                continue
            pdg = ev.mc.pdg[t.mc]
            q = charge_of(pdg)
            if q == 0:
                continue
            px, py, pz = ev.mc.p[t.mc]
            m = mass_of(pdg)
            for name, fld in (("field", field), ("B=0", zero)):
                truth = ROOT.KinFitTrajectory(ROOT.TVector3(sx, sy, sz),
                                              ROOT.TVector3(px, py, pz), q, fld)
                c = [ctypes.c_double(0.) for _ in range(5)]
                if not truth.trackParameters(*c):
                    continue
                k = t.kinfit(m, fld)
                if k is None:
                    continue
                reco = (1. / k.getMomentum(), k.getThetaRad(), k.getPhiRad(),
                        k.getR(), k.getZ())
                cov = k.getCovariance()
                for i in range(5):
                    d = reco[i] - c[i].value
                    if i == 2:
                        d = math.remainder(d, 2 * math.pi)
                    s = math.sqrt(max(cov(i, i), 1e-30))
                    pulls[name][i].append(d / s)
    print(f"{ntracks} tracks, {nmatched} MC matched")
    for name in pulls:
        print(f"pulls (reco - MC) / sigma at the PCA, transport with {name}:")
        for i in range(5):
            print(f"  {NAMES[i]:6s} {stats(pulls[name][i])}")


if __name__ == "__main__":
    main()
