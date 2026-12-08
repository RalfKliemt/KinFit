#!/usr/bin/env python3
"""Plots of the ntuples written by analysis.py (as in the notebook's plot
cells), with the plotting tools in plottingtools/.

  python3 plots.py ntp-pKL-10.0.root [--outdir plots] [--nsim 100000]

nsim: number of simulated events, for the efficiency printout.
"""

import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import ROOT  # noqa: E402

ROOT.gROOT.SetBatch(True)
from plottingtools import (DrawText, fitsb, nextPad, resetCanvas,  # noqa: E402
                           titledplot)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ntp")
    ap.add_argument("--outdir", default="plots")
    ap.add_argument("--nsim", type=float, default=0,
                    help="simulated events (efficiency printout)")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    f = ROOT.TFile(args.ntp)
    nL, n, nb = f.Get("nL"), f.Get("n"), f.Get("nbest")
    tag = os.path.splitext(os.path.basename(args.ntp))[0]
    lam = "d2" if nb.GetBranch("d2m") and not nb.GetBranch("d3m") else "d3d0"

    def save(can, name):
        for ext in ("png", "pdf"):
            can.Print(os.path.join(args.outdir, f"{name}-{tag}.{ext}"))

    # --- inclusive Lambda ------------------------------------------------
    can = ROOT.TCanvas("cL", "", 1800, 900)
    resetCanvas(can, 3, 2)
    nextPad(can)
    titledplot(nL, "m>>(100,1.08,1.18)", title="#Lambda: tracks at PCA;m / GeV/c^{2}")
    nextPad(can)
    h = titledplot(nL, "vtxm>>(100,1.08,1.18)", cut="fitVconv",
                   title="#Lambda: tracks at the fitted vertex;m / GeV/c^{2}")
    fitsb(h, "dgaus1", opt="resquiet", unit="GeV/c^{2}")
    nextPad(can)
    h = titledplot(nL, "vtxm>>(100,1.08,1.18)", cut="fitVconv&&mctruth",
                   title="#Lambda (MC true): at vertex;m / GeV/c^{2}")
    fitsb(h, "dgaus", opt="resquiet", unit="GeV/c^{2}")
    nextPad(can)
    titledplot(nL, "log10(fitVchi2)>>(60,-3,4)", cut="fitVconv",
               title="#Lambda mass+vertex fit;log_{10} #chi^{2}")
    nextPad(can)
    titledplot(nL, "fitVprob>>(50,0,1)", cut="fitVconv&&mctruth",
               title="#Lambda mass+vertex fit, MC true;P(#chi^{2})")
    nextPad(can)
    h = titledplot(nL, "fitVvz-d0mcvz>>(100,-2,2)", cut="fitVconv&&mctruth",
                   title="#Lambda vertex z - MC;#Deltaz / cm")
    fitsb(h, "dgaus", opt="resquiet", unit="cm")
    save(can, "Lambda")

    # --- exclusive ---------------------------------------------------------
    can = ROOT.TCanvas("cX", "", 1800, 1350)
    resetCanvas(can, 3, 3)
    nextPad(can)
    h = titledplot(nb, f"{lam}m>>(100,1.08,1.18)",
                   title="#Lambda in exclusive events (reco);m / GeV/c^{2}")
    fitsb(h, "dgaus1", opt="resquiet", unit="GeV/c^{2}")
    DrawText(0.875, 0.875, "reco", align=33)
    nextPad(can)
    h = titledplot(nb, f"fit4c{lam}m>>(100,1.08,1.18)", cut="fit4Cconv",
                   title="#Lambda in exclusive events;m / GeV/c^{2}")
    fitsb(h, "dgaus1", opt="resquiet", unit="GeV/c^{2}")
    DrawText(0.875, 0.875, "4C", align=33)
    nextPad(can)
    titledplot(nb, f"log10(fit4Cchi2):fit4c{lam}m>>(50,1.08,1.18,50,-2,5)",
               cut="fit4Cconv", title="4C fit quality vs. #Lambda mass;"
               "m / GeV/c^{2};log_{10} #chi^{2}")
    nextPad(can)
    titledplot(nb, "m>>(100,4.4,5.0)", title="pp system (reco);m / GeV/c^{2}")
    nextPad(can)
    titledplot(nb, "fit4Cprob>>(50,0,1)", cut="fit4Cconv&&mctruth",
               title="4C, MC true;P(#chi^{2})")
    nextPad(can)
    titledplot(nb, "fit5Cprob>>(50,0,1)", cut="fit5Cconv&&mctruth",
               title="5C, MC true;P(#chi^{2})")
    nextPad(can)
    titledplot(nb, "log10(fit4Cchi2)>>(60,-2,5)", cut="fit4Cconv",
               title="4C;log_{10} #chi^{2}")
    nextPad(can)
    h = titledplot(nb, "pvz-d0mcvz>>(100,-0.1,0.1)", cut="pvfitconv&&mctruth",
                   title="primary vertex z - MC;#Deltaz / cm")
    fitsb(h, "dgaus", opt="resquiet", unit="cm")
    nextPad(can)
    titledplot(nb, "mctruth>>(2,-0.5,1.5)",
               title="best candidate is the MC-true combination;truth")
    save(can, "exclusive")

    ntrue = nb.GetEntries("mctruth")
    nsel = nb.GetEntries("fit4Cconv&&fit4Cprob>0.01&&mctruth")
    print(f"nbest: {nb.GetEntries()} events, MC-true best {ntrue}, "
          f"true with P(4C) > 0.01: {nsel}")
    if args.nsim > 0:
        print(f"efficiency (true, P(4C) > 0.01) = {100. * nsel / args.nsim:.3f} %")


if __name__ == "__main__":
    main()
