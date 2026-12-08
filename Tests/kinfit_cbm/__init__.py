"""CbmRoot-free access to CBM simulation/reconstruction output for KinFit.

Reads the cbmsim trees (reco + tra) and the run parameters (par.root) with
plain ROOT: the CBM classes are not needed, ROOT uses the class layouts
stored in the files (emulated classes / TTreeFormula).

Modules
  setup    -- loads ROOT and libKinFit
  field    -- magnetic field from the run parameters (CbmFieldPar) and the
              field map file it names -> KinFitFieldGrid
  reader   -- event loop over reco (+ MC) files: tracks as KinFitTrackStateZ
  ntuple   -- small column-wise TTree writer (SimpleNtp replacement)

Units inside this package follow KinFit: mm, MeV/c, Tesla. CBM files use
cm and GeV; the readers convert.
"""

from .setup import ROOT, load_kinfit  # noqa: F401
