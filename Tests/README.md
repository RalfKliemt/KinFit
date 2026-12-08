# Tests: KinFit analysis of CBM simulation without CbmRoot

Python version of `pKKXi1690m.ipynb` that runs on plain ROOT + KinFit. The
CBM output files are read through the class layouts stored in them, so
CbmRoot, FairRoot and SimpleNtp are not needed.

| File | Content |
| --- | --- |
| `analysis.py` | Event loop, Λ → pπ⁻ fits, (Ξ(1690)⁻ → ΛK⁻), exclusive 4C / 5C fits, ntuples `nL`, `nXi`, `n`, `nbest` |
| `plots.py` | Λ and exclusive plots from the ntuples (uses `plottingtools/`) |
| `check_field.py` | Check of the field and the track conversion against the MC truth |
| `kinfit_cbm/field.py` | Magnetic field of a run from its `par.root` (see below) |
| `kinfit_cbm/reader.py` | Reco + MC reader (STS tracks, MC matching, primary vertex) |
| `kinfit_cbm/ntuple.py` | `Column()` / `DumpData()` TTree writer (SimpleNtp interface) |

## Running

Build KinFit first (`cmake --build ../build`). Then, from `Tests/`:

```bash
export KINFIT_FIELD_MAP_DIR=$VMCWORKDIR/input     # or --field-map-dir
python3 check_field.py --events 1000              # field check, ~5 s
python3 analysis.py --runs 1-20                   # pKL 10 GeV, ~30 ms/event
python3 plots.py ntp-pKL-10.0.root --nsim 100000
```

Options: `--channel pKL|pKKXi1690m`, `--energy 10.0` (beam kinetic energy in
GeV, also the data subdirectory), `--events N`, `--no-field` (B = 0, for
comparison), `--field-scale`, `--lambda-chi2`, `--target-z`, `--out`.

Data layout: `data/<channel>/<energy>/{tra,raw,reco}/<run>/<run>.*.root`.

## Processing speed

At the end of a run `analysis.py` prints a timing table: wall time per
stage, calls, ms per event, µs per call and the slowest call. It also prints
the median, 90 %, 99 % and maximum time per event. The same table goes into
the output file as TTree `timing`, one entry per stage. `--slow 0.5` lists
the events that take longer than 0.5 s. The timers come from
`kinfit_cbm/timing.py` (`with TIMER("name"): ...`).

Run 1 of pKL 10 GeV (5000 events, Apple M1 Max, field map) took 43 s in
total, 116 events/s or 8.6 ms/event:

| Stage | ms/event | µs/call |
| --- | --- | --- |
| Λ mass + vertex fit, all p π⁻ pairs | 6.1 | 5070 |
| ↳ failed (wrong pairs) | 5.3 | 6940 |
| ↳ converged | 0.84 | 1880 |
| reading the event | 0.52 | 516 |
| track → KinFit at the PCA (field transport + Jacobian) | 0.47 | 309 |
| primary-vertex fit | 0.27 | 308 |
| track → KinFit at a vertex | 0.19 | 108 |
| 4C / 5C / Λ mass-only fits | 0.07 | 17–28 |

The median event takes 0.5 ms and the 99 % quantile 79 ms. The time goes into
fitting wrong p π⁻ pairs in the field map. A cheap preselection (DCA of the
pair, vertex z) before the vertex fit would remove most of it. With B = 0
the run takes 8 s.

## Magnetic field: what the data provide

The transport writes a `CbmFieldPar` container to every run's
`tra/<run>/<run>.par.root`. It names the field completely: type
(3 = map stored for one octant, mirrored in x, y, z), map name
(`field_v22c`), position and scale (0.36 for the 10 GeV pKL sample).
`kinfit_cbm.field.cbm_field()` reads it without CbmRoot.

The field *values* are not in the data. They are in the map file
`<mapName>.root` (`CbmFieldMapData`: grid in cm, B in T) from CbmRoot's
`input/` directory. That single file is needed, not CbmRoot. It is looked
up in `--field-map-dir`, `$KINFIT_FIELD_MAP_DIR`, `$VMCWORKDIR/input`, and
`Tests/data/fieldmaps/`.

The map becomes a `KinFitFieldGrid`, a regular 3D grid with trilinear
interpolation and the mirror sign rules of CbmFieldMapSym1/2/3, in mm and T
times the scale. With field_v22c × 0.36, By ≈ −0.39 T at the magnet
centre and −0.32 T at the target.

Check (`check_field.py`, run 1, 1000 events): pulls of the reconstructed
track parameters at the PCA versus the MC truth.

| Transport | 1/p | θ | φ | R | Z |
| --- | --- | --- | --- | --- | --- |
| field map | 1.12 | 1.10 | 1.11 | 0.90 | 0.89 |
| B = 0 | 1.12 | 7.7 | 7.3 | 3.2 | 3.5 |

The numbers are the 68 % widths.

## Differences to the notebook

- **Track model.** The notebook extrapolated each track with `CbmKFTrack`
  to the MC start z of its matched MC particle, which uses the MC truth.
  Here the STS state at the first hit (`fParamFirst`; the GlobalTrack
  parameters are empty in these files) is converted with
  `KinFitTrackStateZ`. The track is followed through the field to its PCA
  to the z axis near the target, and the covariance is propagated.
- **Λ fits.**
  - `fitV`: mass and common vertex in the field. This fit selects the Λ
    candidates (χ² < 26.5).
  - `fit`: mass only (1C), with the tracks taken at the fitted vertex.
- **Primary vertex.** It is fitted from the primary tracks in the field,
  starting at the target (z = −44 cm).
- **4C / 5C fits.** These run without the field, on tracks at their own
  vertices: primaries at the primary vertex, Λ daughters at the Λ vertex.
  The Λ daughters enter unfitted, and 5C adds the Λ mass.
- **Identical particles.** For identical PIDs (K⁺K⁺) only one ordering is
  formed.
- **Units.** KinFit runs in MeV and mm because the field requires it. The
  ntuple columns stay in GeV as before; vertices are in cm.

## Ntuple columns (main ones)

- **`nL`** (all p π⁻ pairs):
  - masses: `m` (tracks at the PCA), `vtxm` (tracks at the fitted vertex)
  - mass + vertex fit: `fitV{conv,chi2,prob,ndf}`, `fitVv{x,y,z}`
  - mass-only fit: `fit{conv,chi2,prob}`, `fitm`
  - truth: `d0/d1` with MC (`mcpid`, `mcmothpid`, `mcv{x,y,z}`), `mctruth`
- **`n` / `nbest`**:
  - reconstructed four-vectors in the notebook naming: `m`, `d0m`, …, with
    the Λ as the last daughter (pKL: `d2`, `d2d0`, `d2d1`)
  - fits: `fit4C{conv,chi2,prob}`, `fit4c<node>m`, `fit5C…`, `fit5c<node>m`
  - vertices: `pv{x,y,z}`, `pvfit…`, `lamv{x,y,z}`
  - truth: `mctruth` (all tracks correct, Λ daughters from one Λ),
    `mclamtruth`
