"""Magnetic field of a CBM run, without CbmRoot.

What the data provide by themselves
-----------------------------------
The parameter file of every run (``<n>.par.root``, written by the transport)
holds a ``CbmFieldPar`` container: field type, map name, map position and the
scale factor used in the simulation (e.g. ``field_v22c``, type 3, scale 0.36
for the 10 GeV pKL sample). That fixes *which* field was used.

The field values themselves are not in the data: they are the map file
``<mapName>.root`` (a ``CbmFieldMapData`` object: grid limits in cm, Bx, By,
Bz in T) shipped with CbmRoot in ``$VMCWORKDIR/input``. Only that one file is
needed, not CbmRoot itself. It is searched in

  1. the directory given to ``cbm_field(..., map_dir=...)`` / ``--field-map-dir``
  2. ``$KINFIT_FIELD_MAP_DIR``
  3. ``$VMCWORKDIR/input``
  4. ``Tests/data/fieldmaps``

Types (CbmFieldCreator): 0 constant, 1 full map, 2 map mirrored in x and y,
3 map mirrored in x, y, z (one octant), 5 mirrored in x. The mirror sign
rules of CbmFieldMapSym1/2/3 are the ones of ``KinFitFieldGrid``.

Units: CBM uses cm and kG at run time (the map file stores T); KinFit uses
mm and T. ``KinFitFieldGrid`` gets the map in mm and T times the scale.
"""

import os

from .setup import ROOT, declare_helpers, load_kinfit

_HERE = os.path.dirname(os.path.abspath(__file__))

# CbmFieldPar::fType -> KinFitFieldGrid.Symmetry (as int)
_SYMMETRY = {1: 0, 5: 1, 2: 2, 3: 3}
_TYPE_NAME = {0: "constant", 1: "map", 2: "map, mirrored in x, y",
              3: "map, mirrored in x, y, z", 5: "map, mirrored in x"}


class FieldParameters:
    """Contents of CbmFieldPar (as stored, CBM units)."""

    def __init__(self, values, strings):
        self.type = int(values.get("fType", -1))
        self.map_name = strings.get("fMapName", "")
        self.scale = values.get("fScale", 1.)
        self.position_cm = (values.get("fPosX", 0.), values.get("fPosY", 0.),
                            values.get("fPosZ", 0.))
        self.b_const_kG = (values.get("fBx", 0.), values.get("fBy", 0.),
                           values.get("fBz", 0.))
        self.region_cm = tuple(values.get(k, 0.) for k in
                               ("fXmin", "fXmax", "fYmin", "fYmax",
                                "fZmin", "fZmax"))

    def __str__(self):
        s = f"CbmFieldPar: type {self.type} ({_TYPE_NAME.get(self.type, '?')})"
        if self.type == 0:
            return s + f", B = {self.b_const_kG} kG"
        return (s + f", map '{self.map_name}', scale {self.scale}, "
                f"centre {self.position_cm} cm")


def read_field_parameters(par_file):
    """CbmFieldPar from a run's parameter file (tra or raw par.root)."""
    declare_helpers()
    o = ROOT.kinfit_cbm.readEmulated(par_file, "CbmFieldPar", "CbmFieldPar")
    if not o.ok:
        raise RuntimeError(f"no CbmFieldPar in {par_file}")
    values = {str(k): float(v) for k, v in o.num}
    strings = {str(k): str(v) for k, v in o.str}
    return FieldParameters(values, strings)


def find_map_file(map_name, map_dir=None):
    dirs = [map_dir, os.environ.get("KINFIT_FIELD_MAP_DIR")]
    if os.environ.get("VMCWORKDIR"):
        dirs.append(os.path.join(os.environ["VMCWORKDIR"], "input"))
    dirs.append(os.path.join(_HERE, "..", "data", "fieldmaps"))
    for d in dirs:
        if d:
            f = os.path.join(d, map_name + ".root")
            if os.path.exists(f):
                return os.path.abspath(f)
    raise FileNotFoundError(
        f"field map '{map_name}.root' not found. It is part of CbmRoot "
        f"($VMCWORKDIR/input/{map_name}.root); point to its directory with "
        f"--field-map-dir or KINFIT_FIELD_MAP_DIR, or copy it to "
        f"Tests/data/fieldmaps/. Searched: {[d for d in dirs if d]}")


def load_field_map(map_file, map_name, field_type, scale=1.,
                   centre_cm=(0., 0., 0.)):
    """KinFitFieldGrid from a CbmFieldMapData file (mm, T)."""
    declare_helpers()
    if field_type not in _SYMMETRY:
        raise ValueError(f"field type {field_type} is not a map")
    d = ROOT.kinfit_cbm.readEmulated(map_file, map_name, "CbmFieldMapData")
    if not d.ok:
        raise RuntimeError(f"no CbmFieldMapData '{map_name}' in {map_file}")
    stored = int(dict(d.num).get("fType", field_type))
    if stored != field_type and not (stored == 3 and field_type == 5):
        raise RuntimeError(f"map {map_name} is of type {stored}, "
                           f"parameters say {field_type}")
    grid = ROOT.kinfit_cbm.cbmFieldGrid(
        d, _SYMMETRY[field_type], 10. * centre_cm[0], 10. * centre_cm[1],
        10. * centre_cm[2], scale)
    ROOT.SetOwnership(grid, True)
    return grid


def cbm_field(par_file, map_dir=None, scale=None, verbose=True):
    """KinFitField of a CBM run, from its parameter file.

    par_file: <run>.par.root (tra or raw); map_dir: directory with the map
    file (see module doc); scale: override the stored scale factor.
    Returns (field, FieldParameters)."""
    load_kinfit()
    par = read_field_parameters(par_file)
    if verbose:
        print(f"[field] {par}")
    if par.type == 0:
        b = par.b_const_kG
        # CbmFieldConst is constant inside its region only; KinFit's uniform
        # field is constant everywhere (fine for vertexing in the region).
        field = ROOT.KinFitFieldUniform(0.1 * b[0], 0.1 * b[1], 0.1 * b[2])
        return field, par
    map_file = find_map_file(par.map_name, map_dir)
    s = par.scale if scale is None else scale
    field = load_field_map(map_file, par.map_name, par.type, s,
                           par.position_cm)
    if verbose:
        b0 = field.getField(0., 0., 0.)
        print(f"[field] map {map_file}, scale {s}: "
              f"B(0, 0, 0) = ({b0.X():.4f}, {b0.Y():.4f}, {b0.Z():.4f}) T")
    return field, par
