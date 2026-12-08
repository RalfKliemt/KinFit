"""Load ROOT and the KinFit library (no CbmRoot)."""

import os

import ROOT

ROOT.gROOT.SetBatch(True)
# The CBM classes in the files have no dictionary here: ROOT emulates them
# from the stored streamer infos and warns about each one.
ROOT.gErrorIgnoreLevel = ROOT.kError

_HERE = os.path.dirname(os.path.abspath(__file__))
_REPO = os.path.abspath(os.path.join(_HERE, "..", ".."))

_loaded = False


def load_kinfit(libdir=None):
    """Load libKinFit. Search order: `libdir`, $KINFIT_LIB_DIR, <repo>/build,
    <repo>/install/lib, then the system library path."""
    global _loaded
    if _loaded:
        return
    candidates = [libdir, os.environ.get("KINFIT_LIB_DIR"),
                  os.path.join(_REPO, "build"),
                  os.path.join(_REPO, "install", "lib")]
    for d in candidates:
        if not d:
            continue
        for ext in (".dylib", ".so"):
            lib = os.path.join(d, "libKinFit" + ext)
            if os.path.exists(lib) and ROOT.gSystem.Load(lib) >= 0:
                _loaded = True
                return
    if ROOT.gSystem.Load("libKinFit") >= 0:
        _loaded = True
        return
    raise RuntimeError("libKinFit not found: build KinFit (cmake --build build) "
                       "or set KINFIT_LIB_DIR")


_declared = False


def declare_helpers():
    """C++ helpers for reading emulated CBM objects (declared once)."""
    global _declared
    if _declared:
        return
    load_kinfit()
    _declared = True
    ROOT.gInterpreter.Declare(r'''
#include "KinFitFieldGrid.h"
#include <TArrayF.h>
#include <TVector3.h>
#include <memory>
#include <TClass.h>
#include <TFile.h>
#include <TKey.h>
#include <TStreamerElement.h>
#include <TStreamerInfo.h>
#include <TString.h>
#include <map>
#include <string>
#include <vector>

namespace kinfit_cbm {

/** Members of an object stored without a dictionary (emulated class):
 *  numbers as double, TString as string, TArrayF* as float vector. */
struct EmulatedObject {
  bool ok = false;
  std::map<std::string, double> num;
  std::map<std::string, std::string> str;
  std::map<std::string, std::vector<float>> farr;
};

inline EmulatedObject readEmulated(const char *file, const char *key,
                                   const char *className) {
  EmulatedObject r;
  std::unique_ptr<TFile> f(TFile::Open(file, "READ"));
  if (!f || f->IsZombie())
    return r;
  f->ReadStreamerInfo();
  TClass *cl = TClass::GetClass(className);
  TKey *k = f->GetKey(key);
  if (!cl || !k)
    return r;
  void *obj = k->ReadObjectAny(cl);
  if (!obj)
    return r;
  TStreamerInfo *si = (TStreamerInfo *)cl->GetStreamerInfo();
  TIter next(si->GetElements());
  while (auto *el = (TStreamerElement *)next()) {
    const char *p = (const char *)obj + el->GetOffset();
    const TString t = el->GetTypeName();
    const std::string n = el->GetName();
    if (t == "int" || t == "Int_t")
      r.num[n] = *(const int *)p;
    else if (t == "double" || t == "Double_t" || t == "Double32_t")
      r.num[n] = *(const double *)p;
    else if (t == "float" || t == "Float_t")
      r.num[n] = *(const float *)p;
    else if (t == "TString")
      r.str[n] = ((const TString *)p)->Data();
    else if (t == "TArrayF*") {
      const TArrayF *a = *(TArrayF *const *)p;
      if (a)
        r.farr[n].assign(a->GetArray(), a->GetArray() + a->GetSize());
    }
  }
  r.ok = true;
  cl->Destructor(obj);
  return r;
}

/** KinFitFieldGrid from a CbmFieldMapData object (cm, T) -> (mm, T). */
inline KinFitFieldGrid *cbmFieldGrid(EmulatedObject &d, int symmetry,
                                     double cx, double cy, double cz,
                                     double scale) {
  auto n = [&](const char *k) { return d.num.at(k); };
  return new KinFitFieldGrid(
      int(n("fNx")), 10. * n("fXmin"), 10. * n("fXmax"), int(n("fNy")),
      10. * n("fYmin"), 10. * n("fYmax"), int(n("fNz")), 10. * n("fZmin"),
      10. * n("fZmax"), std::move(d.farr.at("fBx")),
      std::move(d.farr.at("fBy")), std::move(d.farr.at("fBz")),
      KinFitFieldGrid::Symmetry(symmetry), TVector3(cx, cy, cz), scale);
}

} // namespace kinfit_cbm
''')
