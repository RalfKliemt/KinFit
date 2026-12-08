"""Column-wise TTree writer with the SimpleNtp interface (Column / DumpData).

The branches are created from the columns of the first row; a later row
that lacks a column writes `default` there, a new column in a later row is an
error (the tree layout is fixed by then). All columns are doubles.
"""

from array import array

from .setup import ROOT


class Ntuple:
    def __init__(self, name, title="", tfile=None, default=-999.):
        """tfile: output file the tree is written to as it fills (None:
        kept in memory until Write)."""
        self.name, self.title, self.default = name, title, default
        self._file = tfile
        self._row = {}
        self._buf = {}
        self._tree = None

    def Column(self, name, value):
        self._row[name] = float(value)

    def DumpData(self):
        if self._tree is None:
            if self._file:
                self._file.cd()
            self._tree = ROOT.TTree(self.name, self.title)
            if not self._file:
                self._tree.SetDirectory(0)
            for k in self._row:
                self._buf[k] = array("d", [0.])
                self._tree.Branch(k, self._buf[k], f"{k}/D")
        unknown = set(self._row) - set(self._buf)
        if unknown:
            raise KeyError(f"{self.name}: new columns after the first row: "
                           f"{sorted(unknown)[:5]}")
        for k, b in self._buf.items():
            b[0] = self._row.get(k, self.default)
        self._tree.Fill()
        self._row = {}

    def entries(self):
        return self._tree.GetEntries() if self._tree else 0

    def Write(self, tfile):
        if self._tree is None:
            return
        tfile.cd()
        if self._tree.GetDirectory() != tfile:
            self._tree.SetDirectory(tfile)
        self._tree.Write("", ROOT.TObject.kOverwrite)
