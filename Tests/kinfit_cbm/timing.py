"""Processing-speed measurement: wall time and call counts per stage.

    from kinfit_cbm.timing import TIMER
    with TIMER("fit 4C"):
        ...
    TIMER.report(n_events)            # table on stdout
    TIMER.write(tfile, n_events)      # TTree "timing" in the output file

Stages may be nested (e.g. "event" contains "fit ..."); each stage counts
its own wall time including the nested ones, so the shares of nested
stages do not add up to the parent. Overhead: ~1 us per measured call.
"""

import time
from array import array


class _Stage:
    __slots__ = ("calls", "total", "max")

    def __init__(self):
        self.calls, self.total, self.max = 0, 0., 0.


class _Ctx:
    __slots__ = ("timer", "name", "t0")

    def __init__(self, timer, name):
        self.timer, self.name = timer, name

    def __enter__(self):
        self.t0 = time.perf_counter()
        return self

    def __exit__(self, *exc):
        self.timer.add(self.name, time.perf_counter() - self.t0)
        return False


class Timer:
    def __init__(self):
        self.stages = {}
        self.enabled = True

    def __call__(self, name):
        return _Ctx(self, name)

    def add(self, name, dt):
        if not self.enabled:
            return
        s = self.stages.get(name)
        if s is None:
            s = self.stages[name] = _Stage()
        s.calls += 1
        s.total += dt
        s.max = max(s.max, dt)

    def reset(self):
        self.stages = {}

    def report(self, n_events, wall=None, out=print):
        """Table: total, share of the event loop, per event, per call."""
        if n_events <= 0:
            return
        ref = wall if wall else self.stages.get("event", _Stage()).total
        out(f"processing speed: {n_events} events"
            + (f" in {wall:.1f} s = {n_events / wall:.1f} events/s, "
               f"{1e3 * wall / n_events:.2f} ms/event" if wall else ""))
        out(f"  {'stage':28s} {'calls':>9s} {'total s':>9s} {'share':>6s} "
            f"{'ms/event':>9s} {'us/call':>9s} {'max ms':>8s}")
        for name, s in sorted(self.stages.items(), key=lambda x: -x[1].total):
            share = f"{100 * s.total / ref:5.1f}%" if ref else "     -"
            out(f"  {name:28s} {s.calls:9d} {s.total:9.2f} {share:>6s} "
                f"{1e3 * s.total / n_events:9.3f} "
                f"{1e6 * s.total / max(s.calls, 1):9.1f} {1e3 * s.max:8.1f}")

    def write(self, tfile, n_events, wall=None):
        """Store the table as TTree 'timing' (one entry per stage)."""
        import ROOT
        tfile.cd()
        t = ROOT.TTree("timing", f"processing speed, {n_events} events, "
                       f"wall {wall or 0:.2f} s")
        name = ROOT.std.string()
        calls, total, mx = array("l", [0]), array("d", [0.]), array("d", [0.])
        per_ev, per_call = array("d", [0.]), array("d", [0.])
        t.Branch("stage", name)
        t.Branch("calls", calls, "calls/L")
        t.Branch("total_s", total, "total_s/D")
        t.Branch("ms_per_event", per_ev, "ms_per_event/D")
        t.Branch("us_per_call", per_call, "us_per_call/D")
        t.Branch("max_ms", mx, "max_ms/D")
        rows = list(self.stages.items())
        if wall:
            st = _Stage()
            st.calls, st.total, st.max = n_events, wall, 0.
            rows.insert(0, ("wall (event loop)", st))
        for k, s in rows:
            name.assign(k)
            calls[0], total[0], mx[0] = s.calls, s.total, 1e3 * s.max
            per_ev[0] = 1e3 * s.total / max(n_events, 1)
            per_call[0] = 1e6 * s.total / max(s.calls, 1)
            t.Fill()
        t.Write("", ROOT.TObject.kOverwrite)


TIMER = Timer()
