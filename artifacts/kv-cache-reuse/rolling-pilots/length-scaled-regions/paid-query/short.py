"""A short-cache mode. One full first-string pass, no phase or node loads."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path("artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/dyadic").resolve()))

import numpy as np
from bounds import Access
from calibrate import BASE, PHASE
from deferred import DeferredRun, survives
from dyadic_index import LINE, align, check
from inputs import prior
from issue import Run


class Pages(Access):
    def metadata(self, phase):
        w = self.store
        check(not w.disabled, w.disabled)
        check(w.m > 0, "no sealed pages")
        pages = self.m//self.page
        self.norm = LINE
        self.terms.update(shared_bank=BASE.itemsize, rails=512*pages, balls=align(4*pages))
        # No node fetch. Every centered coordinate is bounded by 1024 on
        # validated rails, so 8192 covers any group of 32 at unit diagonal.
        phase_record = np.zeros(1, dtype=PHASE)[0]
        phase_record["g"] = 1.
        box = np.array([8192.]*4+[0.]*4, dtype="<f2")
        nodes = np.broadcast_to(box, (self.m//self.width, 8))
        return (w.base, phase_record, w.rails[:pages], w.balls[:pages], nodes, w.max_k, w.max_v)


class ShortRun(Run):
    """Use full proposal probability only at small lengths. Keep original stops."""
    def sparse(self, phase):
        assert self.n < 16384 and self.access.receipt()["K_B"] == LINE
        self.access = Pages(self.access.store)
        super().sparse(phase)

    def propose(self, j, active):
        if j:
            self.counters["proposal_rechecks"] += len(self.proposed)
            return 0
        self.proposed = np.array(self.tape.advance(1, self.m, 1), dtype="i8")
        assert len(self.proposed) == self.m-1
        self.marks = np.zeros(len(self.proposed))
        self.upper = np.ones_like(self.marks)
        self.first_codes, _, self.first_caps = self.b.refine(self.proposed, 0)
        self.counters["endpoint_visits"] = 0
        return len(self.proposed)

    def extend(self, positions, bits):
        for idx in positions:
            if self.marks[idx] == self.upper[idx]:
                continue
            row = int(self.proposed[idx])
            if bits == 64:
                word = self.tape.mark(row)
                self.marks[idx] = self.upper[idx] = word
            else:
                # The unit band has no affine scaling. Short dyadic endpoints
                # are exact doubles, even if a longer retained prefix is reused.
                a, b = self.tape.interval(row, bits)
                self.marks[idx], self.upper[idx] = float(a), float(b)

    def screen(self, positions, caps, tlo):
        for bits in (2, 4, 7, 12, 20, 64):
            low = survives(tlo, caps, self.marks[positions])
            high = survives(tlo, caps, self.upper[positions])
            self.counters["endpoint_visits"] += 2*len(positions)
            maybe = np.flatnonzero(low != high)
            if not len(maybe):
                return np.flatnonzero(low)
            self.extend(positions[maybe], bits)
        low = survives(tlo, caps, self.marks[positions])
        high = survives(tlo, caps, self.upper[positions])
        self.counters["endpoint_visits"] += 2*len(positions)
        assert np.array_equal(low, high)
        return np.flatnonzero(low)

    def refine(self, j, active):
        tlo = self.tlo[active, j, None]
        keep = self.screen(np.arange(len(self.proposed)), self.first_caps[active], tlo)
        if len(keep):
            _, _, caps = self.b.refine(self.proposed[keep], 1, self.first_codes[keep])
            keep = keep[self.screen(keep, caps[active], tlo)]
            self.extend(keep, 64)
        ids = self.proposed[keep]
        raw = self.dots(ids)
        lo, hi = prior.enclose_weights(raw, self.origins)
        return ids, self.marks[keep], raw-self.origins[:, None], lo, hi


def query(writer, q, phase, *, seed=None, bit_source=None):
    """No access to audit inputs, split reader, or a completed mark tape."""
    reader = ShortRun if writer.n < 16384 else DeferredRun
    return reader(writer, q, phase, seed=seed, bit_source=bit_source)
