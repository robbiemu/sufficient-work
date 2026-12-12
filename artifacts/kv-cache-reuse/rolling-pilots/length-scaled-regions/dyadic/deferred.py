"""An optional source schedule for Run. K/V policy and gate are inherited.

Use DeferredRun(writer, query, phase) with fresh getrandbits or bit_source=...
as in Run. This module cannot import a recorded tape or a full-population
observer. See deferred_replay.py for a paired, finite bit-stream control.
"""
import numpy as np

from gaps import GapFailure, _nearest_binary64
from inputs import iv, prior
from issue import Run, LIMIT


BITS = 8


class _View:
    """During proposal return a lower rounded endpoint. Store its upper partner."""
    def __init__(self, tape, upper):
        self.tape = tape
        self.advance = tape.advance
        self.upper = upper

    def mark(self, row):
        handle = self.tape._handle(row)
        entropy = self.tape._entropy
        entropy.meter.mark_interval_calls += 1
        try:
            left, right, shift = handle.endpoints(BITS, entropy, self.tape.precision_limit)
        except GapFailure:
            self.tape._failed = True
            raise
        self.upper[int(row)] = _nearest_binary64(right, shift)
        return _nearest_binary64(left, shift)


def survives(tlo, caps, marks):
    # Same nondecreasing binary64 cutoff used by Run.refine.
    cut = iv.down(tlo * np.maximum(0., iv.down(marks)))
    return (caps >= cut).any(axis=0)


class DeferredRun(Run):
    """Buy eight conditional mark bits up front on the five-level branch."""
    def propose(self, j, active):
        if self.n > LIMIT:
            return super().propose(j, active)
        if j == 0:
            self.upper_words = {}
        tape = self.tape
        self.tape = _View(tape, self.upper_words)
        try:
            return super().propose(j, active)
        finally:
            self.tape = tape

    def finish_words(self, indices):
        for idx in indices:
            row = int(self.proposed[idx])
            x = self.tape.mark(row)
            assert self.marks[idx] <= x <= self.upper_words[row]
            self.marks[idx] = self.upper_words[row] = x

    def refine(self, j, active):
        if self.n > LIMIT:
            return super().refine(j, active)
        tlo = self.tlo[active, j, None]
        high = np.fromiter((self.upper_words[int(i)] for i in self.proposed),
                           dtype=float, count=len(self.proposed))
        caps = self.first_caps[active]
        possible = survives(tlo, caps, self.marks)
        certain = survives(tlo, caps, high)
        assert not (certain & ~possible).any()
        # Disambiguate exactly before choosing second-string addresses.
        self.finish_words(np.flatnonzero(possible & ~certain))
        keep = np.flatnonzero(survives(tlo, caps, self.marks))
        if len(keep):
            _, _, second = self.b.refine(self.proposed[keep], 1, self.first_codes[keep])
            possible = survives(tlo, second[active], self.marks[keep])
            # Every native trial gets the very same full word, even if it
            # passes the screen for all realizations of the eight-bit prefix.
            keep, caps = keep[possible], second[active][:, possible]
            self.finish_words(keep)
            keep = keep[survives(tlo, caps, self.marks[keep])]
        ids = self.proposed[keep]
        raw = self.dots(ids)
        lo, hi = prior.enclose_weights(raw, self.origins)
        return ids, self.marks[keep], raw-self.origins[:, None], lo, hi
