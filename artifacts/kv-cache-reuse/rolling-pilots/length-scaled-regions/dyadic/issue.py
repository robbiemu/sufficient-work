"""Issuing path. No clock completion, unopened-row verification or split reader here."""
from fractions import Fraction as F
import math

import numpy as np

from bounds import Access, Bounds
from dyadic_index import Unsupported, check
from gaps import GapFailure, GapTape
from inputs import decode, digest, gate, iv, prior
from terminal import K, DENSE_RMS_UPPER, TERMINAL_RMS_UPPER, _slow_coefficient, dense, terminal

EARLY = (512, 896, 1280, 1792, 2560)
LIMIT = 2**25                 # inherited finite-reduction gate
H = 4
ZERO = np.empty(0, dtype="i8")


def sum_exact(values):
    """Nonnegative binary64 endpoints, accumulated in units of 2^-1074."""
    total = 0
    for x in values:
        n, d = float(x).as_integer_ratio()
        total += n << (1075 - d.bit_length())
    return F(total, 1 << 1074)


def mass(endpoints, width):
    # Keep the physical region containing the exact sink, omitting row zero.
    return width * sum_exact(endpoints) - F(float(endpoints[0]))


def rounded(x):
    try:
        return float(x)
    except OverflowError:
        return None


def rounded_up(x):
    f = float(x)
    return math.nextafter(f, math.inf) if F(f) < x else f


def exact_event(delta, tau, mark_lo, mark_hi, bits):
    """Compare e^(delta 2^-266 / sqrt(128)) to tau * U without a rounded tie."""
    left, right = tau * mark_lo, tau * mark_hi
    if delta == 0:
        if right <= 1:
            return True
        if left > 1:
            return False
    else:
        # The coefficient routine encloses exp(-abs(shift)) in two dyadic ticks.
        z = _slow_coefficient(-abs(int(delta)), bits)
        a, b = F(z, 1 << bits), F(z+2, 1 << bits)
        if delta > 0:
            if b*right <= 1:
                return True
            if a*left > 1:
                return False
        else:
            if a >= right:
                return True
            if b < left:
                return False
    raise Unsupported("event precision exit")


def plan(b, rlo, rhi, n):
    d = [F(gate.pslo(x)) if n <= LIMIT else sum_exact(x) for x in rlo]
    lower = [v + mass(b.lo[h], b.access.width) for h, v in enumerate(d)]
    upper = [sum_exact(rhi[h]) + mass(b.hi[h], b.access.width) for h in range(H)]
    start = [max(v, l/2) for v, l in zip(d, lower)]
    assert all(0 < s <= l <= u for s, l, u in zip(start, lower, upper))
    # The light condition is checked before any mark. On that path no heavy
    # decision (including an exact tie) can be ambiguous at any level.
    all_light = all(s/K > F(float(row.max())) for s, row in zip(start, b.hi))
    narrow = all(1024*F(float(y)) <= 1025*F(float(x))
                 for x, y in zip(rlo.flat, rhi.flat))
    use_terminal = all_light and narrow
    divisors = (EARLY if n <= LIMIT else ()) + ((K,) if use_terminal else ())
    grid = [[s / u for u in divisors] for s in start]
    info = dict(paid_D_lo=list(map(rounded, d)), lower=list(map(rounded, lower)),
                upper=list(map(rounded, upper)), upper_over_lower=[rounded(u/l) for l, u in zip(lower, upper)],
                start_fraction=[str(s) for s in start], all_light=all_light, narrow_retained=narrow,
                divisors=list(divisors), terminal_enabled=use_terminal)
    return grid, divisors, info


class Run:
    def __init__(self, writer, q, phase, seed=None, *, precision_limit=None, bit_source=None):
        self.access = Access(writer)
        self.q = q
        self.tape = GapTape(seed, horizon=writer.n, precision_limit=precision_limit,
                            bit_source=bit_source)
        self.m, self.n, self.width = writer.m, writer.n, writer.width
        self.events, self.bands = [], []
        self.stops = [None] * H
        self.output = np.zeros((H, 128), "<f4")
        self.first = [{} for _ in range(H)]
        self.anchors = [None] * H
        self.proposed = ZERO
        self.marks = np.empty(0)
        self.first_codes = np.empty((0, 128), dtype="u1")
        self.first_caps = np.empty((H, 0))
        self.counters = dict(exact_dot_rows=0, exact_mark_refinements=0, exact_heavy_refinements=0,
                             proposal_rechecks=0, cap_visits=0, early_checks=0, terminal_checks=0)
        self.log = dict(pool=self.m, visible=self.n, width=self.width, phase=phase,
                        seed=seed, attempts=[], stops=self.stops, operations=self.counters)
        try:
            self.sparse(phase)
        except (Unsupported, GapFailure) as exc:
            self.log.update(issued=False, dense_reason=str(exc), sunk=self.access.receipt())
            # Charge all remaining raw rows, preserving every sunk index line.
            ids = np.arange(self.n)
            self.output = dense(q, self.access.keys(ids), self.access.values(ids))
            self.counters["dense_dot_rows"] = self.n
            self.log.update(rms_upper=[rounded_up(DENSE_RMS_UPPER)]*H, k3=dict(upper=[0.]*H, passed=True))
        self.finish()

    def dots(self, ids):
        self.counters["exact_dot_rows"] += len(ids)
        if not len(ids):
            return np.empty((H, 0), dtype=object)
        return prior.exact_dots(self.q, decode(self.access.keys(ids)))

    def sparse(self, phase):
        check(self.m > 0, "empty pool")
        ret = self.retained = np.r_[0, self.m:self.n]
        d = self.dots(ret)
        self.origins = d.max(axis=1)
        self.rlo, self.rhi = prior.enclose_weights(d, self.origins)
        self.rv = decode(self.access.values(ret))
        self.rnom = np.exp(np.ldexp((d-self.origins[:, None]).astype(float), -266)/math.sqrt(128))
        self.b = Bounds(self.access, self.q, self.origins, phase)
        self.grid, self.divisors, info = plan(self.b, self.rlo, self.rhi, self.n)
        self.log.update(origin_rows=ret[d.argmax(axis=1)].tolist(), grid=info)
        check(self.divisors, "no supported grid")
        self.levels = len(self.divisors)
        self.log["head_level_risk"] = str(F(1, 80*self.levels))
        self.log["call_risk"] = "1/20"
        # Large calls use only the exact terminal comparator. All finite
        # pilot thresholds have safely representable binary64 enclosures.
        if self.n <= LIMIT:
            try:
                self.nom = np.asarray(self.grid, dtype=float)
            except OverflowError as exc:
                raise Unsupported("grid range") from exc
            self.tlo, self.thi = iv.down(self.nom), iv.up(self.nom)
            check(np.isfinite(self.thi).all() and (self.tlo > 0).all(), "grid range")
        self.live = np.ones(H, bool)
        for j, divisor in enumerate(self.divisors):
            self.step(j, divisor)
            if not self.live.any():
                self.log.update(issued=True, dense_reason=None)
                self.k3()
                return
        raise Unsupported("grid exhaustion")

    def propose(self, j, active):
        b = self.b
        width = self.width
        self.counters["cap_visits"] += b.hi.shape[1] * len(active)
        if self.n <= LIMIT:
            cutoff = np.minimum(1., iv.up(b.hi[active]/self.tlo[active, j, None]).max(axis=0))
        else:
            cutoff = [min(F(1), max(F(float(row[h]))/self.grid[h][j] for h in active))
                      for row in b.hi.T]
        new_ids = []
        for r, p in enumerate(cutoff):
            new_ids.extend(self.tape.advance(max(1, r*width), (r+1)*width, p))
        fresh = np.asarray(new_ids, dtype="i8")
        self.bands.append((active.copy(), cutoff, fresh))
        self.counters["proposal_rechecks"] += len(self.proposed)
        if len(fresh):
            marks = np.asarray([self.tape.mark(i) for i in new_ids])
            codes, _, caps = self.b.refine(fresh, 0)
            ids = np.concatenate((self.proposed, fresh))
            order = np.argsort(ids, kind="stable")
            self.proposed = ids[order]
            self.marks = np.concatenate((self.marks, marks))[order]
            self.first_codes = np.concatenate((self.first_codes, codes))[order]
            self.first_caps = np.concatenate((self.first_caps, caps), axis=1)[:, order]
        return len(fresh)

    def refine(self, j, active):
        if self.n <= LIMIT:
            cut = iv.down(self.tlo[active, j, None] * np.maximum(0., iv.down(self.marks)))
        else:
            # This branch needs no binary64 rendering of a growing threshold.
            cut = np.zeros((len(active), len(self.proposed)))
        keep = np.flatnonzero((self.first_caps[active] >= cut).any(axis=0))
        if len(keep):
            _, _, caps = self.b.refine(self.proposed[keep], 1, self.first_codes[keep])
            keep = keep[(caps[active] >= cut[:, keep]).any(axis=0)]
        ids = self.proposed[keep]
        raw = self.dots(ids)
        lo, hi = prior.enclose_weights(raw, self.origins)
        return ids, self.marks[keep], raw-self.origins[:, None], lo, hi

    def classify(self, h, j, ids, marks, delta, lo, hi):
        tau = self.grid[h][j]
        bits = 256 + 8*self.n.bit_length()
        if self.n <= LIMIT:
            low, high = self.tlo[h, j], self.thi[h, j]
            hit = lo >= iv.up(high * np.minimum(1., iv.up(marks)))
            possible = hi >= iv.down(low * np.maximum(0., iv.down(marks)))
        else:
            # Avoid converting an unbounded threshold to binary64. These
            # exact rational products usually separate the cheap enclosures.
            mlo = np.maximum(0., iv.down(marks))
            mhi = np.minimum(1., iv.up(marks))
            hit = np.fromiter((F(float(x)) >= tau * F(float(y)) for x, y in zip(lo, mhi)),
                              dtype=bool, count=len(ids))
            possible = np.fromiter((F(float(x)) >= tau * F(float(y)) for x, y in zip(hi, mlo)),
                                   dtype=bool, count=len(ids))
            self.counters["rational_mark_tests"] = self.counters.get("rational_mark_tests", 0) + len(ids)
        for i in np.flatnonzero(possible & ~hit):
            self.counters["exact_mark_refinements"] += 1
            mark = self.tape.interval(int(ids[i]), bits)
            hit[i] = exact_event(delta[i], tau, *mark, bits)
        heavy = np.zeros_like(hit)
        if not self.log["grid"]["all_light"]:
            heavy = lo >= high
            for i in np.flatnonzero((hi >= low) & ~heavy):
                self.counters["exact_heavy_refinements"] += 1
                heavy[i] = exact_event(delta[i], tau, F(1), F(1), bits)
        assert np.all(~heavy | hit)
        return hit, heavy

    def step(self, j, divisor):
        active = np.flatnonzero(self.live)
        count = self.propose(j, active)
        ids, marks, diff, lo, hi = self.refine(j, active)
        stage = dict(level=j, active=active.tolist(), fresh=count, cumulative=len(self.proposed),
                     exact_trials=len(ids), checks=[])
        self.log["attempts"].append(stage)
        for head in active:
            h = int(head)
            hit, heavy = self.classify(h, j, ids, marks, diff[h], lo[h], hi[h])
            rows, hot = ids[hit], heavy[hit]
            first = np.asarray([self.first[h].setdefault(int(i), j) for i in rows], dtype="i8")
            values = decode(self.access.values(rows))
            note = dict(head=h, hits=len(rows), heavy=int(hot.sum()),
                        hit_sha256=digest(rows.astype("<u8")), heavy_sha256=digest(rows[hot].astype("<u8")))
            if divisor == K:
                self.counters["terminal_checks"] += 1
                assert self.log["grid"]["terminal_enabled"] and not hot.any()
                x = terminal(self.rlo[h], self.rhi[h], self.rv, self.grid[h][j], values)
                note.update(passed=True, rms_upper=rounded_up(TERMINAL_RMS_UPPER), terminal=True)
            else:
                self.counters["early_checks"] += 1
                wn = np.exp(np.ldexp(diff[h, heavy].astype(float), -266)/math.sqrt(128))
                known = np.r_[self.rnom[h], wn]
                vh = np.concatenate((self.rv, values[hot]))
                light = values[~hot]
                tau = self.nom[h, j]
                den = known.sum() + tau * len(light)
                x = ((known @ vh + tau * light.sum(axis=0)) / den).astype("<f4")
                wl, wu = np.r_[self.rlo[h], lo[h, heavy]], np.r_[self.rhi[h], hi[h, heavy]]
                gate.logs = prior.allocated_logs(self.levels, True)
                try:
                    cert, anchor = gate.check(j, (self.tlo[h], self.thi[h]), self.b.vmax,
                                              (wl, wu), vh, light, first[~hot], marks[hit][~hot],
                                              x, self.anchors[h])
                except (ArithmeticError, AssertionError, ValueError) as exc:
                    # A convenience certificate outside its checked finite domain
                    # cannot issue. A pre-authorized terminal remains available.
                    note.update(passed=False, unavailable=type(exc).__name__)
                else:
                    self.anchors[h] = anchor
                    note.update(passed=bool(cert["passed"]),
                                rms_upper=float(max(e["ratio_upper"] for e in cert["endpoints"])),
                                D_lower=cert["endpoints"][0]["D"], energy_lower=cert["Q_lower"],
                                residual_upper=cert["arithmetic_residual_upper"],
                                bennett_radius=cert["bennett_radius_upper"])
            self.events.append((j, h, rows, hot, first, x, note["passed"]))
            stage["checks"].append(note)
            if note["passed"]:
                self.stops[h] = j
                self.output[h] = x
                self.live[h] = False
        stage["traffic"] = self.access.receipt()

    def k3(self):
        """Optional K3-only cap on mass of the remaining raw keys."""
        ids = np.asarray(sorted(i for i in self.access.key_rows if 0 < i < self.m), dtype="i8")
        lo, _ = prior.enclose_weights(self.dots(ids), self.origins)
        caps = []
        for h in range(H):
            opened = sum_exact(self.rlo[h]) + sum_exact(lo[h])
            total = mass(self.b.hi[h], self.width)
            unread = total - sum_exact(self.b.hi[h, ids//self.width])
            assert opened > 0 and unread >= 0
            caps.append(rounded_up(unread/(unread+opened)))
        self.log["k3"] = dict(upper=caps, passed=all(F(x) <= F(1, 40) for x in caps))
        self.log["rms_upper"] = [next(c["rms_upper"] for c in self.log["attempts"][j]["checks"]
                                      if c["head"] == h) for h, j in enumerate(self.stops)]

    def finish(self):
        cost = self.access.receipt(hashes=True)
        gap = self.tape.receipt()
        covered = {i // self.width for i in self.access.prefix_rows[0]} if self.width else set()
        count = self.m // self.width if self.width else 0
        if self.log["issued"]:
            assert self.access.prefix_rows[0] == set(map(int, self.proposed))
            assert self.access.prefix_rows[1] <= self.access.prefix_rows[0]
            assert all(i == 0 or i >= self.m or i in self.access.prefix_rows[1]
                       for i in self.access.key_rows)
        self.log.update(traffic=cost, regions=count, regions_without_prefix=count-len(covered),
                        random=gap, joint_plus_source_B=cost["joint_B"] + prior.align(gap["random_bits"]//8),
                        output_sha256=digest(self.output), output_hex=[x.tobytes().hex() for x in self.output])
