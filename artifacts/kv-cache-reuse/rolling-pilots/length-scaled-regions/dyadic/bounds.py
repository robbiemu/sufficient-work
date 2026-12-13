"""Paid live-query bounds. The reader receives one phase and addressed row strings."""
import numpy as np

from calibrate import BASE, PHASE
from dyadic_index import LINE, ROW, align, check, dot_bounds, unpack_codes
from inputs import digest, iv, prior


def coordinates(q, basis, max_k):
    """A proposed binary64 solve is safe even if inaccurate. Price its residual."""
    b = basis.astype(float) / 4096.
    try:
        x = np.linalg.solve(b.T, q.T / np.sqrt(128.)).T
    except np.linalg.LinAlgError:
        x = np.zeros_like(q)
    beta = np.rint(np.clip(x, -32768., 32768.) * 2.**20) * 2.**-20
    check(np.isfinite(beta).all(), "coefficient range")
    lo, hi = iv._inverse_sqrt_bounds(128)
    ylo = iv.down(q * np.where(q < 0, hi, lo))
    yhi = iv.up(q * np.where(q < 0, lo, hi))
    fit_lo, fit_hi = dot_bounds(beta, b.T)
    eps = np.maximum(np.abs(iv.down(ylo - fit_hi)), np.abs(iv.up(yhi - fit_lo)))
    return beta, iv.up(iv.positive_sum_bounds(eps)[1] * max_k)


def residual_norms(beta, phase):
    a, g, pi = (phase[name].astype(float) for name in ("a", "g", "pi"))
    top = np.sum(beta*a / g**2, axis=1)
    bot = np.sum((a/g)**2, axis=1)
    lam = np.clip(np.divide(top, bot, out=np.zeros_like(top), where=bot > 0.), 0., 65536.)
    lam = np.rint(lam * 2.**20) * 2.**-20
    z = lam[:, None] * a
    resid = np.maximum(np.abs(iv.down(beta - iv.up(z))), np.abs(iv.up(beta - iv.down(z))))
    u = iv.norm_bounds(iv.up(resid / g).reshape(4, 4, 32))[1]
    return lam, np.maximum(0., iv.up(u - iv.down(lam[:, None] * pi)))


def cell_error(beta, halfwidth, radii):
    """Bound max w.t over |t| <= 1, ||t|| <= r, with w = abs(beta)*halfwidth."""
    w = iv.up(np.abs(beta)[:, None] * halfwidth[None])
    # Any nonnegative dual multiplier is safe. Choose a useful one without
    # relying on the accuracy or convergence of this bisection.
    lo, hi = np.zeros(w.shape[:2]), w.max(axis=2)
    for _ in range(10):
        p = (lo + hi) / 2.
        size = np.linalg.norm(np.minimum(1., w / np.maximum(p[..., None], 2.**-40)), axis=2)
        lo, hi = np.where(size > radii, p, lo), np.where(size > radii, hi, p)
    eta = np.maximum(hi, 2.**-40)
    t = eta[..., None]
    psi = np.where(w >= t, iv.up(w - .5*t), iv.up(iv.up(w*w) / (2.*t)))
    dual = iv.up(iv.positive_sum_bounds(psi)[1] + iv.up(.5*eta * iv.up(radii*radii)))
    return np.minimum(iv.positive_sum_bounds(w)[1], dual)


def round_cap(x, upper):
    """Round outward to 32 significant bits. Keep *relative* precision at small x."""
    mant, exp = np.frexp(x)
    rounded = (np.ceil if upper else np.floor)(mant * 2.**32)
    y = np.ldexp(rounded, exp - 32)
    check(np.all(y >= x if upper else y <= x), "outward cap")
    return y


class LineBuffer:
    """Retain exactly the blocks fetched by this call, with sorted sparse IDs."""
    def __init__(self):
        self.ids = np.empty(0, dtype="i8")
        self.data = None

    def take(self, source, addresses):
        # A row of source is two native lines, or one packed prefix line.
        requested = np.asarray(addresses, dtype="i8")
        if not len(requested):
            return np.empty((0,) + source.shape[1:], dtype=source.dtype)
        # All controller gathers are monotone. Deduplicate adjacent line
        # numbers directly, including on retained and full dense gathers.
        assert np.all(requested[:-1] <= requested[1:])
        fresh = requested[np.r_[True, requested[1:] != requested[:-1]]]
        if len(self.ids):
            pos = np.searchsorted(self.ids, fresh)
            fresh = fresh[fresh != self.ids[np.minimum(pos, len(self.ids)-1)]]
        if len(fresh):
            incoming = source[fresh]    # only these backing extents enter staging
            if self.data is None:
                self.ids, self.data = fresh, incoming
            else:
                joined = np.concatenate((self.ids, fresh))
                order = np.argsort(joined, kind="stable")
                self.ids = joined[order]
                self.data = np.concatenate((self.data, incoming))[order]
        return self.data[np.searchsorted(self.ids, requested)]


class Access:
    """Raw K/V, phase records and prefix lines share a query-local line cache."""
    def __init__(self, writer):
        self.store = writer
        self.n, self.m = writer.n, writer.m
        self.width, self.page = writer.width, writer.page
        self.key_buffer, self.value_buffer = LineBuffer(), LineBuffer()
        self.prefix_buffers = [LineBuffer(), LineBuffer()]
        self.prefix_rows = [set(), set()]
        self.terms = dict(descriptor=LINE)
        self.norm = 0
        self.key_requests = self.value_requests = 0
        self.code_requests = [0, 0]

    def metadata(self, phase):
        w = self.store
        check(not w.disabled, w.disabled)
        check(w.m > 0 and phase in w.nodes, "no published phase or sealed pages")
        pages = self.m // self.page
        regions = self.m // self.width
        self.norm = LINE
        self.terms.update(shared_bank=BASE.itemsize, phase=PHASE.itemsize,
                          rails=512 * pages, balls=align(4 * pages), nodes=align(16 * regions))
        return (w.base, w.phases[phase], w.rails[:pages], w.balls[:pages],
                w.nodes[phase][:regions], w.max_k, w.max_v)

    @property
    def key_rows(self):
        return self.key_buffer.ids

    @property
    def value_rows(self):
        return self.value_buffer.ids

    def keys(self, ids):
        self.key_requests += len(ids)
        return self.key_buffer.take(self.store.k, ids)

    def values(self, ids):
        self.value_requests += len(ids)
        return self.value_buffer.take(self.store.v, ids)

    def codes(self, t, ids):
        self.code_requests[t] += len(ids)
        self.prefix_rows[t].update(map(int, ids))
        blocks = self.store.stages[t][:self.m].reshape(-1, 4, 32)
        assert np.shares_memory(blocks, self.store.stages[t])
        bought = self.prefix_buffers[t].take(blocks, ids//4)
        return bought[np.arange(len(ids)), ids%4]

    def receipt(self, hashes=False):
        prefix_lines = [b.ids for b in self.prefix_buffers]
        assert all(set(lines) == {i // 4 for i in rows}
                   for lines, rows in zip(prefix_lines, self.prefix_rows))
        terms = dict(self.terms, prefix_1=LINE*len(prefix_lines[0]), prefix_2=LINE*len(prefix_lines[1]),
                     raw_keys=ROW*len(self.key_rows))
        k, v = sum(terms.values()), ROW*len(self.value_rows)
        rec = dict(K_B=k, V_B=v, norm_B=self.norm, joint_B=k+v, K_terms_B=terms,
                   code_rows=list(map(len, self.prefix_rows)), key_rows=len(self.key_rows),
                   value_rows=len(self.value_rows), key_requests=self.key_requests,
                   value_requests=self.value_requests, code_requests=self.code_requests.copy())
        if hashes:
            rec["address_sha256"] = {
                name: digest(np.asarray(sorted(addresses), dtype="<u8"))
                for name, addresses in zip(("K_rows", "V_rows", "code_1_rows", "code_2_rows",
                                             "code_1_lines", "code_2_lines"),
                                            (self.key_rows, self.value_rows, *self.prefix_rows, *prefix_lines))}
        return rec


class Bounds:
    def __init__(self, access, q, origins, phase):
        self.access = access
        base, record, rails, balls, nodes, peak, self.vmax = access.metadata(phase)
        self.bits = base["bits"].astype(int)
        self.beta, self.err = coordinates(q, base["basis"], peak)
        self.origin_lo, self.origin_hi = (x[:, 0] for x in prior.shifts(
            origins[:, None], np.zeros(4, dtype=object)))
        self.low, self.high = (rails[:, t].astype(float) / 64. for t in (0, 1))
        self.size = self.high - self.low
        center = (self.low + self.high) * .5
        a, b = dot_bounds(self.beta, center)
        # First, a common box enclosure. Then intersect its upper end with
        # the four tilted, fixed-template supports for this purchased phase.
        box = dot_bounds(np.abs(self.beta), self.size * .5)[1]
        p = access.page // access.width
        lower = np.repeat(iv.down(a - box), p, axis=1)
        upper = np.repeat(iv.up(b + box), p, axis=1)
        lam, correction = residual_norms(self.beta, record)
        radii, supports = nodes[:, :4].astype(float), nodes[:, 4:].astype(float)
        factor = iv.up(lam[:, None] * supports.T)
        penalty = dot_bounds(correction, radii)[1]
        tilted = iv.up(np.repeat(b, p, axis=1) + iv.up(factor + penalty))
        low_w, high_w = self.weights(lower, np.minimum(upper, tilted))
        self.lo, self.hi = round_cap(low_w, False), round_cap(high_w, True)
        check((self.lo >= 0).all() and (self.hi > 0).all() and
              np.isfinite(self.hi).all(), "nonfinite regional support")
        self.balls = balls.astype(float)
        self.radius = [None, None]

    def weights(self, low, high):
        lower = iv.down(iv.down(low - self.err[:, None]) - self.origin_hi[:, None])
        upper = iv.up(iv.up(high + self.err[:, None]) - self.origin_lo[:, None])
        return iv.exp_bounds(lower, upper)

    def refine(self, ids, t, previous=None):
        raw = self.access.codes(t, ids)
        if t == 0:
            code = unpack_codes(raw, self.bits[0])
        else:
            span = self.bits[1] - self.bits[0]
            code = (previous << span.astype("u1")) | unpack_codes(raw, span)
        step = np.ldexp(self.size, -self.bits[t])
        if self.radius[t] is None:
            self.radius[t] = cell_error(self.beta, step * .5, self.balls[:, t])
        page = ids // self.access.page
        mid = self.low[page] + (code.astype(float) + .5) * step[page]
        lo, hi = dot_bounds(self.beta, mid)
        slack = self.radius[t][:, page]
        lo_w, hi_w = self.weights(iv.down(lo - slack), iv.up(hi + slack))
        return code, lo_w, hi_w
