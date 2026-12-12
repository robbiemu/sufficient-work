"""Optional 1/40 ordinary-mass measurement, after the four outputs have frozen.

Consumes the call's retained lines. No value, new randomness, or complete
population is consulted. This extra pass has linear worst-case work and
does not belong to the expected discovery claim.
"""
from fractions import Fraction as F

import numpy as np

from dyadic_index import check
from inputs import decode, prior
from issue import H, sum_exact, rounded_up


TICKS = 1 << 40
MAX_POOL = 1 << 20


def ticks(caps, prices):
    """TICKS+1 is a sentinel for an infeasible row, never a finite upper bound."""
    check(np.all((caps >= 0) & ~np.isnan(caps)), "invalid mass bound")
    with np.errstate(over="ignore", under="ignore"):
        raw = np.nextafter(caps * prices[:, None], np.inf)
    check(not np.isnan(raw).any(), "invalid mass product")
    return np.ceil(np.minimum(raw, TICKS + 1)).astype(np.int64)


def ranked(cost, budget):
    """Choose a stable prefix, constrained separately for each head."""
    count = cost.shape[1]
    assert count <= MAX_POOL and np.all((cost >= 0) & (cost <= TICKS+1))
    assert np.all((budget >= 0) & (budget < TICKS))
    order = np.argsort(cost.max(axis=0), kind="stable")
    # Even the sum of an entire row of infeasible sentinels is below 2^61.
    prefix = np.cumsum(cost[:, order], axis=1, dtype=np.int64)
    cut = min(np.searchsorted(row, b, side="right") for row, b in zip(prefix, budget))
    take = np.zeros(count, bool)
    take[order[:cut]] = True
    return take


def raw_lower(run, ids):
    if not len(ids):
        return [F(0)] * H
    dots = prior.exact_dots(run.q, decode(run.access.keys(ids)))
    lo, _ = prior.enclose_weights(dots, run.origins)
    return [sum_exact(row) for row in lo]


def select(run):
    """Spend up to a uniform allowance at each cheap screen, then pool what remains."""
    m, width, a = run.m, run.width, run.access
    check(0 < m <= MAX_POOL, "ordinary-mass array range")
    opened = a.key_rows
    seen = np.zeros(run.n, bool)
    seen[opened] = True
    assert seen[0] and seen[m:].all()
    pool = np.flatnonzero(~seen)
    assert len(pool)
    paid = raw_lower(run, opened)
    check(all(x > 0 for x in paid), "zero lower mass")
    prices = np.array([rounded_up(39*TICKS/x) for x in paid])
    check(np.isfinite(prices).all() and (prices > 0).all(), "ordinary-mass price")
    share = (TICKS-1)//len(pool)
    budget = np.full(H, TICKS-1, dtype=np.int64)
    skipped = []
    ids = pool
    cost = ticks(run.b.hi[:, ids // width], prices)
    code = None
    for stage in (0, 1):
        cheap = cost.max(axis=0) <= share
        skipped.append(int(cheap.sum()))
        budget -= cost[:, cheap].sum(axis=1, dtype=np.int64)
        ids, cost = ids[~cheap], cost[:, ~cheap]
        if code is not None:
            code = code[~cheap]
        if len(ids):
            code, _, hi = run.b.refine(ids, stage, code)
            cost = np.minimum(cost, ticks(hi, prices))
    omit = ranked(cost, budget)
    skipped.append(int(omit.sum()))
    used = TICKS - 1 - budget + cost[:, omit].sum(axis=1, dtype=np.int64)
    assert ((0 <= used) & (used < TICKS)).all()
    extra = ids[~omit]
    gained = raw_lower(run, extra)
    assert sum(skipped)+len(extra) == len(pool)
    assert len(a.key_rows)+sum(skipped) == run.n
    # For each row accepted, u <= tick * paid / (39*TICKS).
    # Extra raw keys contribute to the *lower* denominator only.
    upper = []
    for x, y, t in zip(paid, gained, used):
        unread = x * int(t) / (39*TICKS)
        upper.append(rounded_up(unread / (x + y + unread)))
    check(all(F(u) <= F(1, 40) for u in upper), "ordinary-mass threshold")
    return dict(reason="refined", upper=upper, remaining_by_stage=skipped,
                ticks=used.tolist(), price_hex=[x.hex() for x in prices],
                extra_K_rows=len(extra))


def certify(run):
    """Run once after issuance. Keep the original receipt and all sunk lines."""
    a = run.access
    old = run.log["traffic"]
    assert old["K_B"] == a.receipt()["K_B"]
    if run.log["k3"]["passed"]:
        note = dict(reason="initial" if run.log["issued"] else "primary dense",
                    extra_K_rows=0, upper=run.log["k3"]["upper"])
    else:
        try:
            with np.errstate(over="raise", invalid="raise", divide="raise"):
                note = select(run)
        except ArithmeticError as exc:
            a.keys(np.arange(run.n))
            note = dict(reason="mass scan", why=str(exc), upper=[0.]*H,
                        extra_K_rows=run.n-old["key_rows"])
    t = a.receipt(hashes=True)
    assert old["V_B"] == t["V_B"] and old["K_B"] <= t["K_B"]
    assert t["key_rows"] == old["key_rows"] + note["extra_K_rows"]
    assert all(F(x) <= F(1, 40) for x in note["upper"])
    assert run.tape.receipt() == run.log["random"]
    covered = {i//run.width for i in a.prefix_rows[0]}
    covered.update(int(i)//run.width for i in a.key_rows if i < run.m)
    note.update(traffic=t, extra_K_B=t["K_B"]-old["K_B"],
                unopened=run.n-t["key_rows"], whole_skips=run.log["regions"]-len(covered))
    return note
