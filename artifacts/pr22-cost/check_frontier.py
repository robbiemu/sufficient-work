"""Independently check every inclusive budget knot of an exact loss frontier."""

from heapq import merge
from itertools import product, zip_longest


POLL_INTERVAL = 4096


class _Limit(Exception):
    pass


class _Work:
    def __init__(self, point_limit, expansion_limit, poll):
        self.point_limit = point_limit
        self.expansion_limit = expansion_limit
        self.poll = poll
        self.expansions = 0
        self.peak_points = 0

    def expand(self, count):
        if self.expansions + count > self.expansion_limit:
            raise _Limit("expansion_limit")
        self.expansions += count

    def retain(self, count):
        if count > self.point_limit:
            raise _Limit("point_limit")
        self.peak_points = max(self.peak_points, count)

    def checkpoint(self, index):
        if self.poll is not None and index % POLL_INTERVAL == 0:
            self.poll()


def _nonnegative_int(value):
    return type(value) is int and value >= 0


def _separate(table):
    second = first = mask = 0
    free = []
    for i, (zero, one) in enumerate(table):
        a = (zero[1], zero[0], 0)
        b = (one[1], one[0], 1 << i)
        if a[0] <= b[0] and a[1:] < b[1:]:
            keep = a
        elif b[0] <= a[0] and b[1:] < a[1:]:
            keep = b
        else:
            free.append((a, b))
            continue
        second += keep[0]
        first += keep[1]
        mask += keep[2]
    return (second, first, mask), free


def _improvements(sorted_points, work):
    # Sorting by (second, first, mask) visits the best key at each budget first.
    best = None
    for i, point in enumerate(sorted_points):
        work.checkpoint(i)
        key = point[1:]
        if best is None or key < best:
            best = key
            yield point


def _enumerate(fixed, free, work):
    size = 1 << len(free)
    work.expand(size)
    work.retain(size)
    points = []
    for i, choices in enumerate(product(*free)):
        work.checkpoint(i)
        second, first, mask = fixed
        for b, a, bit in choices:
            second += b
            first += a
            mask += bit
        points.append((second, first, mask))
    points.sort()
    kept = 0
    for point in _improvements(points, work):
        points[kept] = point
        kept += 1
    del points[kept:]
    return points


def _translate(points, option):
    second, first, bit = option
    for b, a, mask in points:
        yield b + second, a + first, mask + bit


def _dynamic(fixed, free, work):
    work.retain(1)
    points = [fixed]
    for a, b in free:
        # A common completion adds the same losses and disjoint mask bits to
        # both prefixes. Every discarded prefix is therefore replaceable.
        held = len(points)
        work.expand(2 * held)
        candidates = merge(_translate(points, a), _translate(points, b))
        extended = []
        for point in _improvements(candidates, work):
            work.retain(held + len(extended) + 1)
            extended.append(point)
        points = extended
    return points


def check(table, curve, *, point_limit=1_000_000, expansion_limit=50_000_000,
          enumeration_limit=12, poll=None):
    """Check oracle [tile][option][task] losses and [second, first, mask] knots.

    Only a complete match returns ok=True. A missing curve or resource limit
    returns status='unknown'. The first unequal knot is reported on mismatch.
    The point cap covers materialized search lists. Expansions charge all
    candidates of each started stage. The optional poll can interrupt work.
    """
    for name, limit in (("point_limit", point_limit), ("expansion_limit", expansion_limit),
                        ("enumeration_limit", enumeration_limit)):
        if not _nonnegative_int(limit):
            raise ValueError(f"{name} must be a nonnegative integer")
    if not isinstance(table, (list, tuple)):
        return dict(ok=False, status="invalid", reason="table_shape")
    for i, tile in enumerate(table):
        if not isinstance(tile, (list, tuple)) or len(tile) != 2 or any(
            not isinstance(option, (list, tuple)) or len(option) != 2 or
            not all(_nonnegative_int(loss) for loss in option) for option in tile
        ):
            return dict(ok=False, status="invalid", reason="tile_shape_or_loss", tile=i)
    if curve is None:
        return dict(ok=False, status="unknown", reason="missing_curve")
    if not isinstance(curve, (list, tuple)):
        return dict(ok=False, status="invalid", reason="curve_shape")
    for i, knot in enumerate(curve):
        if not isinstance(knot, (list, tuple)) or len(knot) != 3 or not all(
            _nonnegative_int(value) for value in knot
        ) or knot[2].bit_length() > len(table):
            return dict(ok=False, status="invalid", reason="knot_shape_or_value", index=i)

    result = dict(ok=False, tiles=len(table), reported_knots=len(curve))
    work = _Work(point_limit, expansion_limit, poll)
    try:
        fixed, free = _separate(table)
        conflicts = len(free)
        enumerate_masks = (conflicts <= enumeration_limit and
                           (1 << conflicts) <= min(point_limit, expansion_limit))
        result.update(conflicts=conflicts, method="enumeration" if enumerate_masks else "dynamic")
        expected = _enumerate(fixed, free, work) if enumerate_masks else _dynamic(fixed, free, work)
        result["expected_knots"] = len(expected)
        for i, (want, got) in enumerate(zip_longest(expected, curve)):
            work.checkpoint(i)
            if want is None or got is None or want != tuple(got):
                result.update(status="mismatch", index=i, expected=want, reported=got)
                break
        else:
            result.update(ok=True, status="verified")
    except _Limit as error:
        result.update(status="unknown", reason=error.args[0])
    except MemoryError:
        result.update(status="unknown", reason="memory_error")
    result.update(expansions=work.expansions, peak_points=work.peak_points)
    return result
