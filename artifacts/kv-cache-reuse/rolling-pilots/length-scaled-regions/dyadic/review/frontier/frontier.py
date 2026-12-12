"""Independent seal-127 frontier check. Uses only NumPy, Python integers and the pinned receipts."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import isqrt, nextafter
from pathlib import Path
import sys

import numpy as np

W = (4, 8, 16, 32, 64, 128, 256)
M, N = 65152, 65216
FIXED = np.array([0, *range(M, N)])
ROW = 256
S = 1 << 96
C = isqrt((1 << 77) * S**2)  # 2^35 sqrt(128), rounded down in units of 1/S.
PILOTS = Path("artifacts/kv-cache-reuse/rolling-pilots")
GRANTS = PILOTS / "length-scaled-regions/review/grants"
PIN = "e348d6a30af497b02ca9612104510bc8d6a13a9062a2bdb3e7383d511fe92a63"


def digest(data):
    return sha256(data).hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def checked(path, expected):
    assert digest(path.read_bytes()) == expected, path
    return path


def words(u, e, limit):
    """Decode BF16 directly from exponent and significand, in units of 2**-e."""
    assert u.dtype.str == "<u2"
    i = u.astype(np.int64)
    exponent = (i >> 7) & 255
    assert np.all(exponent != 255)
    mantissa = (i & 127) + 128 * (exponent != 0)
    shift = np.maximum(1, exponent) - 134 + e
    assert shift.max() < 32
    right = np.minimum(np.maximum(-shift, 0), 32)
    n = mantissa >> right
    assert np.array_equal(n << right, mantissa)
    val = n << np.maximum(shift, 0)
    assert val.max() < 1 << limit
    return np.where((i >> 15) == 0, val, -val)


def normlog(p, q):
    """Enclose S log(p/q) for q <= p <= 2q by the positive atanh series."""
    assert q <= p <= 2*q
    a, b = S*(p-q), p+q
    zlo, zhi = a//b, -(-a//b)
    sqlo, sqhi = zlo**2//S, -(-zhi**2//S)
    lo, hi = 0, 1
    # True omitted tail <= 9/(4*63*3**63) < 1/S.
    assert 9*S < 4*63*3**63
    for d in range(1, 63, 2):
        lo += (2*zlo)//d
        hi -= (-2*zhi)//d
        zlo, zhi = zlo*sqlo//S, -(-zhi*sqhi//S)
    return lo, hi


LN2 = normlog(2, 1)


def logscaled(x):
    """Enclose 2^35 sqrt(128) log(x) in integer dot units, with x an exact rational."""
    p, q = x.as_integer_ratio()
    assert 0 < p <= q
    k = q.bit_length() - p.bit_length()
    k += (p << k) < q
    a, b = normlog(p << k, q)
    a -= k * LN2[1]
    b = min(b - k * LN2[0], 0)
    assert a <= b
    return a*(C+1)//(S*S), -(-b*C//(S*S))


def endpoints(x):
    return logscaled(nextafter(x, 0.))[0], logscaled(nextafter(x, 1.))[1]


def agree(x, left, right):
    sure = x >= right
    assert np.array_equal(sure, x >= left), "ambiguous comparison"
    return sure


def maskid(mask):
    return digest(np.where(mask)[0].astype("<u4").tobytes())


def original_sample(dot, origin, logs, grant, trace):
    spent = np.zeros(N, bool)
    spent[FIXED] = True
    events = []
    stops = [-1]*4
    upper = np.zeros(4, np.int64)
    for stage, divisor in zip(grant["attempts"], (512, 896, 1280, 1792, 2560)):
        j = stage["j"]
        assert stage["active"] == [s < 0 for s in stops]
        for visit in stage["checks"]:
            h = visit["h"]
            assert stops[h] < 0
            tau = Fraction(grant["paid_D_lo"][h])/divisor
            assert float(tau) == stage["tau"][h]
            assert Fraction(nextafter(float(tau), 0.)) <= tau <= Fraction(nextafter(float(tau), 1.))
            a, b = endpoints(float(tau))
            exact_lo, exact_hi = logscaled(tau)
            assert a <= exact_lo <= exact_hi <= b
            z = dot[:M, h] - origin[h]
            hits = agree(z, logs[:, 0]+a, logs[:, 1]+b)
            heavy = agree(z, a, b)
            heavy[0] = hits[0] = False
            assert np.all(~heavy | hits)
            events.append(dict(h=h, j=j, hit=maskid(hits), heavy=maskid(heavy)))
            spent[:M] |= hits
            if visit["rms_upper"] <= .05:
                assert float(tau) == grant["physical_budget"]["earned_tau"][h]
                stops[h], upper[h] = j, b
        assert ROW * spent.sum() == stage["V_B"]
    assert grant["issued"] and stops == grant["stops"] == [1, 3, 1, 2]
    assert trace["checks"] == events and trace["V_ids"] == maskid(spent)
    assert grant["V_B"] == ROW*spent.sum() == 166656
    return origin + upper, dict(earned_stops=stops, visits=len(events), V_rows=int(spent.sum()),
                                V_ids_sha256=maskid(spent), initial_K_rows=len(FIXED))


def historical_budget(subject, grant, dot, origin, logs):
    frozen = load(subject/"evidence/historical-split-127.json")
    split, = (r for r in load(PILOTS/"split-prefix/actual_22.json") if r["offset"] == 127)
    assert split["common_norm_read_B"] == grant["norm_B"] == 128
    terms = {name: split[name] for name in ("base_B", "directory_B", "checkpoint_directory_B",
                                           "third_B", "fine_B", "rank_B")}
    terms.update(tail_B=split["tail"]*ROW, retained_id_B=0)
    assert terms == frozen["terms"] and all(v % 128 == 0 for v in terms.values())
    k = sum(frozen["terms"].values())
    assert k == grant["baseline_split_K_B"] == split["paid_K_B"] == 3650176
    # Reconstruct the historical quarter-octave union by scaling log(2) itself.
    union = np.zeros(M, bool)
    for h, j in enumerate(split["stops"]):
        lower = -j*LN2[1]*(C+1)//(4*S*S)
        upper = -(j*LN2[0]*C//(4*S*S))
        union |= agree(dot[:M, h]-origin[h], logs[:, 0]+lower, logs[:, 1]+upper)
    assert digest(union.tobytes()) == split["transcript"]["union_sha256"]
    v = ROW*(int(union.sum()) + N-M)
    assert v == grant["baseline_split_V_B"] == split["common_V_B"] == 158208
    return k+v

def norms_floor(x):
    sq = np.sum(x*x, axis=-1)
    return np.fromiter(map(isqrt, sq.flat), dtype=np.int64, count=sq.size).reshape(sq.shape)


def separate(x):
    """Integer directions. Search other rows by minimizing projected differences."""
    n, w, d = x.shape
    assert d == 32 and 4 <= w <= 64 and np.abs(x).max() < 1 << 26
    displacement = x - x.sum(axis=1, keepdims=True)//w
    best = np.zeros((n, w), np.int64)
    loc = np.arange(w)
    for t in range(2, 8):
        assert np.abs(displacement).max() < 1 << 27
        # Products < 2**53, sums < 2**58, differences < 2**59, norm squares < 2**59.
        cross = np.einsum("nid,njd->nij", displacement, x, optimize=False)
        margin = cross.diagonal(axis1=1, axis2=2)[..., None] - cross
        margin[:, loc, loc] = 1 << 60
        competitor = margin.argmin(axis=-1)
        gap = np.take_along_axis(margin, competitor[..., None], axis=-1)[..., 0]
        divisor = norms_floor(displacement) + 1
        best = np.maximum(best, gap//divisor)
        if t < 7:
            other = np.take_along_axis(x, competitor[..., None], axis=1)
            displacement += (x - other - displacement)//t
    assert best.max() < 1 << 30
    return best


def floors(x, q, logu, threshold):
    """Group last, then collapse the four head comparisons to one scalar cutoff per region."""
    dots = np.einsum("rgd,hgd->rhg", x, q, optimize=False)
    qlen = norms_floor(q)
    assert qlen.max() < 1 << 21 and np.abs(dots).max() < 1 << 50
    assert np.abs(threshold).max() < 1 << 53
    result = {}
    for w in W:
        n = len(x)//w
        count = n*w
        y = dots[:count].reshape(n, w, 4, 4)
        marks = logu[:count].reshape(n, w)
        support = y.max(axis=1)

        def price(bound, minimum):
            gate = (bound-threshold).max(axis=1)
            assert gate.max() < 1 << 56
            return np.clip((marks <= gate[:, None]).sum(axis=1), minimum, None)

        if w >= 128:
            result[w] = price(support.sum(axis=2), 1)
            continue
        costs = [price(support.sum(axis=2), min(9, w))]
        # Distances from an omitted point to the hull of all other eligible points.
        dist = np.stack([separate(x[:count, g].reshape(n, w, 32)) for g in range(4)], axis=-1)
        dist.sort(axis=1)
        for c in range(1, min(9, w)):
            rho = dist[:, -(c+1), :]
            bonus = qlen * rho[:, None, :]
            per_id = np.maximum(support[:, None], y+bonus[:, None]).sum(axis=-1)
            per_id.sort(axis=1)
            costs.append(price(per_id[:, c-1], c))
        result[w] = np.min(costs, axis=0)
    return result


def dual(costs, n):
    """Maximize a prefix potential. Every admissible cover costs at least the final potential."""
    minimum = min(costs)
    prefix = [0]
    for end in range(minimum, n+1, minimum):
        ways = [(prefix[(end-w)//minimum] + int(layer[end//w-1]), w)
                for w, layer in costs.items() if end % w == 0]
        prefix.append(min(ways)[0])
    # Check every interval inequality, independent of the choice of a cover.
    for w, layer in costs.items():
        assert len(layer) == n//w
        assert np.all(np.diff(prefix[::w//minimum]) <= layer)
    # Backtrack a cover attaining this relaxation, favoring smaller nodes on ties.
    end, total = n, 0
    taken = dict.fromkeys(costs, 0)
    while end:
        w = next(w for w, layer in costs.items() if end % w == 0 and
                 prefix[end//minimum] - prefix[(end-w)//minimum] == layer[end//w-1])
        taken[w] += 1
        total += int(costs[w][end//w-1])
        end -= w
    assert total == prefix[-1] and sum(w*t for w, t in taken.items()) == n
    return total, taken, prefix


def tiny():
    # Enumerate all nonempty dictionaries for a four-dimensional simplex in each group.
    # Exact distance from a missed vertex to the hull of c others is 12*sqrt(1+1/c).
    x = np.zeros((4, 4, 32), dtype=np.int64)
    for i in range(4):
        x[i, :, i] = 12
    q = np.zeros_like(x)
    for h in range(4):
        q[h, :, h] = 5
    d = separate(x[:, 0][None])[0]
    assert (d > 0).all() and ((3*d*d) <= 4*12**2).all()
    for c in (1, 2, 3, 4):
        for p in combinations(range(4), c):
            r = np.sort(d)[-(c+1)] if c < 4 else 0
            assert int(c*r*r) <= (c+1)*12**2
            # Check every order statistic against exact squared comparisons.
            for h in range(4):
                by_id = sorted(4*max(60, 60*(j == h) + 5*int(r)) for j in range(4))
                excess = max(0, by_id[c-1] - 240*(h in p))
                assert c*excess**2 <= (c+1)*240**2 if c < 4 else excess == 0
    x[0] = x[1]
    assert np.all(separate(x[:, 0][None])[0, :2] == 0)
    # Scope check. Independent left faces of two cube projections use six IDs in total.
    # Increasing the projection coordinate costs 12 in either group, so B = 12+12.
    # Using that union size as if the IDs were common would give a false lower bound.
    cube = np.zeros((1, 8, 32), dtype=np.int64)
    cube[0, :, :3] = 12 * ((np.arange(8)[:, None] >> np.arange(3)) & 1)
    proj = cube[0, :, :2]
    assert np.any(proj == 0, axis=1).sum() == 6
    rho = np.sort(separate(cube)[0])[-7]
    assert 0 < rho <= 12
    sixth = np.sort(np.maximum(12, proj+rho).sum(axis=1))[5]
    assert sixth > 24
    # A dyadic interval cover with an incomplete final root.
    assert dual({4: [2, 3, 1, 1, 2], 8: [1, 5], 16: [7]}, 20)[0] == 5
    return True


def summarize(layers):
    data = b"".join(layers[w].astype("<u4").tobytes() for w in W)
    totals = [dual({w: layers[w] for w in W if w <= cap}, M)[0] for cap in W]
    rows, counts, prefix = dual(layers, M)
    assert rows == totals[-1]
    return dict(rows_by_maximum_width=totals, costs_sha256=digest(data),
                potential_sha256=digest(np.array(prefix, dtype="<i4").tobytes()),
                tight_cover_nodes_by_width=counts, intervals_checked=sum(map(len, layers.values())))

def main(args):
    prior = load(checked(args.receipt, PIN))
    for name, expected in prior["pins"].items():
        checked(args.subject/name, expected)
    split_ref = PILOTS/"split-prefix/actual_22.json"
    for path in (GRANTS/"captured64.json", GRANTS/"fixed64.json", split_ref):
        checked(path, prior["repo_sha256"][str(path)])
    grant, = (r for r in load(GRANTS/"fixed64.json")["results"]
              if (r["offset"], r["grid"], r["arm"]) == (127, "mass-sparse", "sink:0:16"))
    trace, = (r for r in load(GRANTS/"captured64.json") if r["array"] == "65216_65_mass-sparse")
    assert grant["pool"] == M and grant["visible"] == N
    with np.load(checked(args.archive, prior["npz_sha256"]), allow_pickle=False) as z:
        assert z["query_positions"][127]+1 == N
        q = words(z["q"][127, :4], 14, 18)
        k = words(z["k"][:N, 0], 21, 26)
    tape = np.load(args.tape, allow_pickle=False)
    assert tape.shape == (M,) and tape.dtype.str == "<f8"
    assert digest(tape.tobytes()) == prior["tape_sha256"]
    assert np.all((0 < tape) & (tape < 1))
    dots = np.einsum("rd,hd->rh", k, q, optimize=False)
    origin = dots[FIXED].max(axis=0)
    assert FIXED[dots[FIXED].argmax(axis=0)].tolist() == grant["origin_rows"]
    assert np.array_equal(origin, dots.max(axis=0))
    logs = np.array([endpoints(u) for u in tape], np.int64)
    assert logs[:, 1].max() <= 0 and logs[:, 0].min() > -(1 << 53)
    cuts, sample = original_sample(dots, origin, logs, grant, trace)
    split = historical_budget(args.subject, grant, dots, origin, logs)
    base = ROW*(sample["initial_K_rows"] + sample["V_rows"])
    assert split == 3808384 and base == 183296
    k[0] = k[1]
    logs[0, 1] = 1 << 60  # remove the sink from proposal billing
    layers = {}
    contiguous = np.arange(128).reshape(4, 32)
    rotary = np.array([[16*g+i+64*j for i in range(16) for j in (0, 1)] for g in range(4)])
    for name, order in [("rotary_pairs", rotary), ("contiguous", contiguous)]:
        assert sorted(order.flat) == list(range(128))
        layers[name] = floors(k[:M, order], q[:, order], logs[:, 1], cuts)
    layers["vary_order"] = {w: np.fmin(layers["rotary_pairs"][w], layers["contiguous"][w]) for w in W}
    summary = {k: summarize(v) for k, v in layers.items()}
    rows = summary["vary_order"]["rows_by_maximum_width"][-1]
    result = dict(reviewed_receipt_sha256=PIN, archive_sha256=prior["npz_sha256"],
                  tape_raw_sha256=prior["tape_sha256"], sample=sample,
                  layouts=summary, split_B=split, base_B=base, distinct_sealed_floor=rows,
                  additional_rows_strict_win_limit=(split-base-1)//ROW,
                  joint_floor_B=base+ROW*rows, beyond_split_B=base+ROW*rows-split,
                  python=sys.version.split()[0], numpy=np.__version__, fixtures=tiny())
    print(json.dumps(result, indent=2, sort_keys=True))
    for name, s in summary.items():
        for key in ("costs_sha256", "rows_by_maximum_width"):
            assert s[key] == prior["variable"][name][key], (name, key)
    assert rows == 14734 and result["beyond_split_B"] == 146816


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    p = ArgumentParser(description=__doc__)
    for name in ("receipt", "archive", "tape", "subject"):
        p.add_argument("--"+name, required=True, type=Path)
    main(p.parse_args())
