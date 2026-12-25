"""Independent C2 short continuation check. Run with scripts on PYTHONPATH."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from random import Random

import numpy as np

import exact_tc_c2_contracted as candidate
import tc_tail_native as native


def solve(a, b):
    # Solve H[J,J] * error[J] = -H[J,P] * error[P] by rational row operations.
    rows = [r + [s] for r, s in zip(a, b, strict=True)]
    for i in range(len(rows)):
        p = rows[i][i]
        assert p > 0
        rows[i] = [v / p for v in rows[i]]
        for k in range(len(rows)):
            if k != i:
                rows[k] = [v - rows[k][i] * t for v, t in zip(rows[k], rows[i], strict=True)]
    return [r[-1] for r in rows]


def reference(x, raw, prefix):
    d = len(x[0])
    cols = list(zip(*[[Q(float(t)) for t in r] for r in x], strict=True))
    # Work directly in the original units, without a dyadic lift.
    damping = sum(t*t for col in cols for t in col)/(50*d)
    h = [[sum(s*t for s, t in zip(a, b, strict=True)) + (damping if i == j else 0)
          for j, b in enumerate(cols)] for i, a in enumerate(cols)]
    codes = []
    scores = []
    for weights, q in zip(raw, prefix.tolist(), strict=True):
        v = [Q(float(t)) for t in weights]
        peak = max(map(abs, v)) or 1
        u = [3*t / peak for t in v]
        row = []
        for j in range(len(q), d):
            rhs = [sum(h[k][i]*(u[i]-q[i]) for i in range(j)) for k in range(j, d)]
            score = u[j] + solve([r[j:] for r in h[j:]], rhs)[0]
            q.append(min(range(-3, 4), key=lambda t: (abs(t-score), t % 2)))
            row.append(score)
        codes.append(q)
        scores.append(row)
    return np.array(codes, np.int8), scores


def counts(n, d, m, p):
    # Count actual loop trip counts, including the two signed limb products.
    w = d-p
    count = dict(input_lifts=n*d+m*d, prefix_codes=m*p, energy_terms=n*d,
                 gram_terms=0, gram_scales=0, update_muls=0, update_divisions=0,
                 weight_muls=m*p, residual_muls=m*p, frozen_terms=0,
                 contraction_terms=0, score_muls=0, round_divisions=0)
    for j in range(p, d):
        count['gram_terms'] += n*(j+1)
        count['gram_scales'] += m + j-p+1
        count['frozen_terms'] += 2*m*p
        for i in range(p, j):
            count['update_muls'] += 2*(m+i-p+1)
            count['update_divisions'] += m+i-p+1
        count['weight_muls'] += m
        count['residual_muls'] += m*(j+1<d)
        count['contraction_terms'] += m*(j-p)
        count['score_muls'] += 2*m
        count['round_divisions'] += m
    assert 1 <= w <= 4
    return count


def check(lib, x, raw, prefix, truth, scores, stats):
    n, d = x.shape
    m, p = prefix.shape
    before = [a.tobytes() for a in (x, raw, prefix)]
    charge = counts(n, d, m, p)
    cap = sum(charge.values())
    expected = [t for row in scores for t in row[p:]]
    observed = []
    orig = candidate.direct._round

    def observe(num, den):
        assert den > 0
        observed.append(Q(num, den))
        return orig(num, den)

    candidate.direct._round = observe
    try:
        got, info = candidate.repair(lib, x, raw, prefix, cap)
    finally:
        candidate.direct._round = orig
    assert observed == expected and np.array_equal(got, truth)
    assert info['counts'] == charge and info['work'] == cap == info['cap']
    assert info['scratch_bytes'] == 8*n*d+8*m*d+16*d
    w = d-p
    assert info['output_bytes'] == 8+8*m*(w+1)+16*(1+w*(w+1)//2+2*m*w)
    assert before == [a.tobytes() for a in (x, raw, prefix)]
    try:
        candidate.repair(None, x, raw, prefix, cap-1)
    except RuntimeError as exc:
        assert str(exc) == 'contracted repair exceeds budget'
    else:
        raise AssertionError('cap stop missing')
    stats.update(calls=1, codes=len(observed), cap_stops=1,
                 halves=sum(t.denominator == 2 for t in observed),
                 clips=sum(abs(t) >= Q(7, 2) for t in observed))
    for field in ('energy_bits', 'initial_bits', 'pivot_bits', 'update_bits', 'score_bits'):
        stats[field] = max(stats[field], info[field])


def banks(seed):
    # Including both neighbors of 1/2, 3/2 and 5/2 on each side of zero.
    bracket = lambda v: [np.nextafter(np.float32(v), np.float32(a)) for a in (-np.inf, v, np.inf)]
    yield [[0, 1, 0, 0]], [[6, s*v, 0, 0] for s in (-1, 1) for k in (1, 3, 5)
                             for v in bracket(k)]
    yield [[3, 1]], [[s*v, s*180] for s in (-1, 1) for v in bracket(169)] + [[-169, 180], [169, -180]]
    yield [[9, 1, 1, -1, 1]], [[s*v, s*2700, s, -s, s] for s in (-1, 1)
                                for v in bracket(2483)]
    tiny = 2.**-149
    yield [[tiny, -tiny, 0., -0., -(2.**-126)]], [[tiny, 0., 2.**-126, -tiny, -0.], [0]*5]
    large, high = 2**52-2**28, 2**31-2**7
    yield [[large, -large, large, large, -large, large], [3, -1, 2, -3, -4, 1]], [
        [high, -high, 1, high//2, 0, -high], [high//2, high//3, 1, -1, high, 0]]
    rng = Random(seed)
    for d in range(1, 9):
        for n in (1, 2, 5):
            def rand():
                return rng.randint(-15, 15) * 2.**rng.randint(-5, 5)
            x = [[rand() for _ in range(d)] for _ in range(n)]
            x[0][0] = -3
            raw = [[rand() for _ in range(d)] for _ in range(4)] + [[0]*d]
            yield x, raw


def guards(lib):
    x = np.array([[3, 1]], np.float32)
    b = np.array([[169, 180]], np.float32)
    pre = np.array([[3]], np.int8)
    guarded = 0
    def reject(a=x, y=b, q=pre, cap=10000, timeout=5, kind=ValueError):
        nonlocal guarded
        try:
            candidate.repair(lib, a, y, q, cap, timeout=timeout)
        except kind:
            guarded += 1
        else:
            raise AssertionError('malformed input accepted')

    for v in (np.inf, -np.inf, np.nan):
        reject(a=np.array([[v, 1]], np.float32))
        reject(y=np.array([[v, 180]], np.float32))
    for v in (-128, -4, 4, 127):
        reject(q=np.array([[v]], np.int8))
    for a in (x.astype('f8'), x.astype(x.dtype.newbyteorder('S')), x[:, ::-1], x.ravel(),
              np.zeros_like(x), np.ones((0, 2), 'f4'), np.ones((1025, 2), 'f4'),
              np.array([[2**52, 1]], 'f4'), np.array([[2**51, .5]], 'f4')):
        reject(a=a)
    for y in (b.astype('f8'), b[:, ::-1], np.ones((2, 2), 'f4'), np.array([[-2**31, 1]], 'f4'),
              np.array([[2**30, .5]], 'f4')):
        reject(y=y)
    for q in (pre.astype('i4'), np.ones((1, 2), 'i1'), np.ones((1, 3), 'i1'), np.ones((0, 1), 'i1')):
        reject(q=q)
    reject(a=np.ones((1, 6), 'f4'), y=np.ones((1, 6), 'f4'))
    for cap in (True, -1, float('inf')):
        reject(cap=cap)
    for timeout in (-1, False, float('nan'), float('inf')):
        reject(timeout=timeout)
    reject(timeout=1e-300, kind=TimeoutError)
    wrong, _ = candidate.repair(lib, x, b, np.array([[2]], np.int8), 1000)
    right, _ = candidate.repair(lib, x, b, pre, 1000)
    assert right.tolist() == [[3, 2]] and wrong.tolist() == [[2, 3]]
    return guarded


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lib', required=True)
    lib = native.load(parser.parse_args().lib)
    if not __debug__:
        parser.error('enable assertions')
    stats = Counter()
    for xx, bb in banks(620311):
        x, raw = np.asarray(xx, np.float32), np.asarray(bb, np.float32)
        m, d = raw.shape
        ref, scores = reference(x, raw, np.empty((m, 0), np.int8))
        stats['banks'] += 1
        if stats['banks'] in (2, 3):
            # At d=5 the final three unrounded coordinates affect this half.
            assert [r[1] for r in ref[:6].tolist()] == [-2, -2, -3, 2, 2, 3]
            assert scores[1][1] == -Q(5, 2) and scores[4][1] == Q(5, 2)
        for w in range(1, min(4, d)+1):
            check(lib, x, raw, np.ascontiguousarray(ref[:, :d-w]), ref, scores, stats)
    stats['guard_stops'] = guards(lib)
    gates = []
    for w in range(1, 5):
        detail = candidate.estimate(248, 896, 16, 896-w)
        assert detail['counts'] == counts(248, 896, 16, 896-w)
        gates.append((w, detail['direct_work'], detail['work']))
    source = {Path(mod.__file__).name: sha256(Path(mod.__file__).read_bytes()).hexdigest()
              for mod in (candidate, native, candidate.direct)}
    source['tc_tail.cpp'] = sha256(Path(native.__file__).with_name('tc_tail.cpp').read_bytes()).hexdigest()
    print(json.dumps(dict(stats, seed=620311, width_direct_contracted=gates, sources=source), sort_keys=True))


if __name__ == '__main__':
    main()
