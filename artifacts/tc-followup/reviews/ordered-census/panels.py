"""Reconstruct independent integer prefix tables from the archived components."""
from fractions import Fraction
import gzip
from itertools import combinations, product
import json
from pathlib import Path

X = Path(__file__).resolve().parents[2]
SRC = X / 'selection'
ROWS = range(64)
VIEWS = [q for k in range(1, 5) for q in combinations(range(64, 68), k)]


def sources():
    for name, index, loss in product(('challenge', 'easy', 'hellaswag', 'openbook'),
                                     range(8), ('letter', 'text')):
        task = f'{name}{index}-{loss}'
        yield 'primary', task, 6, 'grams/' + task, 'energy-primary', task
    for model, depth in [('70', 6), ('160', 12)]:
        for name, index in product(('common', 'quartz', 'wiki', 'program'), range(4)):
            key = name + str(index)
            task = model + '-' + key
            yield ('extra' if index == 0 else 'paired'), task, depth, 'transfer/' + task, 'energy-' + model, key
        for key in ('bool', 'math', 'extract', 'same'):
            task = model + '-' + key
            yield 'paired', task, depth, 'fresh/' + task + '-reference-reference', 'fresh-' + model, key


def positive(rows):
    """Strict certificate by Schur elimination with downward diagonal padding."""
    a = [row[:] for row in rows]
    for i, pivot in enumerate(a):
        p = pivot[i]
        assert p > 0
        m = len(a) - i - 1
        for j in range(i + 1, len(a)):
            z, r = pivot[j], a[j]
            for k in range(j, len(a)):
                r[k] -= z * pivot[k] // p
            # Exact Schur complement minus this symmetric integer lower bound
            # has diagonal above m-1 and all off-diagonal magnitudes below one.
            r[j] -= m


def unpack(xs):
    assert len(xs) == 68 * 69 // 2
    a = [[0] * 68 for _ in range(68)]
    for i in range(68):
        for j in range(i, 68):
            num, den = xs[i * (137-i) // 2 + j - i].as_integer_ratio()
            scale, rem = divmod(1 << 192, den)
            assert rem == 0
            a[i][j] = a[j][i] = num * scale
    positive(a)
    return a


def prefixes(task, depth, source):
    raw = json.loads(gzip.decompress((SRC / (source + '.json.gz')).read_bytes()))
    assert raw['ids'] == list(range(68))
    if source.startswith('grams/'):
        assert raw['key'] + '-' + raw['loss'] == task
    else:
        assert raw['model'] + '-' + raw['key'] == task
    stages = [['head']] + [[f'attn{i}', f'mlp{i}'] for i in reversed(range(depth))]
    stages[1].append('final')
    stages[-1].append('embedding')
    labels = [z for group in stages for z in group]
    assert sorted(labels) == sorted(raw['groups'])
    g = dict(zip(raw['groups'], map(unpack, raw['grams']), strict=True))
    totals = []
    for stage in stages:
        add = [g[label] for label in stage] + totals[-1:]
        totals.append([list(map(sum, zip(*rows))) for rows in zip(*add)])
    return totals


def data(grams, view):
    energy = [sum(g[i][j] for i in view for j in view) for g in grams]
    assert energy[0] > 0 and all(a < b for a, b in zip(energy, energy[1:]))
    rows = [[(sum(g[j][i] for j in view), g[i][i]) for g in grams] for i in ROWS]
    return energy, rows


def rank_keys(energy, rows):
    """Give every bound a common ordinal, preserving strict and open ties."""
    lower, upper, scores = [], [], []
    for i, row in enumerate(rows):
        lo, hi = [], []
        for (a, d), q in zip(row, energy, strict=True):
            v = energy[-1] - q
            assert d > 0 and a*a <= d*q
            if v:
                lo.append((-Fraction(min(a, 0)**2 + d*v, d), int(a >= 0), -i))
                hi.append((Fraction(max(a, 0)**2 + d*v, d), -int(a <= 0), -i))
            else:
                score = Fraction(a * abs(a), d)
                scores.append(score)
                lo.append((score, 0, -i))
                hi.append(lo[-1])
        assert lo == sorted(lo) and hi == sorted(hi, reverse=True)
        lower.append(lo)
        upper.append(hi)
    keys = sorted(t for r in lower + upper for t in r)
    rank = {t: j for j, t in enumerate(keys)}
    def convert(table):
        return [[rank[t] for t in r] for r in table]
    order = sorted(range(len(rows)), key=lambda i: (-scores[i], i))
    return convert(lower), convert(upper), order, scores
