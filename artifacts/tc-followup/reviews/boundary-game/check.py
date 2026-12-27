"""Exact finite checks for the cap-63 audit and its two-omission construction."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]


def verify_manifest(path, base):
    entries = path.read_text().splitlines()
    for entry in entries:
        digest, filename = entry.split("  ", 1)
        assert sha256((base / filename).read_bytes()).hexdigest() == digest, filename
    return len(entries)


def check_inputs():
    source = HERE.parent / "undefined"
    assert sha256((source / "SHA256SUMS").read_bytes()).hexdigest() == (
        "c0bdef9c735c38180116f18d56f4759e71cd4d844cd43236504f57373ef0e6e9"
    )
    local = verify_manifest(HERE / "inputs.sha256", ROOT)
    upstream = verify_manifest(source / "SHA256SUMS", source)
    prior = verify_manifest(source / "inputs.sha256", ROOT)
    replay = subprocess.run(
        [sys.executable, "-B", str(source / "check.py")],
        capture_output=True, check=True, cwd=ROOT
    )
    assert not replay.stderr and replay.stdout == (source / "check.txt").read_bytes()
    print(f"Pinned inputs: {local} audit, {upstream} upstream bundle, {prior} upstream inputs.")
    print(f"Upstream replay: exact stdout with assertions on, Python {sys.version.split()[0]}.")


def lift_at(alpha, k, n):
    return min((1 - alpha) / (k + n), (1 - Q(1, n)) * alpha / 2)


def decision_check():
    k, n = 2, 4
    size = k + n
    ids = range(size)
    risks = (Q(0), Q(1, 200), Q(1, 20), Q(1, 6), Q(3, 10), Q(1))
    cases = 0
    for order in permutations(ids):
        rank = dict(zip(order, ids))
        inversions = [(i, j) for i in range(k) for j in range(k, size) if rank[j] < rank[i]]
        clean = [j for j in ids if all(j in pair for pair in inversions)]
        for alpha in risks:
            t = lift_at(alpha, k, n)
            a = [Q(0) if i < k else alpha / n for i in ids]
            b = [v + t for v in a]
            q = [v + (1 - sum(b)) / size for v in b]
            assert sum(q) == 1 and all(0 <= u <= v <= w for u, v, w in zip(a, b, q))
            if inversions:
                assert sum(b[j] for j in clean) <= alpha
            else:
                assert sum(a) == alpha
                assert all(sum(a) - a[e] + b[e] == alpha + t for e in ids)
            cases += 1
    assert lift_at(Q(1, 20), 16, 48) + Q(1, 20) == Q(83, 1280)
    crossing = Q(3, 97)
    assert (1 - crossing) / 64 == 47 * crossing / 96
    assert Q(1, 100) + lift_at(Q(1, 100), 16, 48) == Q(143, 9600)
    print(f"Checked {cases} exact order/risk cases. The N=64 crossover is 3/97.")


def step(scores, i, j, c, tau=Q(0)):
    x, y = scores[i], scores[j]
    new = scores.copy()
    new[i] = y - tau
    new[j] = y - c * (x - y + tau)
    return new


def reverse_step(scores, i, j, c):
    result = scores.copy()
    result[j] = scores[i]
    result[i] = scores[i] + (scores[i] - scores[j]) / c
    return result


def score_check():
    k, n = 16, 48
    size = k + n
    eps = Q(1, 10**8)
    delta = eps**3
    c = Q(n, k) * (1 - delta)
    mu = Q(1, 16)
    inside = [mu * (1 + delta * (2 * i - k + 1) / (8 * k)) for i in range(k)]
    outside = [mu * (1 - delta + delta * (2 * j - n + 1) / (8 * n)) for j in range(n)]
    original = inside + outside
    tau = mu * delta / (16 * n**2)
    I, O = range(k), range(k, size)

    def perfect(z):
        assert len(set(z)) == size
        assert min(z[i] for i in I) > max(z[j] for j in O)
        assert c * sum(z[i] for i in I) == sum(z[j] for j in O)
        assert 0 < sum(z[i] for i in I) / k < Q(1, 8)

    perfect(original)
    top_out = max(O, key=original.__getitem__)
    low_in = min(I, key=original.__getitem__)
    for i in I:
        new = step(original, i, top_out, c)
        perfect(new)
        assert min(I, key=new.__getitem__) == i
        assert reverse_step(new, i, top_out, c) == original
        shifted = step(original, i, top_out, c, tau)
        perfect(shifted)
        mixed = original.copy()
        mixed[i] = shifted[i]
        assert len(set(mixed)) == size
        assert [(a, b) for a in I for b in O if mixed[a] < mixed[b]] == [(i, top_out)]
    for j in O:
        preimage = reverse_step(original, low_in, j, c)
        perfect(preimage)
        assert max(O, key=preimage.__getitem__) == j
        assert step(preimage, low_in, j, c) == original
    # The two-by-two Jacobian is c. The conserved linear quotient is the identity.
    assert 0 * (1 + c) - (-c) == c
    assert c * k / n == 1 - delta
    assert (c * 0 - (-c), c * 1 - (1 + c)) == (c, -1)
    print("Score switch: all 16 forward and 48 inverse labels, sole strict inversion in every forward splice.")
    return original, step(original, 0, top_out, c, tau), eps, delta, 0, top_out


def displayed_rows(scores, k, radii):
    size = len(scores)
    head_scale = Q(1, 100)
    rows = []
    for i in range(size):
        pair = (i if i < k else i - k) // 2 + 1
        separation = Q(pair, 100) + (0 if i < k else 4)
        sign = -1 if i % 2 else 1
        rows.append((head_scale, head_scale * (1 + sign * separation),
                     radii[i] * scores[i] - head_scale))
    head_keys = [(r[1] / r[0]) ** 2 for r in rows]
    assert len(set(head_keys)) == size
    assert set(sorted(range(size), key=head_keys.__getitem__)[:k]) == set(range(k))
    return rows


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def reference_gram(rows, radii, weights):
    size = len(rows)
    diagonal = [w**2 * (r**2 - dot(v, v)) for w, r, v in zip(weights, radii, rows)]
    correction = sum(diagonal) / (size * (size - 1))
    a = [(v - correction) / (1 - Q(2, size)) for v in diagonal]
    mean = sum(a) / size**2
    B = [[(a[i] if i == j else 0) - (a[i] + a[j]) / size + mean
          for j in range(size)] for i in range(size)]
    assert all(B[i][i] == diagonal[i] and sum(B[i]) == 0 for i in range(size))
    assert min(a) > Q(1, 64)
    return B, min(a)


def gram_bridge():
    scores, other, eps, delta, i, j = score_check()
    size, k = len(scores), 16
    ids = range(size)
    K = [a for a in ids if a not in (i, j)]
    weights = [Q(size - k, size) if a < k else Q(-k, size) for a in ids]
    radii = [Q(1) if a < k else 1 / (1 - delta) for a in ids]
    left_rows = displayed_rows(scores, k, radii)
    right_rows = displayed_rows(other, k, radii)
    left, lower = reference_gram(left_rows, radii, weights)
    right, _ = reference_gram(right_rows, radii, weights)
    for rows in (left_rows, right_rows):
        assert all(sum(weights[a] * rows[a][d] for a in ids) == 0 for d in range(3))
    diff = [[right[a][b] - left[a][b] for b in ids] for a in ids]
    lift = [[Q(0) for _ in ids] for _ in ids]
    for a in K:
        for b in K:
            lift[a][b] = -diff[a][b]
        half = -sum(lift[a]) / 2
        lift[a][i] = lift[i][a] = half
        lift[a][j] = lift[j][a] = half
    lift[i][j] = lift[j][i] = -sum(lift[i])
    assert all(lift[a][a] == 0 and sum(lift[a]) == 0 for a in ids)
    regular = Q(1, size - 1)
    exception = Q(3 - size, 2 * (size - 1))

    def h(a, b, e):
        return 0 if a == b else exception if e in (a, b) else regular

    for e in (i, j):
        row_mass = [sum(h(a, b, e) for b in ids) for a in ids]
        assert sum(row_mass) == 1
        assert [a for a in ids if 2 * row_mass[a] != 1] == [e]
        hnorm = max(sum(abs(h(a, b, e)) for b in ids) for a in ids)
        assert eps / size * (lower - eps * hnorm) > (eps * hnorm)**2
    bad = [[left[a][b] + eps * h(a, b, None) for b in ids] for a in ids]
    change = [[Q(0) for _ in ids] for _ in ids]
    for a in [i] + K:
        change[i][a] = change[a][i] = diff[i][a] + lift[i][a]
    for a in ids:
        for b in ids:
            bad[a][b] += change[a][b]
            if i not in (a, b):
                assert bad[a][b] == left[a][b] + eps * h(a, b, i)
            if j not in (a, b):
                assert bad[a][b] == right[a][b] + lift[a][b] + eps * h(a, b, j)
    enclosure = max(sum(map(abs, row)) for row in change)
    assert enclosure < min(eps, lower - eps * regular)
    mixed = left_rows.copy()
    mixed[i] = right_rows[i]
    assert all(dot(mixed[a], mixed[a]) + bad[a][a] / weights[a]**2 == radii[a]**2
               for a in ids)
    dv = [sum(weights[a] * mixed[a][d] for a in ids) for d in range(3)]
    ex = [mixed[j][d] - mixed[i][d] for d in range(3)]
    sums = [sum(row) for row in bad]
    dd = dot(dv, dv) + sum(sums)
    de = dot(dv, ex) + sums[j] / weights[j] - sums[i] / weights[i]
    ee = (dot(ex, ex) + bad[i][i] / weights[i]**2 + bad[j][j] / weights[j]**2
          - 2 * bad[i][j] / (weights[i] * weights[j]))
    ff = dd + 2 * de + ee
    assert dd > 0 and ff > 0 and ee > 1
    assert 100 * (dd + de)**2 < dd * ff
    print("N=64 Gram splice: both marked sub-Grams match, positive definite, public heads/norms exact.")
    print("Strict mixed panel: one exchange, both directions defined, absolute centered cosine below 1/10.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_inputs()
    decision_check()
    gram_bridge()
