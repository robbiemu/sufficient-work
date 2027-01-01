"""Exact replay of cyclic proxy recovery in recover.md, before mask selection.

Bit j encodes the sign (-1)**bit at column j. Count logical scalar probes.
Fixture generation and exhaustive verification use quadratic bit work.
"""


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def mask(n):
    return (1 << n) - 1


def shift(x, p, n):
    """Output bit j is input bit j-p modulo n."""
    p %= n
    return ((x << p) & mask(n)) | (x >> (n-p))


def distance(x, y, n):
    errors = (x ^ y).bit_count()
    return min(errors, n-errors)


def majority(x, n):
    count = x.bit_count()
    require(2*count != n, "tied vote")
    return int(2*count > n)


def recover(n, t, bordered, read):
    levels = (n-1).bit_length()
    k, e = 8*t*levels+1, 32*t*levels
    radius = 2*t + 6*e
    width = 2*radius + 1
    if n <= max(width, k+8*t):
        return None  # Direct scan branch, outside the recovery lemma.

    border = ()
    if bordered:
        border = tuple(read(p, n, 1) for p in range(n)) + (read(n, 0, n+1),)
    base = read(0, 0, n)
    y = {}
    for level in range(levels):
        h = 1 << level
        y[h] = shift(base ^ read(h, 0, n), -h, n)
        if h > 1:
            prev = y[h//2]
            doubled = prev ^ shift(prev, -(h//2), n)
            y[h] ^= majority(y[h] ^ doubled, n) * mask(n)
    if n % 2:
        path = offset = 0
        for h in y:
            if n & h:
                path ^= shift(y[h], -offset, n)
                offset += h
        require(offset == n, "open path")
        y[1] ^= majority(path, n) * mask(n)

    words = []
    for a in range(k):
        b = a * (n//k)
        word = 0  # Start with sign +1 at offset zero.
        for h in y:
            block = (word ^ shift(y[h], -b, n)) & mask(min(h, n-h))
            word |= block << h
        words.append(shift(word, b, n))
    winner = next(i for i, w in enumerate(words)
                  if 2*sum(distance(w, v, n) <= 2*e for v in words) > k)
    z = words[winner]
    columns = base ^ z
    rows = []
    for p in range(n):
        predicted = (columns ^ shift(z, p, n)) & mask(width)
        rows.append(majority(predicted ^ read(p, 0, width), width))
    return z, columns, rows, border, y, words, winner


def audit_anchors(n, t, f, y, words):
    levels = (n-1).bit_length()
    k, e = 8*t*levels+1, 32*t*levels
    require(len(words) == k, "anchor count")
    q = n//k
    early = set()
    late = [0]*k
    for h, observed in y.items():
        bad = observed ^ f ^ shift(f, -h, n)
        require(bad.bit_count() <= 2*t, "derivative orientation")
        for a in range(k):
            starts = shift(bad, -a*q, n) & mask(min(h, n-h))
            if starts and h <= q:
                early.add(a)
            elif starts:
                late[a] += starts.bit_count() * ((n+2*h-1)//(2*h))
    require(4*len(early) < k and sum(late) <= 8*t*levels*k, "edge counts")
    for a, word in enumerate(words):
        truth = f ^ (((f >> (a*q)) & 1) * mask(n))
        require(a in early or (word ^ truth).bit_count() <= late[a], "path bound")
    require(2*sum(distance(w, f, n) <= e for w in words) > k, "good majority")


def replay(n, t, f, edit, bordered=False):
    # Row 0 and row 1 have opposite signs, exercising both treatments of y_1.
    r = [p.bit_count() % 2 for p in range(n)]
    c = sum(((j+1).bit_count() % 2) << j for j in range(n))

    def original(p):
        return (r[p]*mask(n)) ^ c ^ shift(f, p, n)

    def table(p):
        if p == n:
            return edit(p, c)
        return edit(p, original(p)) | ((r[p] if bordered else 0) << n)

    probes = 0

    def read(p, start, count):
        nonlocal probes
        require(0 <= p < n+bordered and 0 <= start < start+count <= n+bordered,
                "probe outside table")
        probes += count
        return (table(p) >> start) & mask(count)

    z, columns, rows, border, y, words, winner = recover(n, t, bordered, read)
    levels = (n-1).bit_length()
    e = 32*t*levels
    radius = 2*t + 6*e
    require(probes == n*(levels+1 + 2*radius+1) + bordered*(2*n+1), "probes")
    require(border == (tuple(r) + (table(n),) if bordered else ()), "border")
    # On even cycles the raw first derivative integrates to the parity twist.
    truth = f if n % 2 else f ^ sum(1 << j for j in range(1, n, 2))
    audit_anchors(n, t, truth, y, words)
    require(distance(z, truth, n) <= 3*e, "winner")
    worst = 0
    for p in range(n):
        raw = table(p) & mask(n)
        require((raw ^ original(p)).bit_count() <= t, "row promise")
        twist = p % 2 if n % 2 == 0 else 0
        require(rows[p] == (r[p] ^ twist), "row sign")
        proxy = (rows[p]*mask(n)) ^ columns ^ shift(z, p, n)
        worst = max(worst, (raw ^ proxy).bit_count())
    require(worst <= radius, "proxy radius")
    return distance(words[0], truth, n), winner, distance(z, truth, n), worst


def hadamard_word(n):
    # Binary shift register. Check the bordered Gram matrix by all cyclic
    # correlations before signing rows/columns and permuting two columns.
    state, f = 1, 0
    for j in range(n):
        f |= (state & 1) << j
        state <<= 1
        if state > n:
            state ^= 0x4443
    require(state == 1 and n-2*f.bit_count() == -1, "border inner product")
    for p in range(1, n):
        require(n-2*(f ^ shift(f, p, n)).bit_count() == -1, "core inner product")
    return f


def test_word(n):
    return sum((j*j % 19 < 7) << j for j in range(n))


def main():
    for n, t in [(1, 0), (4997, 1)]:
        require(recover(n, t, False, None) is None, "scan branch")
    for n in range(2, 10):
        for f in range(1 << n):
            require(replay(n, 0, f, lambda p, x: x) == (0, 0, 0, 0), "clean word")

    # One above the scan cutoff. A qualifying word can exceed E = 416.
    n = 4998
    boundary = replay(n, 1, test_word(n), lambda p, x: x ^ (1 << ((17*p+5) % n)))
    require(boundary == (626, 0, 626, 1252), "boundary")

    n = 8192
    q = n//(8*(n-1).bit_length()+1)

    def corrupt(p, x):
        # Poison the first edge of anchor 0 and a final edge of anchor q.
        if p == 1 or p == n//2:
            return x ^ (1 << (p if p == 1 else p+q))
        return x if (p & (p-1)) == 0 else x ^ (1 << ((29*p) % n))

    even = replay(n, 1, test_word(n), corrupt)
    require(even == (4095, 1, 1, 3), "early and late errors")

    def swap(p, x):
        return x ^ 6 if ((x >> 1) & 3) in (1, 2) else x

    n = 16383
    odd = replay(n, 2, hadamard_word(n), swap, bordered=True)
    require(odd == (8191, 1, 2, 4), "swapped columns")
    print("first errors, winner index, winner errors, worst row errors")
    print("boundary", boundary)
    print("even", even)
    print("bordered Hadamard", odd)


if __name__ == "__main__":
    main()
