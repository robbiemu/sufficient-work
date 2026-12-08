import numpy as np

import paid

D, PAGE, ROW, LINE, BAND = paid.D, paid.PAGE, paid.ROW, paid.LINE, paid.BAND
assert (D, PAGE, ROW, LINE, BAND) == (128, 128, 256, 128, 8)
assert 16 * D * PAGE // 8 == 32768 < 2**16
producer = paid.old.load_producer(paid.P)
rng = np.random.default_rng(2037)
n = 6 * PAGE
words = np.empty((n, D), dtype="<u2")
words[:PAGE] = 0x3F80                 # all empty rank records
words[PAGE:2*PAGE:2] = 0x0000         # the two signed zero ordinals
words[PAGE+1:2*PAGE:2] = 0x8000
edge = np.array([
    0x0000, 0x8000, 0x0001, 0x8001, 0x007F, 0x807F, 0x0080, 0x8080,
    0x7F7F, 0xFF7F, 0x3F80, 0xBF80, 0x3F00, 0xBF00, 0x3E80, 0xBE80,
], dtype="<u2")
words[2*PAGE:3*PAGE] = np.resize(edge, (PAGE, D)).T
ordinals = np.arange(0x0080, 0xFF80, dtype=np.uint16)
finite = ordinals ^ np.where(ordinals < 0x8000, np.uint16(0xFFFF), np.uint16(0x8000))
words[3*PAGE:] = rng.choice(finite, size=(3*PAGE, D))
encoded = np.full((n, D), 0x3F80, dtype="<u2")
q32 = rng.standard_normal((4, D)).astype(np.float32)
queries = paid.prior.decode((q32.view(np.uint32) >> 16).astype(np.uint16))
queries[-1] = 0
writer = paid.SplitWriter(producer)
previous = 0
for stop in (3 * PAGE, 4 * PAGE, n):
    assert stop > previous
    stage = writer.advance(words, encoded, stop)
    previous = stop
    print("publish", stop, stage["added_directory_B"], stage["index_and_backing_B"])
reader = paid.SplitReader(writer, queries)
catalogue = paid.prior.decode(finite)
assert np.all(catalogue[:-1] <= catalogue[1:])
starts, ends = [], []
different_hi_roundings = 0

def compare_float_exact(value, integer):
    # Exact comparison of a binary64 value with an integer times 2^-266 / sqrt(D).
    value = float(value)
    integer = int(integer)
    if value == integer == 0:
        return 0
    if value <= 0 <= integer:
        return -1
    if integer <= 0 <= value:
        return 1
    a, b = abs(value).as_integer_ratio()
    lhs = D * a*a << 532
    rhs = integer*integer*b*b
    return ((lhs > rhs) - (lhs < rhs)) * (1 if value > 0 else -1)

def encloses(bound, exact, sign):
    return all(sign * compare_float_exact(value, dot) >= 0
               for value, dot in zip(np.ravel(bound), np.ravel(exact)))

crossings = 0
for pg, base in enumerate(writer.offsets[:-1]):
    q0, q1 = pg * PAGE, (pg + 1) * PAGE
    keys = words[q0:q1]
    blob = producer.encode(keys)
    bb, bl = blob[:paid.HEADER_B], blob[paid.HEADER_B:]
    exact_low, exact_high, codes = producer.boxes(bb, bl)
    coarse_low, coarse_high, coarse_codes = reader.base_boxes(pg)
    raw = paid.prior.decode(keys)
    assert np.array_equal(coarse_codes, codes >> 1)
    assert np.all(coarse_low <= exact_low) and np.all(coarse_high >= exact_high)
    dx_lo, dx_hi = paid.prior.scores(queries, raw)
    dots = next(paid.prior.exact_dots(queries, raw))[1]
    different_hi_roundings += np.count_nonzero(reader.upper[:, q0:q1] < dx_hi)
    assert encloses(reader.lower[:, q0:q1], dots, -1)
    assert encloses(reader.upper[:, q0:q1], dots, 1)
    # Enumerate the finite BF16 words in numeric order, retaining two zero words.
    first = np.searchsorted(catalogue, exact_low, side="left")
    last = np.searchsorted(catalogue, exact_high, side="right") - 1
    sizes = np.array([(sum(int(x).bit_length() for x in row) + 7)//8
                      for row in last - first], dtype=np.int64)
    assert np.all(sizes <= ROW)
    relative = np.r_[0, np.cumsum(sizes)]
    from_bytes = np.frombuffer(writer.locators,dtype="<u2")[q0//BAND:q1//BAND]
    assert np.array_equal(from_bytes, relative[:-1:BAND])
    assert writer.offsets[pg+1] == base + paid.old.ceil_line(relative[-1])
    starts.extend(base + relative[:-1])
    ends.extend(base + relative[1:])
    for band in range(q0//BAND, q1//BAND):
        ell, high, c, _ = reader.third_boxes(band)
        at = band * BAND - q0
        loc = slice(at, at + BAND)
        assert np.array_equal(ell, exact_low[loc])
        assert np.array_equal(high, exact_high[loc])
        assert np.array_equal(c, codes[loc])
        for i in range(band*BAND, (band+1)*BAND):
            cap3 = reader.depth_bound(i, 3)
            cap4 = reader.depth_bound(i, 4)
            assert np.all(reader.upper[:,i] >= cap3)
            assert np.all(cap3 >= cap4)
            assert encloses(cap4, dots[:,i-q0], 1)

ids = np.r_[rng.permutation(n), 0, 7, 8, 127, 128, 255, 256, 511, 512, n-1]
check_reader = paid.SplitReader(writer, queries)
assert np.array_equal(check_reader.keys(ids), words[ids])
used_rank = set()
for i in np.unique(ids):
    for cell in range(starts[i], ends[i]):
        used_rank.add(cell // LINE)
    if ends[i] > starts[i] and starts[i]//LINE != (ends[i]-1)//LINE:
        crossings += 1
assert check_reader.rank_lines == used_rank and crossings > 0
assert set(check_reader.third_lines) == set((ids//BAND).tolist())
assert set(check_reader.locator_lines) == set(((ids//BAND)*2//LINE).tolist()) == {0, 1}
empty_only = paid.SplitReader(writer, queries)
assert np.array_equal(empty_only.keys(np.array([0,127])), words[[0,127]])
assert not empty_only.rank_lines
assert set(empty_only.third_lines) == {0,15}
assert set(empty_only.locator_lines) == {0}
assert starts[0] == ends[0] == 0 and (ends[128] - starts[128]) == 16
print("verified words", len(ids), "split records crossing lines", crossings,
      "rank lines", len(used_rank), "checkpoint lines", sorted(check_reader.locator_lines),
      "valid box caps below loose raw caps", different_hi_roundings)
