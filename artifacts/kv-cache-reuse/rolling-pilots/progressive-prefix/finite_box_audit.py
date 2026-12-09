import itertools
import json
import math
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, "/private/tmp/native-prefix-screen.t9T2nfLq")
import row_reader as proof

Q, P, D = np.uint16, proof.PAGE, proof.D

def lattice(word):
    word = int(word)
    exponent, fraction = (word >> 7) & 255, word & 127
    assert exponent != 255
    significand = ((128 + fraction) << (exponent - 1)) if exponent else fraction
    return -significand if (word & 32768) else significand

lattice_u = np.array([0 if ((w >> 7) & 255) == 255 else lattice(w)
                      for w in range(65536)], dtype=object)

def guard_times_2_to_136(f, i, lower):
    n, d = float(f).as_integer_ratio()
    a, b = n << 136, d * i
    return a <= b if lower else a >= b

def literal_codes(payload):
    parts = np.frombuffer(payload, dtype="u1").reshape(P, D//8, 3).astype("u4")
    octets = parts[..., 0] | (parts[..., 1] << 8) | (parts[..., 2] << 16)
    return ((octets[..., None] >> np.arange(0, 24, 3, dtype="u4")) & 7).reshape(P, D)

def audit_page(words):
    blob = proof.encode(words)
    rawheader = np.frombuffer(blob[:proof.HEADER_B], dtype="<u2").reshape(2,D)
    lo, hi, codes = proof.boxes(blob[:proof.HEADER_B], blob[proof.HEADER_B:])
    assert len(blob) == 6656
    assert np.array_equal(literal_codes(blob[proof.HEADER_B:]), codes)
    assert np.all(((words >> 7) & 255) < 255)
    exact = lattice_u[words]
    u, v = lattice_u[rawheader]
    assert np.array_equal(u, exact.min(0))
    assert np.array_equal(v, exact.max(0))
    # Test the actual decoded bin endpoints against exact integer wire cuts.
    num_cuts = [j*v + (8-j)*u for j in range(9)]
    for col in range(D):
        for j in np.unique(codes[:,col]):
            locate = int(np.flatnonzero(codes[:,col] == j)[0])
            assert guard_times_2_to_136(lo[locate,col], num_cuts[j][col], True)
            assert guard_times_2_to_136(hi[locate,col], num_cuts[j+1][col], False)
    rs = proof.prior.decode(words)
    assert np.all(lo <= rs) and np.all(rs <= hi)
    outside = 0
    for j in range(8):
        outside += int(np.count_nonzero((codes == j) &
          (((exact * 8) < num_cuts[j]) | ((exact * 8) > num_cuts[j+1]))))
    return outside

def endpoints(capture, expected):
    rows = json.load(open(expected))["results"]
    with np.load(capture, allow_pickle=False) as bits:
        data = bits["k"][:,0]
        qwords = bits["q"][[0,-1],:4]
    upstream_m = rows[-1]["pool"]
    cell_out = 0
    for start in range(0, upstream_m, P):
        cell_out += audit_page(data[start:start+P])
    print(f"exact-lattice guards, min/max, 3-bit unpack, containment: {upstream_m//P} pages, {upstream_m*D} cells, {cell_out} exact ideal-bin crossings")
    for qword, receipt in zip(qwords, rows):
        m = receipt["pool"]
        n = m+receipt["tail"]
        q = proof.prior.decode(qword)
        lo, hi = proof.prior.scores(q, proof.prior.decode(data[:n]))
        matches = []
        for head, win in enumerate(receipt["exact_winning_rows"]):
            runner = hi[head].copy()
            runner[win] = -np.inf
            margin = lo[head,win] - runner.max()
            assert margin > 0
            matches.append((win, float(margin)))
        exact_addresses = receipt["raw_rows_total"]+receipt["tail"]+receipt["tie_reread_rows"]
        assert receipt["index_B"] == 52*m
        assert receipt["paid_raw_K_B"] == 52*m+256*exact_addresses
        print(receipt["offset"], "globally separated winners", matches)

def examples():
    words = np.tile(np.array([0x0001,0x3F00,0x3F80],dtype=Q)[np.arange(P)%3,None], (1,D))
    raw = proof.encode(words)
    lo, hi, codes = proof.boxes(raw[:proof.HEADER_B], raw[proof.HEADER_B:])
    assert codes[1,0] == 4 and lo[1,0] < 0.5
    l,h = Fraction(1,2**133), Fraction(1,1)
    assert (l+h)/2 > Fraction(1,2)
    print("half-cut rounds down across stored input", codes[1,0], repr(lo[1,0]), repr(hi[1,0]))

    palette = np.array([0xFF7F,0x7F7F,0x0001,0x8001,0x0000,0x8000,0x3F80,0xBF80],dtype=Q)
    words = palette[(np.arange(P)[:,None] + np.arange(D)[None,:]) % len(palette)]
    raw = proof.encode(words)
    lo, hi, codes = proof.boxes(raw[:proof.HEADER_B], raw[proof.HEADER_B:])
    assert np.all(np.isfinite(lo)) and np.all(np.isfinite(hi))
    extreme = proof.prior.decode(words)
    assert np.all(lo <= extreme) and np.all(extreme <= hi)
    print("finite BF16 extremes, subnormals, signed zero, degeneracy: contained")

    q = np.zeros((4,D))
    q[:, :3] = 1
    for coord in itertools.permutations(range(3)):
        words = np.zeros((P+1,D),dtype=Q)
        words[0,list(coord)] = [0x6780,0x3F80,0xE780]  # +2^80, +1, -2^80
        words[P,0] = 0x3F00                             # +1/2
        dense = q @ proof.prior.decode(words).T / math.sqrt(D)
        if not (dense[0,0] < dense[0,P]):
            continue
        writer = proof.Writer()
        writer.advance(words, np.zeros_like(words), P)
        bounds = proof.PaidRows(writer,q)
        keys = proof.wire.RawKeys(q,words,P)
        nominal, low, winners = proof.paid_pivot(keys,bounds,P)
        assert winners == [0]*4
        print("exact-pivot and nominal-max disagree for finite BF16 cancellation",
              "coordinate ordering", coord, "dense_nominal", dense[0,[0,P]].tolist(),
              "pivot_nominal", nominal.tolist(), "winners", winners, "ties reread", keys.tie_rows)

if __name__ == "__main__":
    examples()
    endpoints(*sys.argv[1:])

