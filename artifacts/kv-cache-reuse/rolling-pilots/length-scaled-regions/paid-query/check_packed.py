"""Codec and issuer checks with no model files. The test data are synthetic."""
import numpy as np

from packed import Alias, M, encode, decode_first, packed_query, restore
from short import query
from short_walk import matched
from calibrate import BASE, PHASE, PHASES
from dyadic_index import Writer, pack


def formats():
    rng = np.random.default_rng(42380519)
    # Every supported width occurs, including the zero-bit case. Other
    # fixtures force the most skewed histogram and a low-entropy matrix.
    widths = np.array([7, 6, 5, 4, 3, 2, 1, 0]*8+[0]*32+[1]*32)
    assert widths.shape == (128,) and widths.sum() == 256
    for n in (512, 1536):
        sample = rng.integers(0, 256, size=(n, 128), dtype="u1")
        sample &= ((1 << widths)-1).astype("u1")
        rare = np.zeros_like(sample)
        rare[-1] = ((1 << widths)-1).astype("u1")
        for data in (sample, rare, np.zeros_like(sample)):
            actual = pack(data, widths)
            wire = encode(actual, widths)
            assert np.array_equal(decode_first(wire, n, widths), actual)
            print(n, actual.nbytes, len(wire))


def issuer():
    fixed = np.zeros(1, dtype=BASE)
    fixed["basis"][0] = np.eye(128)*4096
    fixed["bits"][:, 0] = 2
    fixed["bits"][:, 1] = 4
    phases = np.zeros(len(PHASES), dtype=PHASE)
    phases["g"] = 1
    phase = PHASES[0]
    w = Writer(832, fixed.tobytes()+phases.tobytes(), (phase,))
    alias = Alias()
    seq = np.arange(832)[:, None]
    j = np.arange(128)[None, :]
    k = ((seq+j) % 8)/16
    v = ((seq*7+j*3) % 11-5)/8
    words = [(z.astype("<f4").view("<u4") >> 16).astype("<u2") for z in (k, v)]
    for t in (576, 704, 832):
        w.append(*(z[w.n:t] for z in words))
        alias.publish(w)
        pages = w.m//128
        got = restore(alias.directory, alias.parts)
        want = (w.base, w.rails[:pages], w.balls[:pages], w.stages[0][:w.m])
        assert all(x.tobytes() == y.tobytes() for x, y in zip(got, want, strict=True))
        q = np.broadcast_to((j % 3)/8, (4, 128)).copy()
        a = query(w, q, phase, seed=t)
        b = packed_query(w, alias, q, phase, seed=t)
        matched(a, b)
        assert a.log["traffic"]["address_sha256"] == b.log["traffic"]["address_sha256"]
        assert b.log["random"] == a.log["random"]
        c = b.log["traffic"]["K_terms_B"]
        assert c["packets"] == sum(map(len, alias.parts)) and c["alias_directory"] == 128
        print(t, a.log["joint_plus_source_B"], b.log["joint_plus_source_B"], sum(alias.bill.values()))


if __name__ == "__main__":
    formats()
    issuer()
