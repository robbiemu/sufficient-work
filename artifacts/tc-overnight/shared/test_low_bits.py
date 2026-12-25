"""Small public transfer fixtures, including every exception mask."""
import numpy as np

import low_bits as lb


def rejects(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise AssertionError("malformed input accepted")


def reference(z):
    res = []
    side = [[], [], [], []]
    tags = []
    for a in z.tolist():
        for start in range(0, len(a), 16):
            seq = a[start:start+16]
            res.extend((q % 8, 3) for q in seq)
            mask = sum(1 << j for j, q in enumerate(seq) if q < -4 or q > 3)
            c = min(mask.bit_count(), 3)
            tags.append((c, 2))
            if c in (1, 2):
                pos = [j for j in range(16) if (mask >> j) & 1]
                rank = pos[0] if c == 1 else pos[0]+pos[1]*(pos[1]-1)//2
                side[c].append((rank, (0, 4, 7)[c]))
            elif c:
                side[c].append((mask, 16))
    val = size = 0
    for u, w in res+tags+sum(side, []):
        val += int(u) << size
        size += w
    return val.to_bytes((size+7)//8, "little")


def test():
    tab = lb.tables()
    assert [np.count_nonzero(tab.tag == i) for i in range(4)] == [1, 16, 120, 65399]
    for x in range(65536):
        c = min(x.bit_count(), 3)
        r = tab.index[x]
        assert tab.tag[x] == c
        assert (r if c == 3 else tab.masks[c][r]) == x
    rng = np.random.default_rng(20261224)
    tots = [0, 0]
    for i in range(100):
        m, k = 1+i % 5, 16*(i % 9+1)
        z = rng.integers(-4, 4, size=(m,k), dtype=np.int8)
        flags = rng.random(z.shape) < (i % 10)/18
        z[flags] = rng.choice([4, -5, 6, -7], size=flags.sum()).astype(np.int8)
        if i == 0:
            z[:] = np.arange(-7, 9) % 15-7
        units = np.array([1, 65504 << 24, 1 << 24, 3, 2046][:m])
        counts, err = lb.profile(z, tab)
        assert int(err.sum()) == sum(not (-4 <= int(x) <= 3) for x in z.flat)
        raw = lb.encoder(z, units, tab, True)
        body = reference(z)
        enc = lb.encoder(z, units, tab)
        assert (len(body) == (int(lb.bodybits(counts).sum())+7)//8
                and len(raw) == 2*m+z.size//2)
        assert len(enc) == 1+2*m+min(len(body), z.size//2)
        assert enc == ((b"\x00"+raw) if len(body) >= z.size//2
                       else b"\x01"+raw[:2*m]+body)
        for s, ref in ((raw, True), (enc, False), (b"\x01"+raw[:2*m]+body, False)):
            x, h = lb.decoder(s, (m,k), tab, ref)
            assert np.array_equal(x, z) and np.array_equal(h, units)
        tots[enc[0]] += 1
    print("tag table 65536 masks, independent byte stream 100 cases, direct and packed", *tots)
    z = np.zeros((1,16), dtype=np.int8)
    packet = lb.encoder(z, [1], tab)
    assert packet[0] == 1
    rejects(lb.encoder, z-8, [1], tab)
    rejects(lb.encoder, z, [0], tab)
    rejects(lb.encoder, z, [65505 << 24], tab)
    rejects(lb.encoder, z, [4097], tab)
    rejects(lb.encoder, z[:, 1:], [1], tab)
    rejects(lb.decoder, packet[:-1], z.shape, tab)
    rejects(lb.decoder, packet+b"\x00", z.shape, tab)
    rejects(lb.decoder, packet[:-1]+b"\x80", z.shape, tab)
    rejects(lb.decoder, packet[:-1]+b"\x01", z.shape, tab)
    rejects(lb.decoder, b"\x02"+packet[1:], z.shape, tab)
    rejects(lb.decoder, b"\x00\x01\x00"+b"\x88"*8, z.shape, tab)
    rejects(lb.decoder, packet[:-1]+b"\xfe\x01", z.shape, tab)
    rejects(lb.decoder, packet[:-1]+b"\x03\x00\x00", z.shape, tab)
    print("13 invalid value, length, selector, side rank, mask or padding cases rejected")


if __name__ == "__main__":
    test()
