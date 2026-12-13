"""Exact affine-rank obstruction for contiguous blocks of original PG-19 keys."""
from argparse import ArgumentParser
from pathlib import Path
from collections import Counter
import numpy as np
from bucket import units
from inputs import history
from dyadic_index import layout

P = 65537  # Prime. Products and differences of reduced residues fit int64.


def rank(mat):
    a = mat.copy()
    r = 0
    for c in range(a.shape[1]):
        ix = np.flatnonzero(a[r:, c])
        if not ix.size:
            continue
        j = r+ix[0]
        if j != r:
            a[[r, j]] = a[[j, r]]
        if r+1 == len(a):
            return len(a)
        factor = a[r+1:, c]*pow(int(a[r, c]), -1, P)%P
        a[r+1:, c:] = (a[r+1:, c:]-factor[:, None]*a[r, c:])%P
        r += 1
    return r


def examine(keys, width):
    n = len(keys)//width
    blocks = keys[:n*width].reshape(n, width, 128)
    target = min(128, width-1)
    # A nonsingular leading minor certifies the maximum possible real affine dimension.
    a = (blocks[:, 1:target+1, :target] - blocks[:, :1, :target])%P
    failed = np.zeros(n, dtype=bool)
    for c in range(target):
        p = a[:, c, c]
        failed |= p == 0
        if c+1 < target:
            factor = a[:, c+1:, c]*inv[p, None]%P
            b = a[:, c+1:, c+1:]
            b -= factor[:, :, None]*a[:, c:c+1, c+1:]
            b %= P
    result = np.full(n, target)
    for j in np.flatnonzero(failed):
        result[j] = rank((blocks[j, 1:] - blocks[j, 0])%P)
    return result


inv = np.array([0]+[pow(i, -1, P) for i in range(1, P)], dtype=np.int64)


def word(w):
    e = (w >> 7) & 255
    return (-1 if w & 32768 else 1)*((w&127)+(128 if e else 0))*pow(2,max(0,e-1),P)%P

def run(raw):
    lookup = np.array([word(i) for i in range(65536)], dtype=np.int64)
    words = np.arange(65536, dtype="<u2")
    finite = words[((words >> 7) & 255) < 255].reshape(-1, 128)
    for row in finite:
        assert [x % P for x in units(row)] == lookup[row].tolist()
    _, k, _, pos = history(raw, 'pg19-65536')
    published = [layout(int(pos[i])+1) for i in (127, 255)]
    assert published == [(65152, 8, 128), (65280, 8, 128)]
    assert k.shape[1] == 128 and np.max((k >> 7) & 255) < 255
    keys = lookup[k[:published[-1][0]]]
    for width in (8, 128, 256):
        result = examine(keys, width)
        for m, _, _ in published:
            block_count = m//width
            ranks = Counter(map(int, result[:block_count]))
            print('prefix', m, 'width', width, 'blocks', block_count,
                  'modular affine dimensions', sorted(ranks.items()), flush=True)
            assert ranks == {min(128, width-1): block_count}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    run(parser.parse_args().raw)
