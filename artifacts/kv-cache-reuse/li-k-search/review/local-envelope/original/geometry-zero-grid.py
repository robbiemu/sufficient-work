"""Static 128-row leaf indices on the archived finite BF16 words."""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import math
import struct

import numpy as np


DIM = LEAF = LINE = 128
I64 = np.iinfo(np.int64).max
_TZ = np.array([(i & -i).bit_length() - 1 if i else 300 for i in range(256)])


def native_grid(words):
    """Largest dyadic step dividing every word. Zero requires no finer step."""
    exponent = (words >> 7) & 255
    if np.any(exponent == 255):
        raise ValueError("nonfinite BF16 input")
    normal = exponent != 0
    significand = (words & 127) | (normal.astype('u2') << 7)
    bit = np.where(normal, exponent.astype('i4') - 134, -133) + _TZ[significand]
    # Zero belongs to every grid. A zero-only tail must not force a nonzero
    # pool into units of the smallest subnormal before taking the shared min.
    return int(bit[significand != 0].min()) if np.any(significand) else 127


def integers(words, exponent):
    # A finite BF16 word is exact in binary64. These captures fit 53 integer bits.
    real = (words.astype('u4') << 16).view('f4').astype('f8')
    scaled = np.ldexp(real, -exponent)
    assert np.all(np.abs(scaled) < 2**53)
    result = scaled.astype('i8')
    assert np.array_equal(result, scaled)
    return result


def square_sums(a, axis):
    """Exact per-row or per-column sums using bounded native products."""
    high, low = np.divmod(a, 65536)
    assert a.shape[axis] * max(65535, int(np.abs(high).max()))**2 < I64
    hh = (high * high).sum(axis=axis).astype(object)
    hl = (high * low).sum(axis=axis).astype(object)
    ll = (low * low).sum(axis=axis).astype(object)
    return (hh << 32) + (hl << 17) + ll


def leaf_order(keys, layout):
    ids = np.arange(len(keys), dtype='u4')
    if layout == 'time':
        return ids, []
    cut_axes = []

    def split(rows):
        blocks = len(rows) // LEAF
        if blocks == 1:
            return rows
        local = keys[rows]
        sums = local.sum(axis=0).astype(object)
        variance_numerators = len(rows) * square_sums(local, 0) - sums * sums
        axis = int(np.argmax(variance_numerators))
        cut_axes.append(axis)
        ordered = rows[np.lexsort((rows, local[:, axis]))]
        middle = (blocks // 2) * LEAF
        return np.concatenate((split(ordered[:middle]), split(ordered[middle:])))

    return split(ids), cut_axes


def round_div_even(a, b):
    quo, rem = np.divmod(a, b)
    return quo + ((2 * rem > b) | ((2 * rem == b) & ((quo & 1) != 0)))


def center_words(keys, grid):
    # Round the exact mean to the working lattice, then to a native 8-bit significand.
    mean = round_div_even(keys.sum(axis=0), len(keys))
    mag = np.abs(mean)
    shifts = np.fromiter((max(0, int(x).bit_length() - 8) for x in mag), 'i8')
    rounded = np.sign(mean) * (round_div_even(mag, 1 << shifts) << shifts)
    word32 = np.ldexp(rounded.astype('f8'), grid).astype('f4').view('u4')
    assert np.all((word32 & 65535) == 0)
    return (word32 >> 16).astype('<u2')


def sqrt_up(n):
    r = math.isqrt(n)
    return r + (r*r < n)


def radii(residual):
    lengths = [sqrt_up(int(e)) for e in square_sums(residual, 1)]
    biggest = max(lengths)
    shift = max(0, biggest.bit_length() - 16)
    shift += (65535 << shift) < biggest
    units = 1 << shift
    codes = np.array([(r + units - 1) // units for r in lengths], dtype='<u2')
    assert all(int(c)*units >= r for c,r in zip(codes, lengths))
    return shift, codes


def packed_codes(codes, bits):
    per_byte = 8 // bits
    values = codes.astype('u1').reshape(len(codes), -1, per_byte)
    shifts = np.arange(per_byte, dtype='u1') * bits
    return np.bitwise_or.reduce(values << shifts, axis=2)


def unpack_codes(buf, bits, count):
    raw = np.frombuffer(buf, 'u1', count=count*DIM*bits//8)
    shifts = np.arange(8//bits, dtype='u1') * bits
    return ((raw[:, None] >> shifts) & ((1 << bits)-1)).reshape(count, DIM)


def aligned(data):
    return data + bytes((-len(data)) % LINE)


@dataclass
class Packed:
    buffers: dict

    def sizes(self):
        return {name: len(data) for name, data in self.buffers.items()}

    def digest(self):
        h = hashlib.sha256()
        for name, data in self.buffers.items():
            h.update(name.encode('ascii') + b'\0' + data)
        return h.hexdigest()


def build(words, indices, bits, layout):
    count = len(indices)
    grid = native_grid(words)
    assert count == len(words) and count % LEAF == 0 and bits in (0, 2, 4)
    # The decoder gets only these aligned buffers, in the fixed field order below.
    buffers = {'header': aligned(struct.pack('<4sIhBB', b'LE01', count, grid, bits,
                                              int(layout == 'cluster')))}
    if layout == 'cluster':
        buffers['ids'] = aligned(indices.astype('<u4').tobytes())
    row_words = words[indices].reshape(-1, LEAF, DIM)
    endpoints, centers, shifts, radii_codes, code_stream = [], [], [], [], []
    for group in row_words:
        k = integers(group, grid)
        mn, mx = k.min(axis=0), k.max(axis=0)
        x = np.arange(DIM)
        endpoints.append(np.stack((group[np.argmin(k, axis=0), x],
                                   group[np.argmax(k, axis=0), x])).astype('<u2'))
        if not bits:
            c = center_words(k, grid)
            shift, codes = radii(k - integers(c, grid))
            centers.append(c)
            radii_codes.append(codes.max().tobytes())
        else:
            levels = (1 << bits) - 1
            span = mx - mn
            # Nearest grid point, upward at an exact interior midpoint.
            index = (2*levels*(k - mn) + span) // (2*np.maximum(1, span))
            reconstruction = levels*mn + index*span
            shift, codes = radii(levels*k - reconstruction)
            code_stream.append(packed_codes(index, bits))
            radii_codes.append(codes.tobytes())
        shifts.append(shift)
    buffers['endpoints'] = aligned(b''.join(a.tobytes() for a in endpoints))
    if centers:
        buffers['centers'] = aligned(b''.join(a.tobytes() for a in centers))
    buffers['radius_shifts'] = aligned(bytes(shifts))
    buffers['radii'] = aligned(b''.join(radii_codes))
    if code_stream:
        buffers['row_codes'] = aligned(b''.join(a.tobytes() for a in code_stream))
    return Packed(buffers)


def read_bounds(index, q, tail_grid):
    buffers = index.buffers
    magic, count, grid, bits, permuted = struct.unpack_from('<4sIhBB', buffers['header'])
    assert magic == b'LE01'
    scale = 1 << (grid - min(grid, tail_grid))
    leaves = count // LEAF
    ids = np.frombuffer(buffers['ids'], '<u4', count=count) if permuted else np.arange(count)
    end = integers(np.frombuffer(buffers['endpoints'], '<u2').reshape(leaves, 2, DIM), grid)
    radii_units = None
    if 'radii' in buffers:
        shifts = np.frombuffer(buffers['radius_shifts'], 'u1', count=leaves)
        radii_words = np.frombuffer(buffers['radii'], '<u2', count=count if bits else leaves)
        radii_units = radii_words.astype('i8').reshape(leaves, -1) << shifts[:, None]
    # Bound every intermediate dot, including signed endpoint expressions, before np.matmul.
    q1 = int(np.abs(q).sum(axis=1).max())
    qceil = np.array([sqrt_up(sum(int(t)**2 for t in row)) for row in q], dtype='i8')
    high = int(np.abs(end).max())
    levels = (1 << bits) - 1 if bits else 1
    span_high = int((end[:,1]-end[:,0]).max())
    rmax = int(radii_units.max()) if radii_units is not None else 0
    assert q1*(2*levels*high + span_high) + rmax*int(qceil.max()) < I64
    if not bits:
        centers = integers(np.frombuffer(buffers['centers'], '<u2').reshape(leaves,DIM), grid)
        assert radii_units is not None and q1*int(np.abs(centers).max()) + rmax*int(qceil.max()) < I64
        ball = centers @ q.T + radii_units*qceil
        box = end[:,1] @ np.maximum(q, 0).T + end[:,0] @ np.minimum(q, 0).T
        upper = np.repeat(np.minimum(ball,box), LEAF, axis=0)
    else:
        codes = unpack_codes(buffers['row_codes'], bits, count).reshape(leaves, LEAF, DIM)
        upper = np.empty((leaves, LEAF, len(q)), dtype='i8')
        for i,(mn,mx) in enumerate(end):
            c = codes[i]
            span = mx - mn
            proxy = (levels*mn + c*span) @ q.T
            # At either outer grid point the cell ends at the original box face.
            allowance = (c < levels) @ (np.maximum(q,0)*span).T
            allowance += (c > 0) @ (-np.minimum(q,0)*span).T
            cell = -(-(2*proxy + allowance) // (2*levels))
            if radii_units is None:
                upper[i] = cell
            else:
                ball = -(-(proxy + radii_units[i,:,None]*qceil) // levels)
                upper[i] = np.minimum(ball,cell)
        upper = upper.reshape(count,len(q))
    assert int(np.abs(upper).max()) * scale < I64
    original = np.empty_like(upper)
    original[ids] = upper*scale
    return min(grid, tail_grid), original
