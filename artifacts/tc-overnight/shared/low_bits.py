"""Lossless three-bit residues plus a charged exception stream for signed W4.

Public dimensions are positive, with input width divisible by 16. Each
transfer has one format byte, then one little-endian binary16 scale per
row, then the body. The optional direct baseline omits the format byte.
"""
from dataclasses import dataclass

import numpy as np


WIDTHS = (0, 4, 7, 16)


@dataclass(frozen=True)
class Tables:
    tag: np.ndarray
    index: np.ndarray
    masks: tuple


def tables():
    x = np.arange(65536, dtype="<u2")
    bits = np.unpackbits(x.view(np.uint8).reshape(-1, 2), axis=1)
    tag = np.minimum(bits.sum(axis=1), 3).astype(np.uint8)
    rank = x.copy()
    masks = tuple(x[tag == n] for n in range(3))
    for group in masks:
        rank[group] = np.arange(len(group))
    return Tables(tag, rank, masks)


def checked(z, units):
    z, units = np.asarray(z), np.asarray(units)
    if z.ndim != 2 or not z.size or z.shape[1] % 16 or units.shape != (len(z),):
        raise ValueError("expected a multiple of 16 columns and one scale per row")
    if not np.all((z >= -7) & (z <= 7) & (z == np.trunc(z))):
        raise ValueError("outside the calibrated W4 alphabet")
    if not np.issubdtype(units.dtype, np.integer) or not np.all(
            (units > 0) & (units <= 65504*(1 << 24))):
        raise ValueError("invalid scale units")
    half = np.ldexp(units.astype(np.float64), -24).astype("<f2")
    if not np.array_equal(np.ldexp(half.astype(np.float64), 24), units):
        raise ValueError("scale is not exactly binary16")
    return np.ascontiguousarray(z, dtype=np.int8), half


def exception_masks(z):
    bad = (z < -4) | (z > 3)
    return np.packbits(bad, axis=1, bitorder="little").view("<u2")


def profile(z, tab):
    """Integer per-row tag populations and number of wrapped coefficients."""
    x = exception_masks(z)
    t = tab.tag[x]
    counts = np.column_stack([(t == i).sum(axis=1) for i in range(4)])
    nbad = np.count_nonzero((z < -4) | (z > 3), axis=1)
    return counts, nbad


def bodybits(counts):
    return counts @ np.array([48+2+w for w in WIDTHS], dtype=np.int64)


def bytes_for(raw_bits, side_body_bits):
    """Excludes the 16 bits/row scales and the format byte."""
    if raw_bits % 8:
        raise ValueError("raw length")
    return min(raw_bits//8, (side_body_bits+7)//8)


def bits(array, width):
    x = np.asarray(array).reshape(-1, 1)
    sh = np.arange(width, dtype=x.dtype)
    return ((x >> sh) & 1).astype(np.uint8).reshape(-1)


def take(stream, offset, length, width):
    n = length*width
    if offset+n > len(stream):
        raise ValueError("incomplete body")
    v = stream[offset:offset+n].reshape(length, width)
    dtype = np.uint8 if width < 8 else np.uint16
    return (v @ (1 << np.arange(width, dtype=dtype))), offset+n


def raw_body(z):
    lo = z.ravel().view(np.uint8)
    return ((lo[::2] & 15) | (lo[1::2] << 4)).tobytes()


def raw_values(stream, shape):
    raw = np.frombuffer(stream, dtype=np.uint8)
    if 2*len(raw) != shape[0]*shape[1]:
        raise ValueError("direct payload length")
    z = np.empty(shape, dtype=np.int8)
    z.ravel()[0::2] = (raw & 15).view(np.int8)
    z.ravel()[1::2] = (raw >> 4).view(np.int8)
    z[z >= 8] -= 16
    if np.min(z) < -7:
        raise ValueError("reserved direct W4 value")
    return z


def encoder(z, units, tab, reference=False):
    z, half = checked(z, units)
    if reference:
        return half.tobytes()+raw_body(z)
    x = exception_masks(z).ravel()
    tag = tab.tag[x]
    payload = int(3*z.size+2*len(tag)+np.bincount(tag, minlength=4) @ WIDTHS)
    if (payload+7)//8 >= z.size//2:
        return b"\x00"+half.tobytes()+raw_body(z)
    idx = tab.index[x]
    segments = [bits(z.view(np.uint8), 3), bits(tag, 2)]
    for c in range(1, 4):
        segments.append(bits(idx[tag == c], WIDTHS[c]))
    stream = np.concatenate(segments)
    if stream.size != payload:
        raise ValueError("body length does not match tag counts")
    return b"\x01"+half.tobytes()+np.packbits(stream, bitorder="little").tobytes()


def decoder(packet, shape, tab, reference=False):
    m, k = shape
    if m <= 0 or k <= 0 or k % 16 or len(packet) <= 2*m+int(not reference):
        raise ValueError("shape or framing")
    mode = 0 if reference else packet[0]
    if mode not in (0, 1):
        raise ValueError("format")
    body = memoryview(packet)[int(not reference):]
    half = np.frombuffer(body[:2*m], dtype="<f2")
    if not np.all(np.isfinite(half) & (half > 0)):
        raise ValueError("invalid binary16 scales")
    units = np.ldexp(half.astype(np.float64), 24).astype(np.int64)
    body = body[2*m:]
    if mode == 0:
        return raw_values(body, shape), units
    stream = np.unpackbits(np.frombuffer(body, dtype=np.uint8), bitorder="little")
    low, pos = take(stream, 0, m*k, 3)
    tag, pos = take(stream, pos, m*k//16, 2)
    masks = np.zeros(len(tag), dtype="<u2")
    for c in range(1, 4):
        on = tag == c
        ids, pos = take(stream, pos, np.count_nonzero(on), WIDTHS[c])
        if c < 3:
            if np.any(ids >= len(tab.masks[c])):
                raise ValueError("unused rank")
            masks[on] = tab.masks[c][ids]
        else:
            if np.any(tab.tag[ids] != 3):
                raise ValueError("noncanonical dense mask")
            masks[on] = ids
    if len(stream)-pos >= 8 or np.any(stream[pos:]):
        raise ValueError("padding")
    flags = np.unpackbits(masks.view(np.uint8), bitorder="little")
    if np.any((flags != 0) & (low == 0)):
        raise ValueError("no alternate representative of residue zero")
    z = low.view(np.int8)
    z -= ((low >= 4) ^ flags).astype(np.int8)*8
    return z.reshape(shape), units
