"""Independently decodable, line-aligned BF16 key and value records."""
import struct

import numpy as np

PAGE = 32
WIDTH = 128
WORDS = PAGE * WIDTH
LINE = 128
RAW_BYTES = 2 * WORDS
EXP_BYTES = WORDS // 2
PACKED_BYTES = WORDS + EXP_BYTES


def align(size):
    return (int(size) + LINE - 1) // LINE * LINE


def bf16_words(x):
    f32 = np.asarray(x, dtype="<f4")
    out = (f32.view("<u4") >> 16).astype("<u2")
    assert np.array_equal(f32.view("<u4") & 65535, np.zeros_like(f32.view("<u4")))
    return out


def first_page_book(words):
    first = words[:PAGE]
    counts = np.bincount(((first >> 7) & 255).ravel(), minlength=256)
    return np.argsort(-counts, kind="stable")[:16].astype(np.uint8)


def seal(words, inverse):
    flat = np.asarray(words, dtype="<u2").ravel()
    assert flat.shape == (WORDS,)
    exponent = ((flat >> 7) & 255).astype(np.uint8)
    assert exponent.max() != 255
    code = inverse[exponent]
    escape, = np.nonzero(code == 255)
    if align(PACKED_BYTES + 3 * len(escape)) >= RAW_BYTES:
        return flat.tobytes(), 65535
    code[escape] = 0
    sign_mantissa = ((flat & 127) | ((flat >> 8) & 128)).astype(np.uint8)
    payload = ((code[::2] | (code[1::2] << 4)).tobytes() + sign_mantissa.tobytes()
               + escape.astype("<u2").tobytes() + exponent[escape].tobytes())
    return payload.ljust(align(len(payload)), b"\0"), len(escape)


def decode(payload, escapes, book):
    if escapes == 65535:
        assert len(payload) == RAW_BYTES
        return np.frombuffer(payload, dtype="<u2").reshape(PAGE, WIDTH)
    assert len(payload) == align(PACKED_BYTES + 3 * escapes)
    packed = np.frombuffer(payload, dtype=np.uint8, count=EXP_BYTES)
    exponent = book[np.column_stack((packed & 15, packed >> 4)).ravel()].astype("<u2")
    ix = np.frombuffer(payload, dtype="<u2", count=escapes, offset=PACKED_BYTES)
    ex = np.frombuffer(payload, dtype=np.uint8, count=escapes, offset=PACKED_BYTES+2*escapes)
    exponent[ix] = ex
    sm = np.frombuffer(payload, dtype=np.uint8, count=WORDS, offset=EXP_BYTES).astype("<u2")
    return ((exponent << 7) | (sm & 127) | ((sm & 128) << 8)).reshape(PAGE, WIDTH)


def stream(words):
    """Return the complete encoded backing, serialized directory, and page spans."""
    words = np.asarray(words, dtype="<u2")
    assert words.ndim == 2 and words.shape[1] == WIDTH and len(words) % PAGE == 0
    book = first_page_book(words)
    inverse = np.full(256, 255, dtype=np.uint8)
    inverse[book] = np.arange(16, dtype=np.uint8)
    directory = []
    backing = bytearray()
    costs = []
    for block in words.reshape(-1, PAGE, WIDTH):
        payload, codes = seal(block, inverse)
        directory.append((len(backing) << 16) | codes)
        assert np.array_equal(decode(payload, codes, book), block)
        backing.extend(payload)
        costs.append(len(payload))
    directory.append(len(backing) << 16)
    meta = struct.pack("<QQ", len(words), WIDTH) + book.tobytes()
    meta += np.asarray(directory, dtype="<u8").tobytes()
    meta = meta.ljust(align(len(meta)), b"\0")
    offsets = np.frombuffer(meta, dtype="<u8", offset=32, count=len(directory)) >> 16
    sizes = np.diff(offsets).astype(np.int64)
    assert np.array_equal(sizes, costs)
    return backing, meta, sizes
