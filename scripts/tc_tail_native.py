"""Exact, undamped C2 tail Gram and frozen-prefix products for binary32 banks."""
import ctypes as ct
import os

import numpy as np


def load(path):
    lib = ct.CDLL(os.path.abspath(path))
    lib.tc_contract.argtypes = ([ct.c_int]*4 + [ct.c_void_p]*3 +
                                [ct.POINTER(t) for t in (ct.c_int32, ct.c_int64, ct.c_uint64)])
    lib.tc_contract.restype = ct.c_int
    return lib


def contract(lib, x, raw, prefix):
    """Require stable C-order NumPy matrices. Prefix correctness is a caller obligation.

    Return E, the lower tail triangle, cross[tail][bank], weights[bank][tail],
    peaks and metadata. Storage counts are native array payloads only and
    exclude the inputs, allocator overhead, and Python object storage.
    """
    for a, dtype in ((x, np.float32), (raw, np.float32), (prefix, np.int8)):
        if (type(a) is not np.ndarray or a.ndim != 2 or a.dtype != dtype
                or not a.flags.c_contiguous):
            raise ValueError("need C-order float32 inputs and int8 prefix")
    n, d = x.shape
    m, p = prefix.shape
    w = d - p
    if (not all(1 <= k <= 1024 for k in (n, d, m)) or not 1 <= w <= 4
            or raw.shape != (m, d)):
        raise ValueError("invalid dimensions or unsupported tail width")

    shifts = (ct.c_int32*2)()
    weights = (ct.c_int64*(m*w + m))()
    words = (ct.c_uint64*(2 + w*(w+1) + 4*w*m))()
    status = lib.tc_contract(n, m, d, p, x.ctypes.data, raw.ctypes.data,
                             prefix.ctypes.data, shifts, weights, words)
    if status == 6:
        raise MemoryError("native tail allocation failed")
    if status:
        raise ValueError(("ok", "invalid buffers or dimensions",
                          "nonfinite activation or lift exceeds 52 bits",
                          "nonfinite weight or lift exceeds 31 bits",
                          "need positive activation energy", "invalid prefix code")[status])

    def signed(k):
        v = words[k] | (words[k+1] << 64)
        return v - (1 << 128) if v >= (1 << 127) else v

    gram = [[signed(2 + j*(j+1) + 2*k) for k in range(j+1)] for j in range(w)]
    start = 2 + w*(w+1)

    def join(k):
        return signed(k) + (signed(k+2) << 62)

    cross = [[join(start + 4*(j*m+i)) for i in range(m)] for j in range(w)]
    tail = [weights[i*w:(i+1)*w] for i in range(m)]
    meta = dict(x_shift=shifts[0], raw_shift=shifts[1],
                scratch_bytes=8*(n+m)*d + 16*d,
                output_bytes=sum(map(ct.sizeof, (shifts, weights, words))))
    return signed(0), gram, cross, tail, weights[m*w:], meta
