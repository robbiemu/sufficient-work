"""Degree-eleven public polynomial over GF(2^32), with little-endian coefficient serialization."""
import ctypes as c
import hashlib
from pathlib import Path
import numpy as np

SEED = hashlib.sha512(b"sufficient-work K Li, degree 11 shared dither, first fixed replay v1").digest()[:48]
lib = c.CDLL(str(Path(__file__).with_name("field32.dylib")))
lib.dither_page.argtypes = [c.c_uint32,c.c_size_t,
    np.ctypeslib.ndpointer(dtype=np.uint32, flags="C_CONTIGUOUS"),
    np.ctypeslib.ndpointer(dtype=np.uint16, flags="C_CONTIGUOUS")]
lib.dither_page.restype = None
lib.field_product.argtypes = [c.c_uint32,c.c_uint32]
lib.field_product.restype = c.c_uint32


def digits(page, seed):
    assert len(seed) == 48
    first=page*(128*128)
    assert 0 <= first and first+128*128 <= 2**32
    coeff=np.frombuffer(seed,dtype="<u4").astype(np.uint32,copy=False)
    out=np.empty((128,128),dtype=np.uint16)
    lib.dither_page(first,out.size,coeff,out)
    return out.astype(np.int64)
