"""Decode each measured address trace independently and require an exact single compressed member."""
import zlib
import numpy as np
from boundary_common import digest


def open_lists(decision, wire, n):
    out = {}
    for name,ref in decision['diagnostic_address_streams'].items():
        lo,size,count = (ref[k] for k in ('start_B','payload_B','count'))
        assert 0 <= lo < lo+size <= len(wire) and 0 <= count <= n
        stream = zlib.decompressobj()
        raw = stream.decompress(wire[lo:lo+size],4*count+1)
        assert stream.eof and not stream.unused_data and not stream.unconsumed_tail
        assert len(raw) == 4*count and digest(raw) == ref['u32le_sha256']
        ids = np.frombuffer(raw,'<u4').tolist()
        assert len(set(ids)) == count and all(0<=i<n for i in ids)
        out[name] = ids
    return out
