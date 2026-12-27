"""A checked two-digit extension for the long activation rows only."""
from pathlib import Path
import sys
import numpy as np

if (Path(__file__).resolve().parents[1]/"products.py").is_file():
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import products

DIGIT_MAX = (1 << 19) - 1
EXACT = 1 << 53


def recut(row, start):
    """The caller has already checked a signed integral lift of at most 52 bits."""
    for shift in range(start,27):
        top = np.trunc(np.ldexp(row,-shift))
        high_mass = int(np.abs(top).sum())
        if high_mass * DIGIT_MAX >= EXACT:
            continue
        tail = row - np.ldexp(top,shift)
        low_mass = int(np.abs(tail).sum())
        if low_mass * DIGIT_MAX < EXACT:
            return shift, top, tail, high_mass, low_mass
    return None


def extend(lib, raw, top, tail, mx, info, event):
    # Restore every row, even those before the first failed row. Never
    # mark the half-bank prepared if one row still requires fallback.
    m,k = raw.shape
    assert m==32 and 8192<k<=18944
    for j in range(m):
        s = slice(j,j+1)
        args = (top[s],tail[s],mx[s],info[s])
        rc = lib.split_full(raw[s],1,k,19,*args)
        if rc==0:
            continue
        if rc!=1:
            return rc
        rc = lib.split_full(raw[s],1,k,26,*args)
        if rc:
            return rc
        # The 26-bit routine has already validated the BF16 lattice
        # and found a shift bounding each absolute digit by 2^26 - 1.
        start = int(info[j,1])
        row = np.ldexp(top[j],start) + tail[j]
        v = recut(row,start)
        if v is None:
            return 1
        h, top[j], tail[j], a, b = v
        info[j,1:] = h, np.count_nonzero(tail[j])
        event["cuts"].append([j,start,h,a,b])
    assert event["cuts"]
    return 0


class CheckedLibrary:
    """Delegate all native calls except a failed long activation split."""
    def __init__(self, lib):
        self.base = lib
        self.events = None
        for method in ("encode_full","widen_bf","approx_bf","exact_bf"):
            setattr(self,method,getattr(lib,method))

    def split_full(self,a,m,k,width,top,tail,mx,info):
        rc = self.base.split_full(a,m,k,width,top,tail,mx,info)
        # Weights always contain whole 64-row tiles. Only an activation
        # half-bank reaches the worker with m == 32.
        if rc!=1 or m!=32 or k<=8192:
            return rc
        assert width==19 and k<=18944
        event = dict(cuts=[])
        if self.events is not None:
            self.events.append(event)
        rc = extend(self.base,a,top,tail,mx,info,event)
        event["success"] = rc==0
        return rc


class CheckedEngine(products.Engine):
    def __init__(self, libpath, kernel, route):
        super().__init__(libpath,kernel,route)
        self.lib = CheckedLibrary(self.lib)

    def run(self, *args, **kwargs):
        self.lib.events = []
        try:
            values, stats = super().run(*args,**kwargs)
            stats["recuts"] = self.lib.events
            return values, stats
        finally:
            # Journal recovery calls prepare directly. It must never append
            # a cache restoration to the most recent measured split trace.
            self.lib.events = None
