"""Lossless, independently addressable, aligned cache records for the comparison."""
import struct
import zlib

import numpy as np


def align(n):
    return (int(n)+127)//128*128


def transforms(x):
    if x.dtype == np.dtype("<u2"):
        plane = np.stack(((x&255).astype("u1").T,(x>>8).astype("u1").T))
        return (x.tobytes(),x.T.tobytes(),plane.tobytes())
    if x.dtype == np.dtype("u1"):
        plane = np.stack((x.T>>4,x.T&15))
        return (x.tobytes(),x.T.tobytes(),plane.tobytes())
    raise TypeError(x.dtype)


def from_transform(wire, shape, dtype, mode):
    if mode == 0:
        return np.frombuffer(wire,dtype=dtype).reshape(shape)
    if mode == 1:
        return np.frombuffer(wire,dtype=dtype).reshape(shape[::-1]).T
    f = np.frombuffer(wire,dtype="u1").reshape((2,shape[1],shape[0]))
    if dtype==np.dtype("u1"):
        return ((f[0]<<4)|f[1]).T
    return (f[0].astype("<u2")+(f[1].astype("<u2")<<8)).T


class Packed:
    """Payloads start on cache lines. The u64 directory stores line offsets."""
    def __init__(self, x, page=512):
        self.shape = x.shape
        self.dtype = x.dtype
        self.page = page
        self.encoded = []
        starts=[0]
        for a in range(0,len(x),page):
            rows = x[a:a+page]
            raw=transforms(rows)
            choices=[(0,raw[0])]+[(i+1,zlib.compress(data,6)) for i,data in enumerate(raw)]
            mode,data=min(choices,key=lambda pair:(align(1+len(pair[1])),len(pair[1]),pair[0]))
            payload=bytes([mode])+data
            self.encoded.append(payload.ljust(align(len(payload)),b"\0"))
            starts.append(starts[-1]+align(len(payload))//128)
        index=np.asarray(starts,dtype="<u8").tobytes()
        self.directory=index.ljust(align(len(index)),b"\0")
        self.payload=b"".join(self.encoded)
        assert np.array_equal(self.decode(),x)

    def decode(self):
        starts=np.frombuffer(self.directory,dtype="<u8",count=len(self.encoded)+1)
        rows=[]
        for j,(a,b) in enumerate(zip(starts[:-1],starts[1:])):
            record=self.payload[int(a)*128:int(b)*128]
            count=min(self.page,self.shape[0]-j*self.page)
            shape=(count,self.shape[1])
            mode=record[0]
            if mode==0:
                size=count*self.shape[1]*self.dtype.itemsize
                data=record[1:1+size]
                transform=0
            else:
                data=zlib.decompress(record[1:])
                transform=mode-1
            rows.append(from_transform(data,shape,self.dtype,transform))
        return np.concatenate(rows) if rows else np.empty(self.shape,dtype=self.dtype)

    def bill(self):
        return len(self.directory)+len(self.payload)

    def fingerprint(self):
        import hashlib
        return hashlib.sha256(self.directory+self.payload).hexdigest()

