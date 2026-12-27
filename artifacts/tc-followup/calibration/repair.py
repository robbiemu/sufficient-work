"""Dyadic BF16 product. Match a compact dense baseline and a sparse repair.

Raw BF16 values reside in float32 arrays. All local arithmetic beyond the
checked proposal, digit products and reconstruction uses exact integers.
"""
from ctypes import CDLL, c_int
from pathlib import Path
from types import SimpleNamespace
from time import perf_counter
import numpy as np

import centers
import dyadic as dy


class Fallback(Exception):
    """The input exceeds the short-integer format."""


def load(path):
    def array(dtype, ndim, write=False):
        flags = ("C_CONTIGUOUS", "ALIGNED")
        return np.ctypeslib.ndpointer(dtype=dtype, ndim=ndim,
            flags=flags+(("WRITEABLE",) if write else ()))

    lib=CDLL(str(Path(path).resolve()))
    f,d=array(np.float32,2),array(np.float64,2)
    i=array(np.int32,1)
    meta=array(np.int32,2)
    lib.split_bf.argtypes=[f,c_int,c_int,c_int,array(np.float64,2,True),
        array(np.float64,2,True),array(np.float64,1,True),array(np.int32,2,True)]
    lib.encode_bf.argtypes=[f,array(np.float32,1),c_int,c_int,c_int,
                             array(np.int8,2,True),array(np.int32,1,True)]
    lib.combine_bf.argtypes=[c_int]*4+[d,c_int,meta,meta,i,i,d,d,d,d,array(np.uint64,3,True)]
    lib.losses_bf.argtypes=[c_int,c_int,array(np.uint64,3),array(np.int32,4),
                              array(np.int64,2),array(np.int64,2),array(np.uint64,5,True)]
    for fn in [lib.split_bf,lib.encode_bf,lib.combine_bf,lib.losses_bf]:
        fn.restype=c_int
    return lib


def status(result):
    if result==1:
        raise Fallback
    if result:
        raise ArithmeticError(result)


def scales(mx,divisor):
    v=np.where(mx==0,divisor,mx)
    # Check nearest-even and both saturated cells in original dyadic units.
    h=np.clip(v/divisor,dy.FP16_MIN,dy.FP16_MAX).astype(np.float16)
    z=h.astype(np.float64)
    prev=np.nextafter(h,np.float16(0)).astype(np.float64)
    with np.errstate(over="ignore"):
        succ=np.nextafter(h,np.float16(np.inf)).astype(np.float64)
    left,right=(prev+z)*(divisor/2),(z+succ)*(divisor/2)
    even=h.view(np.uint16)%2==0
    assert ((z==dy.FP16_MIN)|(v>left)|((v==left)&even)).all()
    assert ((z==dy.FP16_MAX)|(v<right)|((v==right)&even)).all()
    units=np.ldexp(z,24).astype(np.int64)
    assert np.array_equal(np.ldexp(units.astype(float),-24),z)
    return z.astype(np.float32),units


def split(lib,a,peak):
    m,k=a.shape
    if not 1<=m<=8192 or not 1<=k<=8192:
        raise Fallback
    w=(53-(k-1).bit_length())//2
    assert k*((1<<w)-1)**2 < 1<<53
    hi,lo=(np.empty((m,k),np.float64) for _ in range(2))
    mx=np.empty(m,np.float64)
    info=np.empty((m,3),np.int32)
    t=perf_counter()
    status(lib.split_bf(a,m,k,w,hi,lo,mx,info))
    index=np.flatnonzero(info[:,2])
    loc=np.full(m,-1,np.int32)
    loc[index]=np.arange(len(index))+m
    total=int(info[:,2].sum())
    t1=perf_counter()
    codes=[]
    for divisor in (peak,peak+1):
        step,unit=scales(mx,divisor)
        word=np.empty((m,k),np.int8)
        counts=np.empty(2,np.int32)
        status(lib.encode_bf(a,step,m,k,peak,word,counts))
        report=dict(zeros=int((mx==0).sum()),ties=int(counts[0]),saturated=int(counts[1]),
                    gram_bits=16+k*(4 if peak==7 else 8))
        codes.append((word,unit,report))
    words,units,report=centers.side(codes)
    return SimpleNamespace(hi=hi,lo=lo,info=info,index=index,loc=loc,n=total,
        raw=a,words=words,units=np.stack(units),report=report,split_s=t1-t,width=w)


def compact(rec):
    if not len(rec.index):
        return rec.hi
    return np.vstack([rec.hi,rec.lo[rec.index]])


def product(lib,a,b,route):
    start=perf_counter()
    m,k=a.hi.shape
    assert b.hi.shape==(64,k) and a.width==b.width and route in ("compact","repair","force")
    e=min(-48,int(a.info[:,0].min())+int(b.info[:,0].min()))
    sparse=route=="force" or (route=="repair" and 128*a.n+m*b.n<=m*k)
    t=perf_counter()
    if sparse:
        u,v=a.hi,b.hi
    else:
        u,v=compact(a),compact(b)
    ready=perf_counter()
    grid=u @ v.T
    t1=perf_counter()
    pair=np.empty((m,64,2),np.uint64)
    status(lib.combine_bf(m,k,e,int(sparse),grid,len(v),a.info,b.info,a.loc,b.loc,
                          a.hi,a.lo,b.hi,b.lo,pair))
    end=perf_counter()
    return pair,e,dict(unit=e,width=a.width,used="repair" if sparse else "compact",
        trailing=[a.n,b.n],rows=[len(a.index),len(b.index)],
        dense_shape=[len(u),len(v),k],repair_products=128*a.n+m*b.n if sparse else 0,
        seconds=dict(decision=t-start,stack=ready-t,dot=t1-ready,finish=end-t1))


def costs(lib,y,e,dots,a,b):
    m=len(y)
    assert y.shape==(m,64,2) and dots.shape==(2,m,2,64) and m%64==0
    assert a.units.shape==(2,m) and b.units.shape==(2,64)
    # For any result of the checked int8 contraction. Use the entire int32 range.
    shift=-48-e
    bound=(1<<31)*int(a.units.max())*int(b.units.max())
    if not 0<=shift<=117 or (bound<<shift)>=(1<<118):
        raise Fallback
    sums=np.zeros((m//64,8,2,2,4),np.uint64)
    status(lib.losses_bf(m,shift,y,dots,a.units,b.units,sums))
    # Reassemble portable numeric digits, independent of the CPU byte order.
    return ((((sums[...,3].astype(object)*(1<<64)+sums[...,2])*(1<<64)+sums[...,1])*
            (1<<64)+sums[...,0])*(1<<(532+2*e))).tolist()


def at(p):
    return int(p[0])+(int(p[1])-(int(p[1])>>63)*(1<<64))*(1<<64)


class Sample:
    def __init__(self,y):
        self.y=y

    def __getitem__(self,idx):
        return at(self.y[idx])


if not __debug__:
    raise RuntimeError("Assertions are required")
