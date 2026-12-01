#!/usr/bin/env python3
"""Verify adjacent-summary prefixes on exact values of a binary NPZ input.

All Gram/signed cross moments, ridge, scaled weights and trajectory coefficients
are fractions. Square roots are bounded upward by integer arithmetic. Each
accepted scalar interval is closed and checked under ties-to-even clipping.
"""
import argparse
from fractions import Fraction as F
import hashlib
import json
from math import isqrt
from pathlib import Path
from time import perf_counter

import numpy as np


def upper_sqrt(v, precision):
    if v < 0:
        raise ValueError("negative squared norm")
    scaled = v.numerator << (2*precision)
    floor = isqrt(scaled // v.denominator)
    if floor*floor*v.denominator < scaled:
        floor += 1
    return F(floor, 1 << precision)


def dyadic_column(values):
    # binary32/64 values convert exactly to Python float. A column uses one
    # common power-of-two denominator, so its inner products are integer sums.
    ratios = [v.as_integer_ratio() for v in values.astype(np.float64, copy=False).tolist()]
    den = max(b for _,b in ratios)
    return [a*(den//b) for a,b in ratios], den


def exact_moments(x):
    squares, adjacent = [], []
    previous, prev_den = None, 1
    for j in range(x.shape[1]):
        values,den = dyadic_column(x[:,j])
        squares.append(F(sum(u*u for u in values), den*den))
        cross = 0 if previous is None else sum(u*v for u,v in zip(values,previous,strict=True))
        adjacent.append(F(cross, den*prev_den))
        previous,prev_den = values,den
    return squares,adjacent


def factors(sq,prev_sq,cross,beta,lam,n,precision):
    theta = cross/sq if sq else F(0)
    perp2 = prev_sq-cross*theta
    perp = upper_sqrt(perp2,precision)
    base = lam+sq
    lo,hi = 1/(base+beta),1/base
    if n == 1:
        center, radius = cross*lo, F(0)
    else:
        center = (lo+hi)*cross/2
        dp,dt = beta/(base*(base+beta)),beta/(lam*(lam+beta))
        radius = upper_sqrt(((dp*cross)**2+sq*dp*dt*perp2)/4,precision)
    ell = max(sq*lo,min(F(1,2),sq*hi))
    gain = upper_sqrt(ell*(1-ell)/lam,precision)
    return theta,perp,center,radius,gain


def code(s):
    return max(-3,min(3,round(s)))


def certify(x,w,expected,damping,precision):
    n,d = x.shape
    m = len(w)
    start=perf_counter()
    squares,adjacent = exact_moments(x)
    prep_seconds = perf_counter()-start
    energy=sum(squares,F(0))
    lam=damping*energy/d
    if lam<=0:
        raise ValueError("positive ridge required")
    maxabs=np.abs(w).max(1).astype(np.float64)
    rates=[F(3)/F(v) if v else F(1) for v in maxabs.tolist()]
    carry=[F(0)]*m
    remainder=[F(0)]*m
    counts=[0]*m
    code_rows=[bytearray() for _ in range(m)]
    first_failure=[None]*m
    beta=energy
    active=list(range(m))
    start=perf_counter()
    for j in range(d):
        beta-=squares[j]
        g,p,c,r,k=factors(squares[j],squares[j-1] if j else F(0),adjacent[j],beta,lam,n,precision)
        still=[]
        for i in active:
            weight=rates[i]*F(float(w[i,j]))
            center=weight-carry[i]*c
            radius=abs(carry[i])*r+k*remainder[i]
            left=code(center-radius)
            right=code(center+radius)
            if left!=right:
                first_failure[i]=dict(column=j,left_code=left,right_code=right,
                                      center_display=float(center),radius_upper_display=float(radius))
                continue
            if expected is not None and left!=int(expected[i,j]):
                raise AssertionError((i,j,left,int(expected[i,j])))
            counts[i]+=1
            code_rows[i].append(left & 255)
            remainder[i]+=abs(carry[i])*p
            carry[i]=(left-weight)+carry[i]*g
            still.append(i)
        active=still
        if not active:
            break
    return dict(shape=[n,d],outputs=m,scale_target="3 * exact input weight / exact row max; zero rows unchanged",
                damping_fraction=str(damping),ridge_numerator=str(lam.numerator),ridge_denominator=str(lam.denominator),
                sqrt_upper_fraction_bits=precision,prefix_lengths=counts,certified_codes=sum(counts),
                shortest=min(counts),total_codes=m*d,first_failure=first_failure,
                analytic_fixture_checked=expected is not None,
                prefix_codes_row_major_sha256=hashlib.sha256(b"".join(code_rows)).hexdigest(),
                exact_stat_seconds=prep_seconds,exact_screen_seconds=perf_counter()-start)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trace",type=Path,nargs="+",required=True)
    p.add_argument("--outputs",type=int,default=16)
    p.add_argument("--damping",type=F,default=F(1,50))
    p.add_argument("--precision",type=int,default=100)
    args=p.parse_args()
    if args.outputs<1 or args.damping<=0 or args.precision<8:
        p.error("positive counts and damping and at least 8 square-root fraction bits required")
    for path in args.trace:
        with np.load(path,allow_pickle=False) as z:
            x,w=z["activations"],z["weight"][:args.outputs]
            if (x.ndim!=2 or w.ndim!=2 or not n_and_d_match(x,w) or
                    x.dtype.kind!="f" or w.dtype.kind!="f" or
                    x.dtype.itemsize>8 or w.dtype.itemsize>8 or
                    not np.isfinite(x).all() or not np.isfinite(w).all()):
                raise ValueError("need nonempty, finite, compatible binary floating arrays of width at most 64 bits")
            expected=z["expected_codes"][:len(w)] if "expected_codes" in z else None
            result=certify(x,w,expected,args.damping,args.precision)
            result.update(trace=path.name,activation_dtype=str(x.dtype),weight_dtype=str(w.dtype))
            print(json.dumps(result,allow_nan=False),flush=True)


def n_and_d_match(x,w):
    return bool(x.shape[0] and x.shape[1] and w.shape[0] and x.shape[1]==w.shape[1])


if __name__=="__main__":
    main()
