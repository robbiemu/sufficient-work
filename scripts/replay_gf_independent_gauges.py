#!/usr/bin/env python3
"""Explore clipped exact gauges in 2x2 using a fixed-factor moment oracle.

The outer search is heuristic. All reported upper witnesses are checked again
with rational arithmetic and do not assert global optimality.
"""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path

import numpy as np
from scipy.optimize import differential_evolution

from exact_tc_c4_coupled import determinant, inverse, multiply


def clip(x):
    return min(F(1), max(F(-1), x))


def interval(a, b):
    lo, hi = max(F(0), abs(a)+abs(b)-1), min(abs(a), abs(b))
    return (lo, hi) if a*b >= 0 else (-hi, -lo)


def exact_values(x, y, k):
    a, b, c, d = (clip(v) for v in x)
    e, f, g, h = (clip(v) for v in y)
    u = [interval(a, b), interval(c, d)]
    v = [interval(e, g), interval(f, h)]
    ux = [sum(row[i] for row in u) for i in (0, 1)]
    vy = [sum(row[i] for row in v) for i in (0, 1)]
    mean = multiply((a,b,c,d), (e,f,g,h))
    constant = sum(v*v-2*v*w for v,w in zip(k, mean))
    constant += (abs(a)+abs(c))*(abs(e)+abs(f))+(abs(b)+abs(d))*(abs(g)+abs(h))
    return (
        constant+2*min(z*w for z in ux for w in vy),
        constant+2*(a*b+c*d)*(e*g+f*h),
    )


def rounded_costs(values, t):
    a, b, c, d = np.asarray(values)
    s = 1-t
    det = a*d-b*c
    valid = np.abs(det) > 1e-13
    q = np.where(valid, det, 1.0)
    e = (s*d-t*b)/q
    f = (t*d-s*b)/q
    g = (t*a-s*c)/q
    h = (s*a-t*c)/q
    a,b,c,d,e,f,g,h = (np.clip(x, -1, 1) for x in (a,b,c,d,e,f,g,h))
    mean_diag = a*e+b*g+c*f+d*h
    mean_off = a*f+b*h+c*e+d*g
    base = 2*(s*s+t*t)-2*(s*mean_diag+t*mean_off)
    base += (np.abs(a)+np.abs(c))*(np.abs(e)+np.abs(f))
    base += (np.abs(b)+np.abs(d))*(np.abs(g)+np.abs(h))

    def ranges(a,b):
        lo = np.maximum(0, np.abs(a)+np.abs(b)-1)
        hi = np.minimum(np.abs(a),np.abs(b))
        return np.where(a*b>=0, lo, -hi), np.where(a*b>=0,hi,-lo)

    a0,a1 = ranges(a,b)
    b0,b1 = ranges(c,d)
    c0,c1 = ranges(e,g)
    d0,d1 = ranges(f,h)
    xlo,xhi,ylo,yhi = a0+b0,a1+b1,c0+d0,c1+d1
    corner = np.minimum.reduce([xlo*ylo,xlo*yhi,xhi*ylo,xhi*yhi])
    return np.where(valid,base+2*corner,1e3), np.where(valid,base+2*(a*b+c*d)*(e*g+f*h),1e3)


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--iterations", default=350, type=int)
    args = parser.parse_args()
    outputs = {}
    for t in map(F, ("1/8","1/4","3/8","7/16","15/32")):
        s=1-t
        target=(s,t,t,s)
        direct=4*t*(1-t)
        pair={}
        for mode, objective_index in (("independent_factors",0),("independent_coefficients",1)):
            best,error= None,direct
            values = []
            for radius in (2,12,60):
                for seed in (23,42,83):
                    res = differential_evolution(
                        lambda z: rounded_costs(z,float(t))[objective_index],
                        [(-radius,radius)]*4, vectorized=True, updating="deferred",
                        popsize=16, seed=seed, maxiter=args.iterations,
                        tol=1e-10, polish=False,
                    )
                    values.append(dict(radius=radius,seed=seed,float_value=float(res.fun)))
                    for denominator in (32,512,2**18):
                        x = tuple(F(float(v)).limit_denominator(denominator) for v in res.x)
                        if not determinant(x):
                            continue
                        y = multiply(inverse(x),target)
                        value = exact_values(x,y,target)[objective_index]
                        if value < error:
                            best,error=(x,y),value
            pair[mode]=dict(clip_free=str(direct),best_rational=str(error),witness=best,search=values)
        outputs[str(t)]=pair
        print(t, [(x,v["best_rational"]) for x,v in pair.items()], flush=True)
        args.output.write_text(json.dumps(outputs,indent=2,default=str)+"\n")


if __name__ == "__main__":
    run()
