#!/usr/bin/env python3
"""Reopen one append-maintained hull cache at the three structured sizes."""

import argparse
import json
import math
from pathlib import Path
import random
import sys

import numpy as np

from exact_growth import audit,grow,words
from hull_hybrid import HullAccess,pack_ball


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","cfg","family","cold","out"):
        ap.add_argument(name,type=Path)
    a=ap.parse_args()
    assert __debug__
    sys.path.insert(0,str(a.family))
    import paired_hull as h
    h.configure(a.repo,a.cfg)
    ref=json.loads(a.cold.read_bytes())["results"]
    q,k,v,center,books,bank,bits=words(h,ref[-1]["pool"])
    write=h.Writer(books,h.ph.Records(bank,bits),(0,1))
    radius=0.
    results=[]
    for row in ref:
        m=row["pool"]
        n=m+64
        old=write.raw_m
        radius=max(radius,float(h.iv.distance_upper(h.p.prior.decode(v[old:m]),center[None,:]).max()))
        tail=float(h.iv.distance_upper(h.p.prior.decode(v[m:n]),center[None,:]).max())
        write.write(k,m,v)
        index=HullAccess(h,write,q,0)
        exp=row["scaling"]
        plan=random.Random(9621451+17*m)
        budget=(1<<18)+1024*math.isqrt(math.isqrt(m**3))
        ball=pack_ball(h.p,center,max(radius,tail))
        replay,info=grow(h,index,q,k[:n],v[:n],m,n,exp,ball,budget,plan)
        for field in ("paid_K_B","paid_V_B","stops","pivot","actual_FP32_sha256","hit_hashes","fine_codes"):
            assert replay[field]==row[field]
        audit(h,q,k[:n],v[:n],info,replay)
        replay["fresh_rows"]=m-old
        replay["old_joint_raw_reads_if_fused"]=write.history[-1]["old_joint_raw_reads_if_fused_B"]
        replay["phase_bank_write_B"]=write.history[-1]["shared_phase_bank_write_B"]
        replay["published_value_radius"]=radius
        replay["word_ball_write_B"]=len(ball)
        replay["new_value_words_if_unfused_B"]=(m-old+64)*256
        replay["publication"]=write.history[-1]
        index.fine.clear()
        results.append(replay)
        print(m,replay["fresh_rows"],replay["paid_K_B"],replay["old_joint_raw_reads_if_fused"],flush=True)
    with a.out.open("x") as f:
        json.dump(dict(results=results,reference_sha256=h.p.prior.digest(a.cold),layout_sha256=h.p.prior.digest(
                       a.family/"paired_hull.py"),scope="One published synthetic BF16 cache through both append steps."),
                  f,indent=2,sort_keys=True,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    main()
