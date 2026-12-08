#!/usr/bin/env python3
"""Reuse the published mixed fourier root retained IDs with fresh exact regional grants."""
import os
from pathlib import Path
import sys

import numpy as np

import scaled_pick as a
import slack as sl

repo, raw, cfg, output = map(Path,sys.argv[1:5])
source=repo/'artifacts/kv-cache-reuse/rolling-pilots/native-discovery-follow-up/aggregate'
os.environ['K_ROOT_REPO']=str(repo)
os.environ['K_ROOT_RAW']=str(raw)
os.environ['K_ROOT_CONFIG']=str(cfg)
os.environ['K_ROOT_OUTPUT']=str(output.parent)
os.environ['K_ROOT_LENGTH']='65536'
os.environ['K_ROOT_CAL']='all'
sys.path.insert(0,str(source))
import native_input as old
masks=[old.calibrated(h,7000,768)[1] for h in (0,1)]
for phase,mask in enumerate(masks):
    prior=Path('/private/tmp/k-native-aggregate.qbqfV3TE/frozen-65536-all')/f'physical-7000-{phase}'/'rank.bin'
    if prior.exists():
        assert np.array_equal(mask,np.fromfile(prior,dtype='<u2'))
    assert len(mask)==7768 and np.all(np.diff(mask)>0)
base=a.policy
def policy(kind,size,rank,m,n,m0):
    if kind=='fourier':
        offset=n-m0-65
        assert m0==65024 and offset in (0,127,255,383) and size==7768
        mask=masks[int(offset>191)]
        return np.r_[mask,np.arange(m0,n)], a.align(mask.nbytes // mask.dtype.itemsize * 2)
    return base(kind,size,rank,m,n,m0)
a.policy=policy
sl.verify=a.verify
sl.a=a
a.verify=sl.compared
a.main()
