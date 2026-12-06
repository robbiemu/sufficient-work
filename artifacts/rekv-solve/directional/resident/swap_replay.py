"""Run the verified batched replay with a bounded FP32 proposal rule."""

from functools import wraps
from hashlib import sha256
import json
from pathlib import Path
from struct import unpack

import numpy as np

import batched
import replay_dispatch

F = np.float32


def decode_live(packet, mass, distance, scale):
    words = unpack("<16Q", packet)
    header = sum(((word >> 11) & 31) << (5*j) for j,word in enumerate(words))
    count = (header >> 7) & 31
    ids = np.array([word & 2047 for word in words[:count]], dtype=int)
    if header & 1:
        shifts = unpack("<4h",(header >> 16).to_bytes(8,"little"))
        heads = np.array([(header >> 1) & 7, (header >> 4) & 7])
        quants = np.array([[(word >> (16+12*j)) & 4095 for word in words[:count]]
                           for j in range(4)], dtype=F)
        block = np.ldexp(quants,(np.array(shifts,dtype=int)-12)[:,None])
        gain = np.zeros((6,count),dtype=F)
        z, dist = (np.asarray(x,dtype=F)[heads,None] for x in (mass,distance))
        gain[heads] = (block[:2]+block[2:]*dist)/(F(scale)*z)
    else:
        quants = np.array([[(word >> (16+8*j)) & 255 for word in words[:count]]
                           for j in range(6)],dtype=F)
        gain = np.where(quants==0,F(0),np.exp2((quants-F(285))/F(16)))
    if not np.isfinite(gain).all():
        raise ArithmeticError("invalid FP32 proposal weights")
    return ids,gain


def clipped_scores(gain, need):
    ratio = gain/np.maximum(need[:,None],F(1.e-10))
    return np.minimum(ratio,F(1)).sum(0)+F(.001)*(ratio/(1+ratio)).sum(0)


def improve(gain, need, seed):
    for _ in range(2):
        other = np.setdiff1d(np.arange(gain.shape[1]),seed)
        if not len(seed) or not len(other):
            break
        total = gain[:,seed].sum(1)
        old = (total-need).min()
        choices = total[:,None,None]-gain[:,seed,None]+gain[:,None,other]
        margins = (choices-need[:,None,None]).min(axis=0)
        out,in_ = np.unravel_index(int(margins.argmax()),margins.shape)
        if margins[out,in_] <= old+F(1.e-14):
            break
        seed = seed.copy()
        seed[out] = other[in_]
    return seed


def build_seed(gain, need):
    active = np.flatnonzero(need>0)
    if len(active)<=1:
        head = need.argmax()
        ranked = np.argsort(-gain[head],kind="stable")
        return ranked[:np.searchsorted(gain[head,ranked].cumsum(),need[head])+1]

    gain = gain[active]
    scale = np.maximum(gain.max(axis=1),F(1.e-10))
    g, target = gain/scale[:,None],need[active]/scale
    candidates = np.arange(g.shape[1])
    if np.any(g.sum(1)<target):
        return candidates

    seed = []
    remaining = target.copy()
    while len(candidates) and remaining.max()>0:
        failing = remaining>0
        best = clipped_scores(g[failing][:,candidates],remaining[failing]).argmax()
        selected = candidates[best]
        seed.append(selected)
        candidates = np.delete(candidates,best)
        remaining -= g[:,selected]
    seed = improve(g,target,np.asarray(seed,dtype=int))
    if len(seed)>1:
        without = g[:,seed].sum(1)[:,None]-g[:,seed]
        drop = (without-target[:,None]).min(axis=0).argmax()
        smaller = improve(g,target,np.delete(seed,drop))
        if np.all(g[:,smaller].sum(1)>=target):
            seed = smaller
    seed = np.sort(seed)
    return seed[np.argsort(-g[:,seed].sum(0))]


def proposal(ids, gain, need):
    need = need.astype(F)
    seed = build_seed(gain,need)
    if len(seed)==len(ids):
        return ids[seed]
    available = np.ones(len(ids),dtype=bool)
    available[seed] = False
    left = need-gain[:,seed].sum(1)
    order = list(seed)
    while available.any():
        tail = np.flatnonzero(available)
        peak = left.max()
        d = left if peak>0 else left-peak+F(.00001)
        failing = np.flatnonzero(d>0)
        if len(failing)==1:
            best = gain[failing[0],tail].argmax()
        else:
            best = clipped_scores(gain[failing][:,tail],d[failing]).argmax()
        page = tail[best]
        available[page] = False
        order.append(page)
        left -= gain[:,page]
    return ids[order]


def main():
    here = Path(__file__).resolve().parent
    freeze = json.loads((here/"swap-freeze.json").read_text())
    assert sha256(Path(__file__).read_bytes()).hexdigest() == freeze["proposal_sha256"]
    init, old_decode, old_order = batched.initial,batched.decode,batched.order

    @wraps(init)
    def prepare(*args, **kwargs):
        # Preserve the shared prefix and every initial-only forecast.
        batched.decode,batched.order = old_decode,old_order
        try:
            return init(*args,**kwargs)
        finally:
            batched.decode,batched.order = decode_live,proposal

    batched.initial = prepare
    try:
        replay_dispatch.main()
    finally:
        batched.initial,batched.decode,batched.order = init,old_decode,old_order


if __name__=="__main__":
    main()
