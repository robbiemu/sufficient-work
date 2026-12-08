"""Check whether nested coded-value prefixes leave room for a local certificate."""

from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

TILE = 128
HEADS = 6
ETA = .049
METADATA = 896
CLIP = (4,6,8)
ARGS = ("pg19-test-30312-32768","ruler-niah_multikey_1-seed-38-32768")
LAYERS = (0,1,6,9,13,18,20,27)
OFFSETS = (0,7,31,63)


def expand(words):
    return (words.astype("<u4") << 16).view("<f4").astype(float)


def align(n):
    return ((n+127)//128)*128


def streams(words):
    raw = expand(words)
    peak = np.abs(raw).max(axis=-1)
    norm = np.linalg.norm(raw,axis=-1)
    full = raw.copy()
    coarse = raw.copy()
    widths = np.full(len(raw),16,dtype=int)
    for width in CLIP:
        remaining = np.flatnonzero(widths == 16)
        bits = (1 << (width-1))-1
        scale = (peak[remaining]/bits).astype(np.float32).astype(float)
        reduced = raw[remaining]
        integer = np.zeros_like(reduced,dtype=int)
        nonzero = scale > 0
        integer[nonzero] = np.rint(reduced[nonzero]/scale[nonzero,None]).astype(int)
        integer = np.clip(integer,-bits,bits)
        restoration = integer * scale[:,None]
        accepted = np.linalg.norm(reduced-restoration,axis=-1) <= (ETA-1.e-12)*norm[remaining]
        where = remaining[accepted]
        widths[where] = width
        full[where] = restoration[accepted]
        if width > 4:
            step = 1 << (width-4)
            # Sign and high magnitude bits already suffice for the midpoint.
            center = np.sign(integer)*(np.abs(integer)//step*step+(step-1)/2)
            coarse[where] = (center * scale[:,None])[accepted]
        else:
            coarse[where] = restoration[accepted]

    base = 32 + (16*widths + 4*(widths<16)).reshape(-1,TILE).sum(axis=1)
    prefix = 32 + (16*np.where(widths==16,16,4)+4*(widths<16)).reshape(-1,TILE).sum(axis=1)
    suffix = (16*np.where(widths==16,0,widths-4)).reshape(-1,TILE).sum(axis=1)
    return raw,full,coarse,align(base),align(prefix),align(suffix)


def bounds(raw, full, coarse):
    error = (raw-coarse).reshape(-1,TILE,TILE)
    correction = expand((error.mean(axis=1).astype("<f4").view("<u4") >> 16).astype("<u2"))
    centered = error - correction[:,None,:]
    # Subtract the exact mean for the zero-sum weight residual term; bound the
    # separate stored-center rounding explicitly. This pilot is binary64.
    exact_mean = error.mean(axis=1)
    zero_mean = error - exact_mean[:,None,:]
    gram = zero_mean.transpose(0,2,1) @ zero_mean
    upper = np.sqrt(np.abs(gram).sum(-1).max(-1))
    mean_radius = np.linalg.norm(exact_mean-correction,axis=1)
    full_radius = np.linalg.norm(raw-full,axis=1).reshape(-1,TILE)
    norm2 = np.sum(raw*raw,axis=-1).reshape(-1,TILE)
    return centered, upper, mean_radius, full_radius, norm2


def select(estimate, full_error, z, energy, tail_z, tail_e, rolling):
    valid = np.zeros(z.shape[1],dtype=bool)
    used = np.zeros(z.shape[0])
    total_z, total_e = tail_z.copy(),tail_e.copy()
    # All heads in the group use the same physical tile mode.
    for i in reversed(range(z.shape[1])):
        if rolling:
            total_z += z[:,i]
            total_e += energy[:,i]
            room = ETA*np.sqrt(total_z*total_e)-used
        else:
            room = ETA*np.sqrt(z[:,i]*energy[:,i])
        valid[i] = bool(np.all(estimate[:,i] <= room))
        used += estimate[:,i] if valid[i] else full_error[:,i]
    assert np.all(used <= ETA*np.sqrt((tail_z+z.sum(1))*(tail_e+energy.sum(1)))+1.e-10)
    return valid


def case(path,context,layer):
    manifest=json.loads((path/context/"manifest.json").read_bytes())
    filename=f"layer_{layer:02d}.npz"
    source=path/context/filename
    assert sha256(source.read_bytes()).hexdigest() == manifest["layer_file_sha256"][filename]
    with np.load(source) as tape:
        positions=tape["query_positions"]
        arr_q,arr_k,arr_v=(tape[x] for x in ("q","k","v"))
    rows=[]
    for group in range(2):
        q,k,v=expand(arr_q[:,group*6:group*6+6]),expand(arr_k[:,group]),expand(arr_v[:,group])
        alts = {}
        for offset in OFFSETS:
            n=int(positions[offset])+1
            pool=(n-64)//TILE*TILE
            if pool not in alts:
                r,full,coarse,base,pre,suff=streams(arr_v[:pool,group])
                alts[pool]=(*bounds(r,full,coarse),base,pre,suff)
            centered,spectral,mean_error,full_radius,energy,base,pre,suff=alts[pool]
            scores=q[offset] @ k[:n].T / math.sqrt(TILE)
            wt=np.exp(scores-scores.max(axis=1,keepdims=True))
            t=wt[:,:pool].reshape(HEADS,-1,TILE)
            denom=t.sum(axis=2)
            q_lower=np.einsum("hti,ti->ht",t,energy)
            z_tail=wt[:,pool:].sum(axis=1)
            energy_tail=wt[:,pool:] @ np.sum(v[pool:n]**2,axis=1)
            exact_grant=np.linalg.norm(np.einsum("htn,tnd->htd",t,centered),axis=2)
            certified_estimate=denom*mean_error[None] + spectral[None]*np.linalg.norm(t-denom[:,:,None]/TILE,axis=2)
            baseline=np.einsum("hti,ti->ht",t,full_radius)
            assert np.all(exact_grant <= certified_estimate+1.e-10)
            choices={}
            incremental_dir=align(8*len(pre))
            for name,err in (("exact_error_grant",exact_grant),("gershgorin",certified_estimate)):
                # Ignore tiles with no refinement bytes to save. Taking the
                # full decoder uses the tighter complete-code residual bound.
                err=np.where(suff[None]>0,err,np.inf)
                for rolling in (False,True):
                    chosen=select(err,baseline,denom,q_lower,z_tail,energy_tail,rolling)
                    extra_writes=int((pre+suff+METADATA-base).sum()+incremental_dir) if offset==0 else 0
                    choices[f"{name}/{rolling}"]=dict(tiles=int(chosen.sum()),cold_delta_B=extra_writes,
                      paid_delta_B=int((pre+np.where(chosen,0,suff)+METADATA-base).sum()+incremental_dir+extra_writes),
                      headerless_delta_B=int((pre+np.where(chosen,0,suff)-base).sum()+incremental_dir))
            rows.append(dict(prompt=context,layer=layer,offset=offset,group=group,rows=n,tiles=len(pre),arms=choices))
    return rows


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("captures",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--case",action="append")
    p.add_argument("--layer",action="append",type=int)
    args=p.parse_args()
    receipt=[]
    for prompt in (args.case or ARGS):
        for layer in (args.layer or LAYERS):
            rows=case(args.captures,prompt,layer)
            receipt.extend(rows)
            print(prompt,layer, {name:(sum(r["arms"][name]["tiles"] for r in rows),
                                        sum(r["arms"][name]["paid_delta_B"] for r in rows))
                                  for name in rows[0]["arms"]},flush=True)
    args.output.write_text(json.dumps(dict(exports=receipt,source_sha256=sha256(Path(__file__).read_bytes()).hexdigest()),
                                      sort_keys=True,indent=2)+"\n")


if __name__ == "__main__":
    main()
