#!/usr/bin/env python3
"""Verify a sparse BF16 cache whose unchanged regional profiles hide any one leaf.

All 192 calibration directions are dense except for one coordinate. The first
128 directions are strictly diagonally dominant and span the full key space.
Two different pairings of signs have identical observed one-direction score
multisets at every anchor, with different attention outcomes for another query.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from kv_cert_intervals import down, scores, up
from kv_cert_reference import dense_reference_bounds
from kv_region_tree import RegionTree
from replay_kv_decoder_certificates import shifted_weights
from replay_kv_region_index import CHUNK, LEAF, RADIAL_KNOTS, Regions


WIDTH = 128
CHUNKS = 16


def calibration_bank():
    rows = np.arange(192)[:,None]
    columns = np.arange(WIDTH)
    signs = np.where((17*rows+31*columns)%7 < 3,1.,-1.)
    bank = signs/256.
    bank[WIDTH:] = signs[WIDTH:]/16.
    bank[np.arange(WIDTH),np.arange(WIDTH)] = 1.
    bank[np.arange(len(bank)),1+np.arange(len(bank))%2] = 0.
    if np.any((bank[:,1]!=0.) & (bank[:,2]!=0.)):
        raise AssertionError("each probe must miss at least one paired coordinate")
    if np.any(np.sum(np.abs(bank[:WIDTH]),axis=1)-1. >= 1.):
        raise AssertionError("the first square block must be strictly diagonally dominant")
    return bank


def chunk_keys(label=None, swap=1):
    token = np.arange(CHUNK)
    tag = token//LEAF
    sign = np.where(token%2==0,1.,-1.)
    keys = np.zeros((CHUNK,WIDTH))
    keys[:,0] = 32.*tag
    keys[:,1] = 8.*sign
    keys[:,2] = -8.*sign
    if label is not None:
        changed = tag==label
        keys[changed,1] = swap*8.*sign[changed]
        keys[changed,2] = swap*8.*sign[changed]
    return keys


def digest(array,dtype):
    return hashlib.sha256(np.ascontiguousarray(array,dtype=dtype).tobytes()).hexdigest()


def metadata(keys,bank):
    base = Regions.build(keys,bank)
    tree = RegionTree.build(base)
    tree.materialize(range(len(bank)),keys)
    tree.materialize_absolute(range(len(bank)),keys)
    radial = np.asarray([[base.radial_column(a,j,keys) for j in range(len(RADIAL_KNOTS))]
                         for a in range(len(bank))])
    ordered = keys[base.members]
    return {
        "member_offsets_u16":digest(base.members,"<u2"),
        "leaf_key_boxes_f32":digest([ordered.min(axis=1),ordered.max(axis=1)],"<f4"),
        "all_centers_bf16":digest(np.asarray(tree.center,dtype=np.float32).view(np.uint32)>>16,"<u2"),
        "all_radius_f32":digest(tree.radius,"<f4"),
        "all_centered_logmeans_f32":digest([tree.profiles[a] for a in range(len(bank))],"<f4"),
        "all_absolute_logmeans_f32":digest([tree.absolute_profiles[a] for a in range(len(bank))],"<f4"),
        "all_leaf_radial_logmeans_f32":digest(radial,"<f4"),
    }


def analytic_bounds():
    q = np.zeros((1,WIDTH))
    q[0,1:3] = 16.
    examples = np.zeros((4,WIDTH))
    examples[0,1:3] = [8.,-8.]
    examples[1,1:3] = [8.,8.]
    examples[2,1:3] = [-8.,-8.]
    examples[3,1:3] = [6.,6.]
    score = scores(q,examples)
    lo,hi = shifted_weights(score,score[1].max(axis=1))
    weak,plus,minus,local = range(4)
    n = CHUNKS*CHUNK
    weak_hi = up(n*hi[0,weak])
    weak_fraction = up(weak_hi/down(weak_hi+lo[0,local]))
    outside = up(up((n-LEAF)*hi[0,weak])+hi[0,local])
    leaf_lo = down((LEAF//2)*down(lo[0,plus]+lo[0,minus]))
    leaf_hi = up((LEAF//2)*up(hi[0,plus]+hi[0,minus]))
    strong_fraction = down(leaf_lo/up(leaf_lo+outside))
    separation = down(down(LEAF*down(lo[0,plus]-hi[0,minus]))/up(leaf_hi+outside))
    if 40.*weak_fraction>=1. or strong_fraction<=.999 or separation<=1.99:
        raise AssertionError("the interval margins must prove local-only success and strong separation")
    return q,examples[local],{"actual_local_only_omitted_upper":float(weak_fraction),
                              "changed_leaf_mass_lower":float(strong_fraction),
                              "two_output_separation_lower":float(separation),
                              "score_intervals":np.stack((score[0][0],score[1][0]),axis=1).tolist()}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--directed",action="store_true",
                        help="also enclose both full-cache outputs with integer and Decimal arithmetic")
    args = parser.parse_args()
    bank = calibration_bank()
    q,local,bounds = analytic_bounds()
    weak = chunk_keys()
    canonical = metadata(weak,bank)
    checked = 0
    for label in range(CHUNK//LEAF):
        for sign in (-1,1):
            changed = metadata(chunk_keys(label,sign),bank)
            if changed != canonical:
                raise AssertionError((label,sign,[k for k in canonical if canonical[k]!=changed[k]]))
            checked += 1
    reference = {}
    if args.directed:
        n = CHUNKS*CHUNK
        values = np.zeros((n+1,WIDTH))
        values[:n,3] = np.where(np.arange(n)%2==0,1.,-1.)
        for sign in (-1,1):
            keys = np.vstack((np.tile(weak,(CHUNKS,1)),local))
            keys[7*CHUNK:8*CHUNK] = chunk_keys(11,sign)
            ref = dense_reference_bounds(q,keys,values)
            reference[str(sign)] = [float(ref.lower[0,3]),float(ref.upper[0,3])]
        if reference["1"][0]-reference["-1"][1]<=1.99:
            raise AssertionError("independent dense output intervals fail to separate")
    report = {"width":WIDTH,"heads":6,"identical_queries":True,"historical_tokens":CHUNKS*CHUNK,
              "leaf":LEAF,"immutable_chunks":CHUNKS,"leaves_forced":CHUNKS*CHUNK//LEAF,
              "probe_count":len(bank),"full_rank_certificate":"strict diagonal dominance of first 128 probes",
              "tested_distinct_chunk_completions":checked,
              "covered_full_cache_completions":checked*CHUNKS,
              "region_header_families":canonical,"bank_sha256_f32":digest(bank,"<f4"),
              "bounds":bounds,"integer_decimal_output_intervals":reference}
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
