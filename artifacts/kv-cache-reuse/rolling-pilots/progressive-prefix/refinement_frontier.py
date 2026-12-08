#!/usr/bin/env python3
"""Granted-stop screen for a split bit plane and the existing BF16 rank suffix."""
import argparse
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np

REPO = Path.cwd()
sys.path.insert(0, str(REPO / "artifacts/kv-cache-reuse/rolling-pilots/projection"))
import replay_projection as prior

prior.imports(REPO)
from kv_bf16_rank_suffix import bf16_bin_orders
from kv_cert_intervals import box_scores

ref = prior.ref
D, PAGE, LINE, ROW = ref.D, ref.PAGE, ref.LINE, ref.ROW


def ceil_line(x):
    return (int(x) + LINE - 1)//LINE*LINE


def load_producer(path):
    spec = importlib.util.spec_from_file_location("three_bit_row_reader", path)
    producer = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(producer)
    return producer


def make_boxes(q, keys, producer):
    """Return nested directed boxes and exact rank lengths for every seal."""
    lows, highs, rank_bytes = {b: [] for b in (2, 3, 4)}, {b: [] for b in (2, 3, 4)}, []
    ordinal = keys ^ np.where(keys < 0x8000, np.uint16(0x8000), np.uint16(0xffff))
    cols = np.arange(D)[None, :]
    for start in range(0, len(keys), PAGE):
        page = keys[start:start+PAGE]
        payload = producer.encode(page)
        lower, upper, code = producer.boxes(payload[:producer.HEADER_B], payload[producer.HEADER_B:])
        x = prior.decode(page)
        lo, hi = prior.decode(np.frombuffer(payload[:producer.HEADER_B],dtype="<u2").reshape(2,D))
        cuts = producer.endpoints(lo, hi)
        group2 = code & 6
        lo2 = np.where(group2 == 0, lo, prior.down(cuts[group2, cols]))
        hi2 = np.where(group2 == 6, hi, prior.up(cuts[group2+2, cols]))
        t = np.arange(17, dtype=np.float64)[:, None]
        cuts4 = np.ldexp(lo * (16-t), -4) + np.ldexp(hi*t, -4)
        assert np.array_equal(cuts4[::2],cuts)
        middle = cuts4[2*code+1,cols]
        after_mid = x >= middle
        lo4 = np.where(after_mid, prior.down(middle), lower)
        hi4 = np.where(after_mid, upper, prior.up(middle))
        assert np.all(lo2 <= lower) and np.all(lower <= lo4) and np.all(lo4 <= x)
        assert np.all(x <= hi4) and np.all(hi4 <= upper) and np.all(upper <= hi2)
        rank_first, rank_last = bf16_bin_orders(lower, upper)
        assert np.all(rank_first <= ordinal[start:start+PAGE]) and np.all(
            ordinal[start:start+PAGE] <= rank_last)
        widths = np.frexp((rank_last-rank_first).astype(np.float64))[1]
        rank_bytes.extend(((widths.sum(1)+7)//8).tolist())
        for depth, l, u in ((2,lo2,hi2),(3,lower,upper),(4,lo4,hi4)):
            below, above = box_scores(q,l,u)
            lows[depth].append(below[0])
            highs[depth].append(above[1])
    return {b:(np.concatenate(lows[b],axis=1),np.concatenate(highs[b],axis=1))
            for b in lows}, np.array(rank_bytes)


def touched_ranges(mask, offsets):
    r = np.flatnonzero(mask)
    start, stop = offsets[r], offsets[r+1]
    assert np.all(stop >= start)
    present = stop > start
    left, right = start[present]//LINE, (stop[present]+LINE-1)//LINE
    return LINE*int(np.maximum(0, right - np.maximum(left, np.r_[0,right][:-1])).sum())


def one_plane(mask):
    assert D//8 == 16
    return LINE*int(mask.reshape(-1, LINE//(D//8)).any(1).sum())


def endpoint(q, words, source, signed_B, producer):
    m, n = source["m"], source["n"]
    exact = q @ prior.decode(words[:n]).T / math.sqrt(D)
    pivot = exact.max(1)
    tape = ref.ClockForest(ref.dyadic_roots(m), ref.seed_for(tuple(source[k] for k in
                 ("model","workload","nominal","layer","group","position")),0)).complete(m)
    baseline = source["replicas"][0]
    assert prior.sha(tape.astype("<f8").tobytes()) == baseline["shared_mark_sha256"]
    levels = np.asarray(baseline["stops"]["entry"]["levels"])
    tau = ref.GRID[levels,None]
    w = np.exp(exact[:,:m]-pivot[:,None])
    sample = (w >= tau*tape).any(0)
    assert prior.sha(sample.tobytes()) == baseline["stops"]["entry"]["union_sha256"]
    boxes, rank_bytes = make_boxes(q,words[:m],producer)
    candidates, refine, slack = {}, {}, {}
    for b, (lower, upper) in boxes.items():
        assert np.all(lower <= exact[:,:m]) and np.all(exact[:,:m] <= upper)
        bounds = np.exp(np.minimum(0.,upper-pivot[:,None]))
        low_w = np.exp(lower-pivot[:,None])
        hit_upper = (bounds >= tau*tape)
        assert np.all(hit_upper[:,sample] | (w[:,sample] < tau*tape[sample]))
        candidates[b] = hit_upper.any(0)
        first_possible = np.searchsorted(-ref.GRID,-bounds/tape)
        first_certified = np.searchsorted(-ref.GRID,-low_w/tape)
        # The ideal fixed-stop minimum buys rows whose exact first-entry
        # decision is ambiguous or whose eventual heavy weight must be read.
        exact_work = (hit_upper & (first_possible != first_certified)) | (bounds >= tau)
        refine[b] = exact_work.any(0)
        assert np.all(candidates[b] | ~refine[b])
        slack[b] = float(np.median(upper-exact[:,:m]))
    assert np.all(candidates[2] | ~candidates[3]) and np.all(candidates[3] | ~candidates[4])
    header = (m//PAGE)*producer.HEADER_B
    initial2 = header + 2*(m*D//8)
    initial3 = header + 3*(m*D//8)
    tail = (n-m)*ROW
    ranks = np.r_[0, np.cumsum(rank_bytes)]
    page_dir = ceil_line(4*(m//PAGE+1))
    rank_store = initial3 + ceil_line(ranks[-1]) + page_dir
    return dict(offset=source["offset"], pool=m, tail=n-m, sampled=int(sample.sum()), signed_B=signed_B,
                row_upper_median_slack=slack,
                candidate_rows={b:int(mask.sum()) for b,mask in candidates.items()},
                necessary_fixed_grid_exact_rows={b:int(mask.sum()) for b,mask in refine.items()},
                all_three_bit_index_B=initial3, all_two_bit_index_B=initial2,
                one_bit_refine_after_2_B=one_plane(candidates[2]),
                one_bit_refine_after_3_B=one_plane(candidates[3]),
                one_bit_refine_after_3_ambiguous_B=one_plane(refine[3]),
                two_then_three_direct_B=initial2 + one_plane(candidates[2]) + int(candidates[3].sum())*ROW + tail,
                three_then_four_direct_B=initial3 + one_plane(candidates[3]) + int(candidates[4].sum())*ROW + tail,
                three_then_four_ambiguity_only_direct_B=initial3 + one_plane(refine[3]) +
                    int((refine[3] & refine[4]).sum())*ROW + tail,
                rank_mean_row_B=float(rank_bytes.mean()),
                rank_max_row_B=int(rank_bytes.max()),
                rank_stored_K_plus_three_bit_index_B=rank_store,
                raw_stored_K_plus_three_bit_index_B=initial3+m*ROW,
                rank_three_bit_query_B=initial3+page_dir+touched_ranges(candidates[3],ranks)+tail)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("producer",type=Path)
    parser.add_argument("archive",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    producer=load_producer(args.producer)
    assert prior.digest(args.archive)==prior.TEST_SHA
    source_path=REPO/prior.INDEX/"rows/smollm3/pg19-65536/layer_17.json.gz"
    source=prior.read_json_gz(source_path)["rows"]
    with np.load(args.archive,allow_pickle=False) as z:
        q=prior.decode(z["q"][[0,-1],:4])
        words=z["k"][:,0].copy()
    path = REPO / "artifacts/kv-cache-reuse/rolling-pilots/native-buckets/receipt.json"
    comparison = json.loads(path.read_text())["queries"]
    results = [endpoint(q[i],words,s,comparison[i]["signed_selective"]["total_K_B"],producer)
               for i,s in enumerate(source)]
    args.output.write_text(json.dumps(results,indent=2,sort_keys=True)+"\n")
    print(json.dumps(results,indent=2,sort_keys=True),flush=True)


if __name__ == "__main__":
    main()
