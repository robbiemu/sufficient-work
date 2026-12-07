from argparse import ArgumentParser
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np


PACKET = Path(__file__).resolve().parent
PROMPT7 = 'pg19-test-28988-32768'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()) if path.suffix == '.gz' else path.read_bytes())


def unpack(words):
    return (words.astype(np.uint32) * 65536).view(np.float32).astype(np.float64)


def load(manifest, captures, prompt, layer):
    pin = next(row for row in read(manifest)['prompts'] if row['id'] == prompt)
    leaf = f'layer_{layer:02}.npz'
    path = captures / prompt / leaf
    assert sha(path) == pin['layer_file_sha256'][leaf]
    with np.load(path) as data:
        positions = data['query_positions'].tolist()
        assert positions == pin['query_positions']
        return unpack(data['q']), unpack(data['k']), positions


def integer_coefficient(value):
    numerator, denominator = float(value).as_integer_ratio()
    assert (1 << 133) % denominator == 0
    return numerator * ((1 << 133) // denominator)


def rank_packing(name, manifest, captures, prompt, layer, head):
    reference_receipt = read(PACKET / name)
    assert sha(manifest) == reference_receipt['evaluation_manifest_sha256']
    row = next(r for r in reference_receipt['rows'] if (r['prompt'],r['layer'],r['head']) == (prompt,layer,head))
    raw_q, raw_k, pos = load(manifest, captures, prompt, layer)
    dim = raw_q.shape[-1]
    pool = ((pos[0] + 1 - 64) // 128) * 128
    count = reference_receipt['key_witness_positions']
    indices = [i * (pool - 1) // (count - 1) for i in range(count)]
    q = raw_q[:64,head]
    k = raw_k[indices,head//6]
    scores = q @ k.T
    centered = (np.eye(len(q)) - np.ones((len(q), len(q))) / len(q)) @ scores
    centered = (centered - centered.mean(1,keepdims=True)) / math.sqrt(dim)
    eigenvalues = np.maximum(np.linalg.eigvalsh(centered @ centered.T), 0)[::-1]
    ranks = {}
    for width in (1,2,3):
        limit = len(q)*len(k)*(width*math.log(2)/2)**2
        rank = next(r for r in range(len(q)+1) if math.fsum(eigenvalues[r:]) <= limit)
        assert rank == row['necessary_affine_ranks'][f'{width}ln2']
        ranks[width] = [rank, math.fsum(eigenvalues[max(rank-1,0):]),limit,math.fsum(eigenvalues[rank:])]
    queries = [[integer_coefficient(v) for v in x] for x in q]
    keys = [[integer_coefficient(v) for v in x] for x in k]
    best = None
    for a,b in itertools.combinations(row['packing_indices'],2):
        difference = scores[a] - scores[b]
        lower, upper = map(int,(np.argmin(difference), np.argmax(difference)))
        width = sum((u-v)*(x-y) for u,v,x,y in zip(queries[a],queries[b],keys[upper],keys[lower]))
        assert width > 0 and 25*width**2 > 49*dim*(1 << 532)
        best = width if best is None else min(best,width)
    print('pack/rank',prompt, layer,head,'pack pairs',math.comb(len(row['packing_indices']),2),
          'pack',len(row['packing_indices']),'exact min witness', best / ((1 << 266)*math.sqrt(dim)), 'rank, prior tail, cutoff, accepted tail',ranks,flush=True)


def partition(values, width):
    groups = {}
    for i,x in enumerate(values):
        groups.setdefault(math.floor(x/width),[]).append(i)
    return groups


def check_bucket(root, manifest, captures):
    r = read(PACKET / 'seventh-buckets-fixed.json.gz')
    ref = next(x for x in r['calls'] if (x['prompt'],x['layer'],x['group'],x['offset']) == (PROMPT7,0,0,54))
    q, k, pos = load(manifest, captures, PROMPT7, 0)
    q, k = q[:,:6],k[:,0]
    n = pos[54] + 1
    pool = 128*((n-64)//128)
    assert (pool, n) == (ref['pool'], ref['rows'])
    signed_path = root / 'kv-key-discovery/signed-panel.json.gz'
    stop_path = root / 'kv-bridge/stops_first_entry.json.gz'
    assert r['inputs'] == {p.name:sha(p) for p in (manifest,signed_path,stop_path)}
    def matching(rows):
        return next(x for x in rows if (x['prompt'],x['layer'],x['group'],x['position']) == (PROMPT7,0,0,pos[54]))
    signed = matching(read(signed_path)['rows'])
    stops = matching(read(stop_path)['rows'])['methods']['first_entry']
    assert signed['levels'] == stops['levels']
    assert signed['methods']['row/signed/0-1-2-3-7']['paid_key_bytes'] == ref['signed_B']
    qs = q[54] @ k[:n].T / math.sqrt(k.shape[-1])
    cold = q[0] @ k[:pool].T / math.sqrt(k.shape[-1])
    np.testing.assert_allclose(np.exp(np.minimum(0, qs[:,:pool] - (qs.max(axis=1) - np.array(stops['levels'])*math.log(2)/4)[:,None])).max(0).sum(),ref['true_expected_pool'])
    for name in ('granted_current_bands','granted_cold_band_max','cold_band_box'):
        marks = np.zeros(pool)
        index_B = heads_B = proposals = 0
        current = name == 'granted_current_bands'
        box = name == 'cold_band_box'
        for h,level in enumerate(stops['levels']):
            cutoff = qs[h].max() - math.log(2)*level/4
            buckets = partition(qs[h,:pool] if current else cold[h], .5)
            heads_B += math.ceil((16+512*box) * len(buckets)/128) * 128
            for code, bucket in buckets.items():
                cap = max(qs[h,bucket])
                if box:
                    l,u = k[bucket].min(axis=0),k[bucket].max(axis=0)
                    anchor_bound = (code+1)*.5 + math.fsum(max(a*d,b*d) for a,b,d in zip(l,u,q[54,h]-q[0,h])) / math.sqrt(k.shape[-1])
                    box_bound = math.fsum(max(a*d,b*d) for a,b,d in zip(l,u,q[54,h])) / math.sqrt(k.shape[-1])
                    bound = min(anchor_bound,box_bound)
                    assert bound >= cap - 1e-10
                    cap = max(cap,bound)
                p = math.exp(min(0.,cap-cutoff))
                heavy = p >= .5
                marks[bucket] = np.maximum(marks[bucket],1. if heavy else p)
                proposals += len(bucket)*(1+math.log(2) if heavy else -math.log1p(-p))
                for start in range(0,len(bucket),32):
                    line = bucket[start:start+32]
                    index_B += 128 * (1 if heavy else 1-math.prod([1-p]*len(line)))
        raw_B = 256*(n - pool + math.fsum(marks))
        receipt = ref['arms'][f'{name}/0.5']
        measured = [raw_B,index_B,heads_B,raw_B+index_B+heads_B,proposals]
        np.testing.assert_allclose(measured,[receipt[x] for x in ('exact_K_B','index_B','headers_B','total_B','proposal_work_bound')],rtol=1e-11)
        print('bucket',name,n,pool,'raw, index, headers, total, proposals',measured,'heavy',int((marks == 1).sum()),'signed',ref['signed_B'],flush=True)

    prior = read(PACKET / 'seventh-prior-bands.json.gz')
    prior_ref = next(x for x in prior['calls'] if (x['prompt'],x['layer'],x['group'],x['offset']) == (PROMPT7,0,0,54))
    score_bank = q[:54] @ k[:pool].T / math.sqrt(k.shape[-1])
    prior_union = np.zeros(pool)
    for h, level in enumerate(stops['levels']):
        cap = np.full(pool,np.inf)
        for history in score_bank[:,h]:
            for bucket in partition(history,.5).values():
                cap[bucket] = np.minimum(cap[bucket],max(qs[h,bucket]))
        assert np.all(cap >= qs[h,:pool])
        cutoff = qs[h].max() - math.log(2)*level/4
        prior_union = np.maximum(prior_union,np.exp(np.minimum(0,cap-cutoff)))
    free = 256*(n - pool + math.fsum(prior_union))
    overlay = 256*(n - pool + math.fsum(1 if p >= .5 else p for p in prior_union))
    np.testing.assert_allclose([free,overlay],[prior_ref['free_union_probable_B'],prior_ref['free_union_overlay_B']],rtol=1e-11)
    print('prior all', n,pool, 'probable, overlay, signed',free,overlay,ref['signed_B'],flush=True)


def main():
    parser = ArgumentParser(description="Independently check the pinned native rank and cap diagnostics.")
    parser.add_argument("repo", type=Path)
    parser.add_argument("seventh_captures", type=Path)
    parser.add_argument("layer13_captures", type=Path)
    args = parser.parse_args()

    root = args.repo / "artifacts"
    seventh_manifest = root / "rekv-engineering/panel/pins/manifest.json"
    layer13_manifest = root / "kv-cache-reuse/layer13-holdout/manifest.json"
    rank_packing("seventh-cover.json.gz", seventh_manifest, args.seventh_captures, PROMPT7, 0, 0)
    rank_packing("seventh-cover.json.gz", seventh_manifest, args.seventh_captures, PROMPT7, 27, 0)
    rank_packing("thirteen-cover.json.gz", layer13_manifest, args.layer13_captures, "pg19-test-5962-16384", 13, 0)
    check_bucket(root, seventh_manifest, args.seventh_captures)


if __name__ == "__main__":
    main()
