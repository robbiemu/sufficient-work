"""Independently recover original sampled words, V unions, heavy rows, MPFR weights and dense errors."""
import argparse
from decimal import Context, Decimal, ROUND_CEILING
from fractions import Fraction as F
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

def hash_bytes(data):
    return hashlib.sha256(data).hexdigest()

def load(path):
    return json.loads(path.read_bytes())

def round_sqrt(x):
    y = math.sqrt(float(x))
    while F(y)**2 < x:
        y = math.nextafter(y, math.inf)
    return y

def audit(args):
    sys.path.insert(0, str(args.oracle))
    import dense_support as ds
    import prior_verify as vr
    base = args.repo / 'artifacts/kv-cache-reuse/rolling-pilots/native-discovery-follow-up'
    cases = load(base/'aggregate/receipts/matched-seals.json')['cases']
    case = next(x for x in cases if x['nominal'] == 65536)
    path = args.raw/'pg19-65536/layer_17.npz'
    with path.open('rb') as f:
        assert hashlib.file_digest(f, 'sha256').hexdigest() == case['archive_sha256']
    with np.load(path) as z:
        kw, vw, qw, positions = z['k'][:, 0], z['v'][:, 0], z['q'][:, :4], z['query_positions']
    result = []
    decimal = Context(prec=100, rounding=ROUND_CEILING)
    log_budget = F(decimal.next_plus(decimal.ln(decimal.divide(Decimal(161*400), Decimal(3)))))
    lambdas = [Decimal(2)**e for e in range(-4, 5)]
    exp_minus = [(F(s), F(decimal.next_plus(decimal.exp(s)))-1) for s in lambdas]
    for off in (127, 255):
        split = next(x for x in case['rows'] if x['offset'] == off)
        n, m = split['visible'], split['pool']
        assert n == int(positions[off])+1 and m == (n-64)//128*128
        q, k, v = ds.bf(qw[off]), ds.bf(kw[:n]), ds.bf(vw[:n])
        qscale, kscale = ds.min_bf_scale(qw[off]), ds.min_bf_scale(kw[:n])
        qi, ki = (q*qscale).astype('i8'), (k*kscale).astype('i8')
        assert np.array_equal(qi/qscale, q) and np.array_equal(ki/kscale, k)
        vr.fits_inner(qi, ki)
        dots = qi @ ki.T
        pivots = dots.argmax(1)
        shifts = dots - dots.max(1)[:, None]
        wl, wu = vr.exp_interval(shifts, 1-(kscale*qscale).bit_length())
        nominal = np.exp((shifts.astype(float)/(kscale*qscale))/math.sqrt(128))
        row = dict(model='smollm3', workload='pg19', nominal=65536, layer=17, group=0, position=n-1,
                   m=m, replicas=[{'shared_mark_sha256': split['shared_mark_sha256']}])
        marks = ds.mark_tape(row)
        for cal in ('all', 'ruler'):
            rec = next(x for x in load(args.profiles/(cal+'-compact-angular-8.json')) if x['offset'] == off)
            root = args.aligned/('65536-'+cal)/('physical-7000-'+str(int(off==255)))
            rank = np.fromfile(root/'rank.bin', '<u2').astype(int)
            assert len(rank) == 7768 and np.all(np.diff(rank)>0) and rank[-1] < 65024
            mask = np.ones(n, dtype=bool)
            mask[:65024] = False
            mask[rank] = True
            hidden = ~mask[:m]
            assert hidden.sum() == 57256 and mask[pivots].all()
            assert rec['issued'] and rec['charged_complement_keys'] == 0
            assert mask.sum() == rec['exact_keys']
            assert split['split']['query_K_B'] == rec['paired_split_K_B'] and split['common']['V_B'] == rec['paired_split_V_B']
            assert rec['query_K_B'] == 256*mask.sum()+rec['metadata_B']
            assert rec['norm_B'] == split['common']['norm_read_B'] == 128
            stops = rec['stops']
            used = np.zeros(m, dtype=bool)
            words, reports = [], []
            for h, j in enumerate(stops):
                rr, sh = rec['checks'][h], rec['dense_shadow']
                cap = F(rec['post_subtraction_cap'][h])
                assert cap < 1
                tl, tu = vr.real_threshold(j)
                hit = wl[h, :m] >= np.nextafter(tu*np.nextafter(marks, math.inf), math.inf)
                assert np.array_equal(hit, wu[h, :m] >= np.nextafter(tl*np.nextafter(marks, -math.inf), -math.inf))
                hot = wl[h, :m] >= tu
                assert np.array_equal(hot, wu[h, :m] >= tl) and np.all(~hot | hit)
                missed = hidden & hit
                missed_hot = hidden & hot
                cnt = int(missed.sum())
                ht = vr.xsum(wu[h, :m][missed_hot]) + F(tu)*int((missed & ~hot).sum())
                assert cnt == rr['observed_missed_count'] <= rr['count_upper']
                assert int(missed_hot.sum()) == rr['observed_heavy_missed']
                assert ht <= F(rr['observed_HT_upper']) <= F(rr['HT_upper'])
                assert (cap < F(tl)) == rr['no_missed_heavy_certified']
                total = vr.xsum(wu[h, :m][hidden])
                kept = vr.xsum(wl[h][mask])
                assert total <= F(sh['actual_ordinary_upper'][h]) <= cap
                assert float(wu[h, :m][hidden].max()) <= sh['largest_unseen_weight_upper'][h] < 1
                assert np.array_equal(wl[h, :m][hidden] >= 2**-18, wu[h, :m][hidden] >= 2**-18)
                assert int((wl[h, :m][hidden] >= 2**-18).sum()) == sh['missed_above_2pow18'][h]
                known_hot = hot & mask[:m]
                known_light = hit & ~hot & mask[:m]
                used |= known_hot | known_light
                retrieved = vr.xsum(wl[h, :m][known_hot]) + F(tl)*int(known_light.sum())
                dimensionless = min((cap/F(tl)*em+log_budget)/s for s,em in exp_minus)
                hu = F(tu)*dimensionless
                assert math.floor(dimensionless) <= rr['count_upper'] and hu <= F(rr['HT_upper'])
                assert hu/(hu+retrieved) <= F(rr['missed_pool_fraction_upper'])
                assert ht/(ht+retrieved) <= F(rr['missed_pool_fraction_upper'])
                tau = 2.**(-j/4)
                den = nominal[h, m:].sum()+nominal[h, :m][known_hot].sum()+tau*int(known_light.sum())
                num = nominal[h,m:]@v[m:]+nominal[h,:m][known_hot]@v[:m][known_hot]+tau*v[:m][known_light].sum(0)
                word = (num/den).astype('<f4')
                assert hash_bytes(word.tobytes()) == rr['word_sha256']
                words.append(word)
                reports.append(dict(head=h, stop=j, pivot=int(pivots[h]), count=cnt,
                                    heavy_ids=np.flatnonzero(missed_hot).tolist(), ht_upper=math.nextafter(float(ht), math.inf),
                                    cap_ordinary_fraction_upper=math.nextafter(float(cap/(kept+cap)), math.inf),
                                    true_ordinary_fraction_upper=math.nextafter(float(total/(kept+total)), math.inf),
                                    word_sha256=rr['word_sha256']))
            words = np.stack(words)
            assert hash_bytes(words.tobytes()) == rec['sha256']
            assert rec['query_V_B'] == 256*(int(used.sum())+n-m)
            for h, sq in enumerate(vr.directed_rms(words, vw[:n], wl, wu)):
                assert sq <= F(rec['checks'][h]['original_word_RMS_upper'])**2 < F(1,400)
                reports[h]['directed_RMS_upper'] = round_sqrt(sq)
            result.append(dict(cal=cal, offset=off, word_sha256=rec['sha256'], marks_sha256=split['shared_mark_sha256'],
                               retained_K_rows=int(mask.sum()), original_V_rows=int(used.sum())+n-m,
                               query_K_B=rec['query_K_B'], query_V_B=rec['query_V_B'],
                               split_joint_B=rec['paired_split_K_B']+rec['paired_split_V_B'],
                               metadata_over_split_joint_B=rec['metadata_B']-rec['paired_split_K_B']-rec['paired_split_V_B'],
                               heads=reports))
        if off == 127:
            dense=((nominal@v)/nominal.sum(1)[:,None]).astype('<f4')
            for variant in ('ruler-global.json','ruler-compact-global-8.json'):
                rec=next(x for x in load(args.profiles/variant) if x['offset']==off)
                complete=rec['dense_completion']
                assert not rec['issued'] and rec['reason']=='grid'
                assert complete['output_FP32_sha256'] == hash_bytes(dense.tobytes())
                for side in 'KV':
                    assert complete['earlier_raw_'+side+'_B']+complete['remaining_raw_'+side+'_B']==n*256
                assert rec['query_K_B']==n*256+rec['metadata_B'] and rec['query_V_B']==n*256
                assert complete['earlier_raw_K_B']==rec['exact_keys']*256
    return result

if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('repo','raw','aligned','profiles','oracle','out'):
        parser.add_argument('--'+name, required=True, type=Path)
    args=parser.parse_args()
    args.out.write_text(json.dumps(audit(args), indent=2)+'\n')
