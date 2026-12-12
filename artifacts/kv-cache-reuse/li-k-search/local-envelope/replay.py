"""Paid local-bound maximum search and exhaustive native expectation audit."""
from __future__ import annotations

import argparse
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import struct
import sys

import numpy as np

from geometry import DIM, I64, LEAF, LINE, aligned, build, integers, leaf_order, native_grid, read_bounds, square_sums

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'norm-sampling'))
from weights import extrema_counts, upper_code

MANIFEST = 'a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686'
TICKETS = 1 << 53
PREC = 64
SCALE = 1 << PREC
ROW_BYTES = 256


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class TicketGrid:
    """Enclose exact exp(-integer_gap * 2**exponent / sqrt(128))."""
    def __init__(self, exponent):
        self.down = Context(prec=64, rounding=ROUND_FLOOR)
        self.up = Context(prec=64, rounding=ROUND_CEILING)
        root = self.down.sqrt(Decimal(DIM))  # Decimal.sqrt is correctly rounded.
        lo_root = self.down.next_minus(root)
        hi_root = self.up.next_plus(root)
        numerator = Decimal(1 << max(exponent, 0))
        denominator = Decimal(1 << max(-exponent, 0))
        self.lo = self.down.divide(numerator, self.up.multiply(denominator, hi_root))
        self.hi = self.up.divide(numerator, self.down.multiply(denominator, lo_root))
        self.ticks = Decimal(TICKETS)
        self.floor = lru_cache(maxsize=150000)(self._positive_floor)

    def _positive_floor(self, gap):
        assert gap > 0
        g = Decimal(gap)
        lo_x = self.up.multiply(g, self.hi).copy_negate()
        hi_x = self.down.multiply(g, self.lo).copy_negate()
        # exp() is correctly nearest-rounded irrespective of Context.rounding.
        left = self.down.multiply(self.ticks, self.down.next_minus(self.down.exp(lo_x)))
        right = self.up.multiply(self.ticks, self.up.next_plus(self.up.exp(hi_x)))
        low = int(left.to_integral_value(rounding=ROUND_FLOOR))
        high = int(right.to_integral_value(rounding=ROUND_FLOOR))
        assert low == high, (gap, low, high)
        return low

    def bounds(self, dots, maxima):
        gap = maxima - dots
        floors = np.fromiter((TICKETS if x <= 0 else self.floor(int(x))
                              for x in gap.flat), 'i8', count=gap.size).reshape(gap.shape)
        # Also an outward continuous cap when a nonzero-gap weight is very small.
        return floors, np.minimum(TICKETS, floors + 1)


class OriginalKeys:
    """Memoize only original rows explicitly bought by the preparation."""
    def __init__(self, words, grid, q):
        self.words, self.grid, self.q = words, grid, q
        self.seen = np.zeros(len(words), dtype=bool)
        self.dots = np.zeros((len(words), len(q)), dtype='i8')

    def buy(self, ids):
        k = integers(self.words[ids], self.grid)
        assert int(np.abs(k).max()) * int(np.abs(self.q).sum(axis=1).max()) < I64
        self.dots[ids] = k @ self.q.T
        self.seen[ids] = True


def prepare(words, q, index, pool):
    grid, upper = read_bounds(index, q, native_grid(words[pool:]))
    source = OriginalKeys(words, grid, q)
    source.buy(slice(pool, len(words)))
    n_start = int(source.seen.sum())
    openings = []
    for h in range(len(q)):
        incumbent = int(source.dots[source.seen,h].max())
        bought = []
        for i in np.argsort(-upper[:,h], kind='stable'):
            if upper[i,h] <= incumbent:
                break
            if not source.seen[i]:
                source.buy(i)
                bought.append(int(i))
            incumbent = max(incumbent, int(source.dots[i,h]))
        openings.append({'head': h, 'new_pool_keys': len(bought),
                         'opening_order_sha256': hashlib.sha256(np.array(bought, '<u4').tobytes()).hexdigest()})
    maximum = source.dots[source.seen].max(axis=0)
    # The tail is already exact. A bought pool row has its exact dot for *both* heads.
    effective = np.concatenate((upper.copy(), source.dots[pool:]))
    effective[source.seen] = source.dots[source.seen]
    return grid, upper, effective, source.seen, maximum, {'tail_keys': n_start, 'per_head': openings}


def totals(a):
    return [sum(map(int, col)) for col in a.T]


def fixed_power(num, den, exponent, upward):
    """Bound (num/den)**exponent on the 2**-64 grid, including all multiplications."""
    bump = den-1 if upward else 0
    a = ((num << PREC) + bump) // den
    result = SCALE
    bump = SCALE-1 if upward else 0
    while exponent:
        if exponent & 1:
            result = (result*a + bump) >> PREC
        exponent >>= 1
        if exponent:
            a = (a*a + bump) >> PREC
    return result


def distinct(lower, upper, cap, draws, skip):
    """Outward expected distinct rows across independent heads, as 2**-64 integers."""
    sumlo, sumhi = totals(lower), totals(upper)
    outlo, outhi = 0,0
    for i,(lo,hi) in enumerate(zip(lower.tolist(),upper.tolist())):
        if skip[i]:
            continue
        min_miss = max_miss = SCALE
        for h in range(len(draws)):
            alo, ahi = sumlo[h]-lo[h], sumhi[h]-hi[h]
            clo = lo[h] if cap is None else int(cap[i,h])
            chi = hi[h] if cap is None else int(cap[i,h])
            # No probe to this row before the next accept iff a different row
            # accepts before this row is ever proposed.
            mn = fixed_power(alo, alo+chi, draws[h], False)
            mx = fixed_power(ahi, ahi+clo, draws[h], True)
            min_miss = (min_miss*mn) >> PREC
            max_miss = (max_miss*mx + SCALE-1) >> PREC
        outlo += SCALE-max_miss
        outhi += SCALE-min_miss
    return outlo, outhi


def extrema_line(value_words):
    grid = native_grid(value_words)
    e = square_sums(integers(value_words,grid), 1)
    codes = [upper_code(int(v) << (2*(grid+133))) for v in e]
    positive = [v for v in codes if v != 65535]
    low,high = (min(positive),max(positive)) if positive else (65535,65535)
    wire = aligned(struct.pack('<HH?', low, high, len(positive) != len(codes)))
    l,h,z = struct.unpack_from('<HH?',wire)
    count = extrema_counts(l,h,z)[2]
    assert count is not None
    return wire, {'minimum_code': low, 'maximum_code': high, 'contains_zero': z,
                  'draws_per_head': count, 'sha256': hashlib.sha256(wire).hexdigest()}


def mark_bill(pool, seen, fields, truth, envelope, threshold):
    hits = truth[:pool] // threshold
    proposed = envelope[:pool] // threshold
    union_hit = np.max(hits,axis=1)
    union_prop = np.max(proposed,axis=1)
    hits_n = sum(map(int,union_hit))
    prop_n = sum(map(int,union_prop))
    extra_n = sum(map(int,union_prop[~seen[:pool]]))
    # Exact expectations for independent 53-bit marks common to both heads.
    # Inputs and output scratch are reported separately from the source/index bill.
    deterministic = fields + ROW_BYTES*(int(seen.sum()) + len(seen)-pool)
    numer = deterministic*TICKETS + ROW_BYTES*(extra_n + hits_n)
    oracle = (64*pool + 2*ROW_BYTES*(len(seen)-pool))*TICKETS + ROW_BYTES*hits_n
    return {'threshold': threshold, 'hit_numerators_per_head': totals(hits),
            'proposal_numerators_per_head': totals(proposed), 'shared_hits_numerator': hits_n,
            'shared_proposals_numerator': prop_n, 'additional_original_keys_numerator': extra_n,
            'retained_value_B': ROW_BYTES*(len(seen)-pool), 'expected_original_hit_value_B': ROW_BYTES*hits_n/TICKETS,
            'expected_source_index_B_numerator': numer, 'expected_source_index_B': numer/TICKETS,
            'all_raw_KV_B': 2*ROW_BYTES*len(seen), 'ratio_to_raw_KV': numer/(TICKETS*2*ROW_BYTES*len(seen)),
            'free_exact_score_64B_scan_plus_tail_and_hit_values_B': oracle/TICKETS,
            'expected_per_head_hit_id_plus_dot_logical_output_B': 12*sum(totals(hits))/TICKETS}


def categorical_bill(seen, fields, true_lo, true_hi, cap, draws, value_occupancy):
    n = len(seen)
    total_lo, total_hi, caps = totals(true_lo), totals(true_hi), totals(cap)
    k_lo,k_hi = distinct(true_lo,true_hi,cap,draws,seen)
    v_lo,v_hi = value_occupancy
    fixed = fields + LINE + ROW_BYTES*int(seen.sum())
    bill_lo = fixed*SCALE + ROW_BYTES*(k_lo+v_lo)
    bill_hi = fixed*SCALE + ROW_BYTES*(k_hi+v_hi)
    return {'draws_per_head': draws, 'true_mass_lower_ticks': total_lo, 'true_mass_upper_ticks': total_hi,
            'cap_mass_ticks': caps, 'mass_ratio_upper': [c/l for c,l in zip(caps,total_lo)],
            'expected_proposal_count_upper': [d*c/l for d,c,l in zip(draws,caps,total_lo)],
            'extra_original_key_occupancy_ticks': [k_lo,k_hi], 'value_occupancy_ticks': [v_lo,v_hi],
            'expected_source_index_B_lower_ticks': bill_lo, 'expected_source_index_B_upper_ticks': bill_hi,
            'expected_source_index_B_outward_integer': [bill_lo//SCALE,-(-bill_hi//SCALE)],
            'ratio_to_raw_KV_upper': bill_hi/(SCALE*2*ROW_BYTES*n)}


def load(root, layer):
    manifest = root/'manifest.json'
    assert sha(manifest) == MANIFEST
    doc = json.loads(manifest.read_text())
    source = root/f'layer-{layer:02}.npz'
    desc = doc['captures'][source.name]
    assert sha(source) == desc['file_sha256']
    with np.load(source,allow_pickle=False) as z:
        arrays = {name:z[name] for name in z.files}
    for name,a in arrays.items():
        assert hashlib.sha256(a.tobytes()).hexdigest() == desc['arrays'][name]['sha256']
    assert arrays['query_positions'].tolist() == [4096,4097,16384,16385]
    return arrays,desc['file_sha256']


def run_layer(root,layer):
    a, source_hash = load(root,layer)
    keys,values = a['key_words'],a['value_words']
    out = {'layer':layer, 'source_sha256':source_hash, 'index_publications':[], 'calls':[]}
    last_pool = None
    for call,pos in enumerate(a['query_positions']):
        n = int(pos)+1
        pool = ((n-64)//LEAF)*LEAF
        if pool != last_pool:
            indices = {}
            pool_keys = keys[:pool]
            for layout in ('time','cluster'):
                order,axes = leaf_order(integers(pool_keys,native_grid(pool_keys)), layout)
                for bits in (0,2,4):
                    index = build(pool_keys,order,bits,layout)
                    name = f'{layout}-{bits}'
                    indices[name] = index
                    out['index_publications'].append({'name':name,'pool':pool,'buffers_B':index.sizes(),
                        'resident_B':sum(index.sizes().values()),'sha256':index.digest(),
                        'permutation_sha256':hashlib.sha256(order.astype('<u4').tobytes()).hexdigest(),
                        'internal_split_axes':axes,'raw_key_input_B_if_staged_once':ROW_BYTES*pool})
            last_pool = pool
        query = a['query_words'][call]
        q_grid = native_grid(query)
        q = integers(query,q_grid)
        extrem,extrem_info = extrema_line(values[:n])
        assert len(extrem) == LINE
        draws = [extrem_info['draws_per_head']]*len(q)
        result = {'rows':n, 'pool':pool, 'tail':n-pool, 'value_extrema':extrem_info,
                  'extrema_raw_value_input_B_if_staged_once':n*ROW_BYTES, 'variants':{}}
        value_occupancy = None
        numeric = None
        for name,index in indices.items():
            grid, upper, effective, seen, maxima, preparation = prepare(keys[:n],q,index,pool)
            # Only now does the dense observer get all the original keys.
            source = integers(keys[:n],grid)
            assert int(np.abs(source).max())*int(np.abs(q).sum(axis=1).max()) < I64
            truth = source @ q.T
            assert np.array_equal(maxima,truth.max(axis=0)) and np.all(upper >= truth[:pool])
            if numeric is None:
                numeric = TicketGrid(grid+q_grid)
                lo,hi = numeric.bounds(truth,maxima)
                value_occupancy = distinct(lo,hi,None,draws,np.zeros(n,dtype=bool))
                result.update({'dot_unit_exponent_before_div_sqrt128':grid+q_grid,
                               'exact_raw_maxima':maxima.tolist(), 'exact_weight_floor_ticks_per_head':totals(lo),
                               'fractional_mass_tick_denominator':TICKETS})
            assert result['dot_unit_exponent_before_div_sqrt128'] == grid+q_grid
            cap_floor, cap_ceil = numeric.bounds(effective,maxima)
            assert np.all(cap_floor >= lo) and np.all(cap_ceil >= hi)
            fields = sum(index.sizes().values())
            delta = upper-truth[:pool]
            variants = {'summary_and_ID_B':fields, 'bought_original_keys_before_marks_or_draws':int(seen.sum()),
                        'maximum_search':preparation, 'audited_pool_row_head_bounds':int(delta.size),
                        'min_dot_slack_units':delta.min(axis=0).tolist(),
                        'max_dot_slack_units':delta.max(axis=0).tolist(),
                        'mean_logit_slack':(delta.mean(axis=0)*2.**(grid+q_grid)/np.sqrt(DIM)).tolist(),
                        'mark_bill':[mark_bill(pool,seen,fields,lo,cap_floor,tau) for tau in (1,8)],
                        'categorical_bill':categorical_bill(seen,fields,lo,hi,cap_ceil,draws,value_occupancy)}
            result['variants'][name] = variants
        out['calls'].append(result)
    return out


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--capture',type=Path,default=HERE.parent/'native-screen'/'capture')
    parser.add_argument('--layer',type=int,choices=(0,13,27),required=True)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    result={'plan_sha256':sha(HERE/'plan.md'), 'replay_sha256':sha(HERE/'replay.py'),
            'geometry_sha256':sha(HERE/'geometry.py'), 'weights_sha256':sha(HERE.parent/'norm-sampling'/'weights.py'),
            'manifest_sha256':MANIFEST, 'numpy':np.__version__, 'continuous_occupancy_denominator':SCALE,
            'mark_denominator':TICKETS, 'layer_result':run_layer(args.capture,args.layer)}
    args.output.write_text(json.dumps(result,sort_keys=True,indent=2,allow_nan=False)+'\n')
