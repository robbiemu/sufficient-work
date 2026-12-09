#!/usr/bin/env python3
"""Compare cap width and any uniform cap inflation on the exact issued tape."""
import math

import numpy as np

import adaptive as a

verify = a.verify


def compared(result, work, exact, weights, keys, values, m, retained, regs, baseline, origins, trim):
    verify(result, work, exact, weights, keys, values, m, retained, regs, baseline, origins, trim)
    if not result['issued']:
        return result
    tape, evidence, hit_cache, proposed, stages, grid, y, K = work
    true_tape = a.p.ref.ClockForest(tape.partition, result['seed']).complete(m)
    packed = np.zeros((a.HEADS,m))
    for l,b,c in regs:
        packed[:,l:l+b] = c[:,None]
    th = grid[np.arange(a.HEADS), result['stops']]
    envelope = (packed / th[:,None]).max(0)
    retained_with_origin = np.unique(np.r_[retained, result['origin_rows']])
    unpaid = ~np.isin(np.arange(m), retained_with_origin, assume_unique=True)
    base_B = (len(retained_with_origin)*a.ROW+result['rank_B']+result['descriptor_B']+result['cap_B'])
    levels = np.full(m, np.inf)
    np.log(np.divide(true_tape,envelope,out=np.full(m,np.inf),where=envelope>0),out=levels,where=envelope>0)
    levels = np.sort(levels[unpaid])
    exact_rows = int(np.searchsorted(levels,0,side='right'))
    assert base_B+exact_rows*a.ROW == result['K_B']
    extra=dict(initial_core_K_and_meta_B=base_B, new_key_rows=exact_rows, earned_tau=th.tolist(),
               earned_tau_over_paid_D=(th/np.array(result['paid_D_lo'])).tolist(),
               minimum_budget_hit_ratio=float(np.max(th/np.asarray(result['paid_D_lo']))),
               no_mark_reveals_budgeted_K_B=base_B,
               expected_proposals_at_prelabeled_grid_cuts={
                   str(z):float(np.minimum(1.,envelope[unpaid]*2**z).sum()) for z in (0,1,2,3,4,5,6,7,8)
               })
    controls = dict(
        split_K=baseline['split']['query_K_B'],
        signed_K=baseline['signed']['query_K_B'],
        split_KV=baseline['split']['query_K_B']+baseline['common']['V_B']-result['V_B'],
    )
    extra['slack_logit_search']={}
    for case, budget in controls.items():
        # A strict aligned win. The (target+1)th eligible row costs the first losing line.
        target = (budget - base_B - 1)//a.ROW
        cutoff = float(levels[target]) if 0<=target<len(levels) else None
        result_breakpoint = dict(eligible_rows_for_strict_win=target, crossing_logit=cutoff)
        if cutoff is not None and math.isfinite(cutoff) and cutoff > 0:
            lo = math.floor(cutoff*256)/256
            hi = lo + 1/256
            if lo == cutoff:
                lo -= 1/256
            k_lo = base_B+int(np.searchsorted(levels,lo,side='right'))*a.ROW
            k_hi = base_B+int(np.searchsorted(levels,hi,side='right'))*a.ROW
            assert k_lo<budget and k_hi>=budget
            result_breakpoint.update(last_test_win=lo, first_test_loss=hi, K_last_win=k_lo, K_first_loss=k_hi)
        extra['slack_logit_search'][case]=result_breakpoint
    result['physical_budget']=extra
    print('SLACK',result['retained_rows'] if 'retained_rows' in result else len(retained),
          [extra['slack_logit_search'][k].get('last_test_win') for k in controls],
          'expected',round(result['fixed_cut_expected_union'],2),round(result['fixed_cut_expected_proposals'],2),flush=True)
    return result


if __name__=='__main__':
    a.verify = compared
    a.main()
