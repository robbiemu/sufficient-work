#!/usr/bin/env python3
"""Retrospective directed fixed-before-marks grids with a conditional native cap grant."""
import argparse
import bisect
import hashlib
import heapq
import importlib.util
import json
import math
import sys
from pathlib import Path

import numpy as np

LINE, ROW, HEADS, D = 128, 256, 4, 128
GRID_LEN = 161


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def sha(x):
    return hashlib.sha256(x.tobytes()).hexdigest()


def align(n):
    return (n + LINE - 1) // LINE * LINE


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


def decode(words):
    return (words.astype('<u4') << 16).view('<f4').astype('f8')


def rotate(q, delta, f):
    a, b = np.split(q, 2, axis=-1)
    c, s = np.cos(delta * f), np.sin(delta * f)
    return np.concatenate((a*c - b*s, a*s + b*c), axis=-1)


def exact_dots(q, k):
    return np.concatenate([b for _, b in iv.iter_bf16_dots(q, k)], axis=1)


def shifts(raw, origins):
    # The reference can be any exact paid logit. Do not clip above at one.
    delta = np.ldexp((raw - origins[:, None]).astype(np.float64), -266)
    dlo, dhi = iv.down(delta), iv.up(delta)
    slo, shi = iv._inverse_sqrt_bounds(D)
    lo = iv.down(dlo * np.where(dlo < 0, shi, slo))
    hi = iv.up(dhi * np.where(dhi < 0, slo, shi))
    return np.where(delta == 0, 0., lo), np.where(delta == 0, 0., hi)


def enclose_weights(raw, origins):
    return iv.exp_bounds(*shifts(raw, origins))


def frontiers(pool, width):
    def split(start, count):
        if count <= width:
            yield start, count
        else:
            half = count // 2
            yield from split(start, half)
            yield from split(start + half, half)

    for root in p.ref.dyadic_roots(pool):
        yield from split(*root)


def policy(mask, size, rank, m, n, m0):
    if mask == 'suffix':
        return np.arange(m, n), 0
    if mask == 'sink':
        return np.r_[0, np.arange(m, n)], 0
    if mask == 'recent':
        return np.arange(m - size, n), 0
    if mask == 'rank':
        return np.r_[np.sort(rank[:size]), np.arange(m, n)], align(size * 4)
    if mask == 'rank_plus':
        return np.r_[np.sort(rank[:size]), np.arange(m0, n)], align(size * 4)
    raise ValueError(mask)


def matching(path):
    result = {}
    for c in json.loads(path.read_bytes())['cases']:
        for r in c['rows']:
            result[c['nominal'], r['offset']] = r
    return result


def base_shift(q, k, m, n):
    ids = np.r_[0, np.arange(m, n)]
    d = exact_dots(q, decode(k[ids]))
    return d.max(axis=1), ids[d.argmax(axis=1)]


def caps_grant(upper, retained, pool, width, slack, trim):
    """The shadow grants precomputed, directed maxima per disjoint chronological region."""
    omit = ~np.isin(np.arange(pool), retained, assume_unique=True)
    bounds = np.where(omit, upper[:, :pool], 0.) if trim else upper[:, :pool]
    regions = []
    for a, b in frontiers(pool, width):
        if omit[a:a+b].any():
            cap = bounds[:, a:a+b].max(axis=1)
            assert np.all(cap > 0)
            if slack:
                cap = iv.up(cap * math.exp(slack))
            regions.append((a, b, cap))
    return regions


def run(q, k, v, m, n, origins, orig_ids, retained, rank_B, regs, seed, vmax,
        grid_kind, max_levels, baseline, group_risk):
    K = set()
    V = set()

    def load_weights(ids):
        K.update(int(i) for i in ids)
        raw = exact_dots(q, decode(k[ids]))
        low, high = enclose_weights(raw, origins)
        nominal = np.exp(np.ldexp((raw-origins[:, None]).astype(float), -266) / math.sqrt(D))
        return low, high, nominal

    def values(ids):
        V.update(int(i) for i in ids)
        return decode(v[ids])

    rlow, rhigh, rnom = load_weights(retained)
    rv = values(retained)
    K.update(int(i) for i in orig_ids)
    # The caller computed these exact origins from charged row zero and suffix.
    rls = np.stack([gate.pslo(x) for x in rlow])
    initial_cert = dict(
        core_ids_sha256=sha(retained[retained < m].astype('<u4')),
        paid_D_lo=rls.tolist(),
        core_v_rms=(np.sqrt(rnom @ np.einsum('ij,ij->i', rv, rv)/rnom.sum(1))).tolist(),
        origin_rows=orig_ids.tolist(),
    )
    assert np.all(rls > 0)
    mant_e = np.frexp(rls)[1] - 1
    if grid_kind == 'mass':
        power = mant_e - 5
    elif grid_kind == 'mass-full':
        power = mant_e
    elif grid_kind == 'scaled':
        power = np.full(HEADS, (m.bit_length()-1)//2)
    elif grid_kind == 'fixed':
        power = np.zeros(HEADS, dtype=int)
    elif grid_kind in ('mass-real', 'mass-sparse', 'mass-one'):
        power = None
    else:
        raise ValueError(grid_kind)
    if grid_kind == 'mass-real':
        # A reified binary64 lower mass is an exact constant before the marks.
        mass = (rls / 32)[:,None]
        low_grid,high_grid = (f(x[None,:max_levels]*mass) for f,x in zip((iv.down,iv.up),BASE_GRID))
        nominal_grid = BASE_NOM[None,:max_levels]*mass
        open_logs = group_logs if group_risk else original_logs
    elif grid_kind in ('mass-sparse','mass-one'):
        divisors = {'mass-sparse': (512,896,1280,1792,2560),'mass-one':(1536,)}[grid_kind]
        max_levels = len(divisors)
        nominal_grid = rls[:,None]/np.asarray(divisors)[None,:]
        low_grid,high_grid = iv.down(nominal_grid),iv.up(nominal_grid)
        open_logs = allocated_logs(max_levels, group_risk)
    else:
        low_grid, high_grid = (np.ldexp(x[None, :max_levels], power[:, None]) for x in BASE_GRID)
        nominal_grid = np.ldexp(BASE_NOM[None, :max_levels], power[:, None])
        open_logs = group_logs if group_risk else original_logs
    initial_cert.update(initial_tau=nominal_grid[:, 0].tolist())
    tape = issuer.TapeOracle(m, seed)
    # All cap records are purchased (fully prefetched contiguous); at an optimistic 32-byte record.
    cap_B = align(32*len(regs))
    metadata_B = rank_B + cap_B + LINE
    visited = set()
    paid_mask = np.zeros(m, bool)
    paid_mask[retained[retained < m]] = True
    retained_ids = retained[retained < m]
    assert np.all(np.diff(retained_ids) > 0)
    active = np.ones(len(q), dtype=bool)
    pending = []
    proposal_steps = {}
    stops = [None]*len(q)
    output = np.zeros((HEADS, D), '<f4')
    anchor = [None]*len(q)
    checkbook = []
    evidence = []
    weights = {}
    hit_cache = {}
    # The actual tree sees only currently exposed minimum marks.
    def schedule(node, upper):
        a, b = node
        if bisect.bisect_left(retained_ids, a+b) - bisect.bisect_left(retained_ids, a) == b:
            return
        u = issuer.mark(tape, node)
        ml = max(0., float(iv.down(u)))
        ratios = iv.up(upper/ml) if ml else np.full(len(q), np.inf)
        due = np.array([np.searchsorted(-low_grid[h], -ratios[h]) for h in range(HEADS)])
        j = int(due[active].min())
        if j < max_levels:
            heapq.heappush(pending, (j, a, b, due, upper))

    cap_records = {(a,b): cap for a,b,cap in regs}
    def initialize(node):
        a, b = node
        if node in cap_records:
            schedule(node, cap_records[node])
        elif bisect.bisect_left(retained_ids, a+b) - bisect.bisect_left(retained_ids, a) < b:
            assert b > 1
            for child in tape.children(node):
                initialize(child)

    for root in tape.partition:
        initialize(root)
    def traffic():
        return len(K)*ROW + metadata_B, len(V)*ROW

    for j in range(max_levels):
        fresh = []
        while pending and pending[0][0] <= j:
            _, a, b, due, cap = heapq.heappop(pending)
            place = int(due[active].min())
            if place > j:
                if place < max_levels:
                    heapq.heappush(pending, (place, a, b, due, cap))
                continue
            if b > 1:
                for child in tape.children((a, b)):
                    schedule(child, cap)
            else:
                assert not paid_mask[a] and a not in visited
                visited.add(a)
                proposal_steps[a] = (j, active.copy())
                fresh.append(a)
        if fresh:
            ids = np.asarray(fresh, dtype=np.int64)
            l, u, w = load_weights(ids)
            mark = np.asarray([issuer.mark(tape, (i,1)) for i in ids])
            ml, mu = np.maximum(0., iv.down(mark)), np.minimum(1., iv.up(mark))
            lower_marked_w = np.maximum(0., iv.down(l / mu))
            upper_marked_w = iv.up(np.divide(u, ml, out=np.full_like(u, np.inf), where=ml>0))
            earliest = np.stack([np.searchsorted(-low_grid[h], -upper_marked_w[h]) for h in range(HEADS)])
            latest = np.stack([np.searchsorted(-high_grid[h], -lower_marked_w[h]) for h in range(HEADS)])
            heavy_early = np.stack([np.searchsorted(-low_grid[h], -u[h]) for h in range(HEADS)])
            heavy_late = np.stack([np.searchsorted(-high_grid[h], -l[h]) for h in range(HEADS)])
            for idx, i in enumerate(ids):
                weights[int(i)] = (l[:,idx], u[:,idx], w[:,idx], earliest[:,idx], latest[:,idx],
                                   heavy_early[:,idx], heavy_late[:,idx], mark[idx])
        addresses = np.asarray(sorted(visited), dtype=np.int64)
        data = [weights[int(i)] for i in addresses]
        if data:
            l, u, w, fl, fu, hl, hu = (np.stack(x, axis=1) for x in zip(*(d[:7] for d in data)))
            mark = np.asarray([d[7] for d in data])
        else:
            l = u = w = fl = fu = hl = hu = np.empty((HEADS, 0))
            mark = np.empty(0)
        stage = dict(j=j, tau=nominal_grid[:, j].tolist(), new_proposals=len(fresh), cumulative_proposals=len(visited),
                     active=active.tolist(), checks=[])
        reason = None
        for h in np.flatnonzero(active):
            ii = np.flatnonzero(fu[h]<=j)
            if not np.array_equal(fl[h]<=j, fu[h]<=j):
                reason = f"ambiguity in hit classification h={h} stage={j}"
                break
            hit = addresses[ii]
            hot = hu[h, ii]<=j
            if not np.array_equal(hot, hl[h,ii]<=j) or not np.array_equal(fu[h,ii], fl[h,ii]):
                reason = f"ambiguity in heavy or first-entry level h={h} stage={j}"
                break
            val = values(hit)
            wkh = np.r_[rnom[h], w[h, ii[hot]]]
            vh = np.concatenate((rv, val[hot]))
            t = nominal_grid[h, j]
            den = wkh.sum() + t * np.count_nonzero(~hot)
            x = ((wkh @ vh + t * val[~hot].sum(axis=0))/den).astype('<f4')
            wl = np.r_[rlow[h], l[h, ii[hot]]]
            wu = np.r_[rhigh[h], u[h, ii[hot]]]
            gate.logs = open_logs
            c, anchor[h] = gate.check(j, (low_grid[h], high_grid[h]), vmax, (wl, wu), vh,
                                     val[~hot], fu[h, ii[~hot]].astype('i8'), mark[ii[~hot]], x, anchor[h])
            ratio = max(z['ratio_upper'] for z in c['endpoints'])
            stage['checks'].append(dict(h=int(h), rms_upper=ratio, hit_count=len(hit), heavy=int(hot.sum()),
                                        anchor=anchor[h], R=c['R'], b=c['bennett_radius_upper'],
                                        known_D=c['D_H'][0], original_E_lo=c['Q_lower']))
            evidence.append((h, j, hit, hit[hot]))
            if c['passed']:
                stops[h] = j
                output[h] = x
                hit_cache[int(h)] = hit
                active[h] = False
        k_done, v_done = traffic()
        stage.update(K_B=k_done, V_B=v_done)
        checkbook.append(stage)
        if reason or not active.any():
            break
        # Report the exact costs at the first failed budget. Still give the gate a chance
        # beyond split, to separate sample/gate feasibility from a competitive layout.
        if k_done > max(2*baseline['split']['query_K_B'], baseline['split']['query_K_B'] + 1024*1024):
            reason = 'diagnostic budget ceiling'
            break
    record = dict(**initial_cert, grid=grid_kind, group_risk=group_risk, stops=stops, attempts=checkbook,
                  issued=not active.any(), reason=reason or ('grid exhaustion' if active.any() else None),
                  K_B=k_done, V_B=v_done, norm_B=LINE, cap_B=cap_B, rank_B=rank_B, descriptor_B=LINE,
                  cap_records=len(regs), seed=seed, prefix_proposals=len(visited), cap_clock_states=len(tape.exposed),
                  paid_K_rows=len(K), paid_V_rows=len(V), additional_K_over_paid_origin_and_core_B=ROW*(len(K)-len(set(retained)|set(orig_ids))),
                  output_sha256=sha(output), output_hex=[x.tobytes().hex() for x in output],
                  split_K_margin_B=baseline['split']['query_K_B']-k_done,
                  split_joint_margin_B=baseline['split']['query_K_B']+baseline['common']['V_B']-k_done-v_done,
                  signed_K_margin_B=baseline['signed']['query_K_B']-k_done,
                  fallback_total_K_B=None if not active.any() else n*ROW+metadata_B,
                  fallback_total_V_B=None if not active.any() else n*ROW)
    return record, (tape, evidence, hit_cache, visited, proposal_steps, nominal_grid, output, K)


def verify(result, work, exact, weights, keys, values, m, retained, regs, baseline, origins, trim):
    tape, evidence, hit_cache, proposed, stages, grid, y, K = work
    true_tape = p.ref.ClockForest(tape.partition, result['seed']).complete(m)
    assert sha(true_tape.astype('<f8')) == baseline['shared_mark_sha256']
    assert all(tape.minimum_word(node) == true_tape[node[0]:node[0]+node[1]].min() for node in tape.exposed)
    omit = ~np.isin(np.arange(m), retained, assume_unique=True)
    current_hots = {}
    for h, j, hits, hot in evidence:
        assert np.array_equal(hits, np.flatnonzero(omit & (weights[h,:m]/true_tape >= grid[h,j])))
        assert np.array_equal(hot, np.flatnonzero(omit & (weights[h,:m]>=grid[h,j])))
        current_hots[h] = hot
    previous = np.zeros(m, bool)
    packed = np.zeros((HEADS,m))
    for a,b,c in regs:
        packed[:,a:a+b] = c[:,None]
    for stage in result['attempts']:
        j = stage['j']
        limits = (packed[np.asarray(stage['active'])]/grid[np.asarray(stage['active']),j,None]).max(0)
        current = previous | ((limits >= true_tape) & omit)
        assert current.sum() == stage['cumulative_proposals'], (j,current.sum(),stage['cumulative_proposals'])
        assert np.array_equal(np.flatnonzero(current & ~previous), np.asarray(sorted(i for i,(t,_) in stages.items() if t==j),dtype=int))
        previous = current
    union = set(i for hit in hit_cache.values() for i in hit)
    if result['issued']:
        den = weights.sum(1)
        dense = weights @ values / den[:, None]
        v2 = np.einsum('ij,ij->i',values,values)
        rms = np.sqrt(weights @ v2 / den)
        actual = np.linalg.norm(y.astype(float)-dense,axis=1)/rms
        assert np.all(actual<=.05)
        remained = ~np.isin(np.arange(len(keys)), list(K))
        ordinary = weights[:, remained].sum(1)/den
        mask_core = ~np.isin(np.arange(len(keys)), retained, assume_unique=True)
        variances = []
        for h, j in enumerate(result['stops']):
            rwt = weights[h]
            hot = current_hots[h]
            known = np.r_[retained, hot]
            center = rwt[known] @ values[known] / rwt[known].sum()
            var = rwt * np.maximum(0., grid[h,j]-rwt) * mask_core
            norm2 = np.einsum('ij,ij->i',values-center,values-center)
            variances.append(float(np.sqrt(var @ norm2) / (den[h]*rms[h])))
        result.update(actual_RMS=actual.tolist(), exact_residual_SD_over_Z_RMS=variances,
                      unopened_ordinary_fraction=ordinary.tolist(),
                      core_ordinary_fraction=(weights[:, retained].sum(1)/den).tolist(),
                      full_hit_count=[len(hit_cache[h]) for h in range(HEADS)], hit_union=len(union),
                      fixed_cut_expected_union=float(np.minimum(1.,np.max(weights[:,:m]/grid[np.arange(HEADS),result['stops'],None],axis=0))[omit].sum()),
                      fixed_cut_expected_proposals=float(np.minimum(1.,np.max(packed/grid[np.arange(HEADS),result['stops'],None],axis=0))[omit].sum()))
    result.update(actual_earliest_pivot=exact.argmax(1).tolist(),
                  paid_origin_matches_global_pivot=np.array_equal(exact.max(1),origins))
    return result


def setup(root, group_risk):
    global iv,p,issuer,gate,BASE_GRID,BASE_NOM,group_logs,original_logs,allocated_logs
    import functools
    from fractions import Fraction as F
    d = root/'artifacts/kv-cache-reuse/rolling-pilots'
    sys.path[:0] = [str(d/'progressive-prefix'),str(root/'scripts')]
    import progressive_rows as p
    import kv_cert_intervals as iv
    issuer = load('issuer', d/'directed-sampled-output/replay.py')
    gate = load('gate', d/'directed-sampled-output/gate.py')
    issuer.p, issuer.iv = p, iv
    original_logs = gate.logs
    BASE_NOM = np.exp2(-np.arange(GRID_LEN)/4)
    BASE_GRID = gate.exact_grid(BASE_NOM)
    @functools.lru_cache(maxsize=2)
    def group_logs(bonus):
        eta = F(1,80)*(F(1,1610) + (F(9,320) if bonus else 0))
        return tuple(gate.float_up(gate.ln_bounds(n/eta)[1]) for n in (6,12,4))
    @functools.lru_cache(maxsize=8)
    def allocated_logs(levels, group_risk):
        eta = F(1, (80 if group_risk else 20)*levels)
        logs=tuple(gate.float_up(gate.ln_bounds(n/eta)[1]) for n in (6,12,4))
        return lambda bonus: logs
    return d


def main():
    a = argparse.ArgumentParser(description=__doc__)
    for name in ('root', 'raw', 'cfg', 'out'):
        a.add_argument(name, type=Path)
    a.add_argument('--lengths', nargs='+', type=int, default=[65536])
    a.add_argument('--offsets', nargs='+', type=int, default=[0,127,255,383])
    a.add_argument('--arms', nargs='+', default=['suffix:0:128','sink:0:128','rank:256:128','rank:1024:128','rank:4096:128','recent:1024:128'])
    a.add_argument('--grids', nargs='+', default=['mass'])
    a.add_argument('--levels', type=int, default=72)
    a.add_argument('--slack', type=float, default=0.)
    a.add_argument('--all-upper', action='store_true')
    a.add_argument('--group-risk', action='store_true')
    args = a.parse_args()
    assert __debug__ and 0<args.levels<=GRID_LEN
    d = setup(args.root, args.group_risk)
    ledger = d/'native-discovery-follow-up/aggregate/receipts/matched-seals.json'
    match = matching(ledger)
    cfg = json.loads(args.cfg.read_bytes())
    f = (np.float32(1.) / np.float32(cfg['rope_theta'])**(np.arange(0,128,2,dtype='f4')/128)).astype('f8')
    training = []
    for n0 in (16384,32768,65536):
        with np.load(args.raw/f'ruler-{n0}'/'layer_17.npz', allow_pickle=False) as arc:
            training.append((decode(arc['q'][:,:HEADS]), arc['query_positions']))
    runs = dict(ledger_sha256=digest(ledger), code_sha256=digest(Path(__file__)), cfg_sha256=digest(args.cfg), 
                numpy=np.__version__, scratch=True, scale=args.grids, slack=args.slack, trim=not args.all_upper,
                confidence='5% per group by union' if args.group_risk else '5% per head, 20% per group by union',
                results=[])
    for ln in args.lengths:
        with np.load(args.raw/f'pg19-{ln}'/'layer_17.npz', allow_pickle=False) as arc:
            k, v = arc['k'][:,0].copy(), arc['v'][:,0].copy()
            queries, positions = decode(arc['q'][:,:HEADS]), arc['query_positions']
        archive = args.raw/f'pg19-{ln}'/'layer_17.npz'
        case = next(c for c in json.loads(ledger.read_bytes())['cases'] if c['nominal']==ln)
        assert digest(archive) == case['archive_sha256']
        assert runs['cfg_sha256'] == json.loads((archive.parent/'manifest.json').read_bytes())['checkpoint_sha256']['config.json']
        phases = (ln-448, ln-65)
        templates = [np.concatenate([rotate(q,(ph-p0)[:,None,None],f) for q,p0 in training]).mean(0)/math.sqrt(D) for ph in phases]
        for off in args.offsets:
            ref = match[ln,off]
            m,n = ref['pool'],ref['visible']
            assert n == positions[off]+1
            q = queries[off]
            origin, oid = base_shift(q,k,m,n)
            # The grant and shadow are the only dense readers.
            key, value = decode(k[:n]), decode(v[:n])
            vmax = float(iv.norm_bounds(value[:m])[1].max())
            exact = exact_dots(q,key)
            _, wu = enclose_weights(exact, origin)
            wn = np.exp(np.ldexp((exact-origin[:, None]).astype(float),-266)/math.sqrt(D))
            phase = int(off>191)
            m0 = ln-512
            def rank_for(length):
                a = templates[phase] @ key[:length].T
                b = np.exp(a-a.max(1,keepdims=True))
                return np.argsort(-(b/b.sum(1,keepdims=True)).max(0),kind='stable')

            rank, rank0 = rank_for(m), rank_for(m0)
            seed = p.ref.seed_for(('smollm3','pg19',ln,17,0,n-1), 0)
            print('NATIVE',ln,off,'caps include paid?',args.all_upper,'origins',oid.tolist(),'full',
                  exact.argmax(1).tolist(),'split K/V',ref['split']['query_K_B'],ref['common']['V_B'],flush=True)
            for arm in args.arms:
                mask, size, width = arm.split(':')
                size, width = int(size), int(width)
                retained, rank_B = policy(mask,size,rank0 if mask=='rank_plus' else rank,m,n,m0)
                regs = caps_grant(wu,retained,m,width,args.slack,not args.all_upper)
                for kind in args.grids:
                    row, work = run(q,k,v,m,n,origin,oid,retained,rank_B,regs,seed,vmax,kind,args.levels,ref,args.group_risk)
                    verify(row,work,exact,wn,key,value,m,retained,regs,ref,origin,not args.all_upper)
                    row.update(nominal=ln,offset=off,arm=arm,visible=n,pool=m,
                               retained_rows=len(retained), exact_suffix_rows=n-m,
                               baseline_split_K_B=ref['split']['query_K_B'],baseline_split_V_B=ref['common']['V_B'],
                               baseline_signed_K_B=ref['signed']['query_K_B'],
                               grant_manufacture_minimum_dense_K_B=m*ROW)
                    runs['results'].append(row)
                    print(ln,off,arm,kind,row['issued'],row['stops'],row['reason'],
                          'props/K/V/jointmargin/room',row['prefix_proposals'],row['K_B'],row['V_B'],row['split_joint_margin_B'],row['split_K_margin_B'],
                          'guard1',[round(c['rms_upper'],4) for c in row['attempts'][0]['checks']],
                          'err',max(row['actual_RMS'],default=0.) if 'actual_RMS' in row else None,flush=True)
                    args.out.write_text(json.dumps(runs,indent=2,sort_keys=True)+'\n')


if __name__ == '__main__':
    main()
