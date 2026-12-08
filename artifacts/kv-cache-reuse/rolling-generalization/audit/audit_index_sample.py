"""Direct fixed-mask statistics and interval-tree sample check on one native RULER endpoint."""
import argparse
from decimal import localcontext
from hashlib import sha256
import gzip
import json
from math import sqrt
from pathlib import Path

from audit_native import digest, setup
import numpy as np


def recover(w, values, square, m, marks, vmax, grid, eps):
    """Reform the exact sets at each grid level. No incremental first-entry moments are shared."""
    from replay_stop import li_test, bennett_test, level_spend
    first = np.searchsorted(-grid, -w[:m]/marks)
    first_weight = np.zeros(m)
    valid = first < len(grid)
    first_weight[valid] = marks[valid]*grid[first[valid]]
    anchor = None
    levels = {}
    for j,t in enumerate(grid):
        heavy = w[:m] >= t
        marked = (w[:m] >= t*marks) & ~heavy
        known = np.r_[heavy,np.ones(len(w)-m, dtype=bool)]
        den = w[known].sum()
        num = w[known] @ values[known]
        energy = w[known] @ square[known]
        vec = values[:m][marked]
        v2 = square[:m][marked]
        count = len(v2)
        nominal, s1, s2 = num/den, vec.sum(axis=0), v2.sum()
        out = (num+t*s1)/(den+t*count)
        if anchor is None and den/t >= 1/eps:
            anchor = j
        if 'li' not in levels and li_test(den,nominal,out,energy,s1,s2,count,t,vmax,len(grid)):
            levels['li'] = j
        f = first_weight[marked]
        if 'entry' not in levels and bennett_test(den,nominal,out,energy,s1,s2,f.sum(),f@vec,f@v2,
                                                  count,t,vmax,level_spend(anchor,j)):
            levels['entry'] = j
        if len(levels)==2:
            return levels
    return {a:levels.get(a) for a in ('entry','li')}


def forest_check(q, keys, mass, threshold, marks, roots, kind):
    """A direct recursive node decision with fresh raw-coordinate extrema or true row-score maxima."""
    score = q @ keys.T / sqrt(128)
    maxima = score.max(axis=1)
    stack = [(a,size,1.) for a,size in roots]
    reads,kept = 0, np.zeros(len(marks), dtype=bool)
    while stack:
        a,size,parent = stack.pop()
        sl = slice(a,a+size)
        if kind=='box':
            points = keys[sl]
            high,low = points.max(axis=0),points.min(axis=0)
            chosen = np.where(q>=0,high[None,:],low[None,:])
            upper = np.sum(q*chosen,axis=1)/sqrt(128)
            cap = float(np.max(np.minimum(1.,np.exp(np.minimum(0.,upper-maxima))/threshold)))
        else:
            cap = float(np.max(np.minimum(1.,mass[:,sl].max(axis=1)/threshold)))
        cap = min(cap,parent)
        reads += 1
        if marks[sl].min()>cap:
            continue
        if size == 16:
            kept[sl] = marks[sl]<=cap
        else:
            half=size//2
            stack.extend(((a,half,cap),(a+half,half,cap)))
    return reads,int(kept.sum())


def run(repo,work,raw,receipt):
    setup(repo,work)
    from live_clock import ClockForest
    from replay_stop import EPS, GRID
    from kv_cert_intervals import norm_bounds
    from rolling_replay import decode
    from verify_rolling import actual_score_weights
    with gzip.open(receipt) as f: row=json.load(f)['rows'][-1]
    assert digest(raw)==row['input_sha256']
    n,m,g,h = [row[k] for k in ('n','m','group','head_count')]
    with np.load(raw) as f:
        assert row['position']==int(f['query_positions'][row['offset']])
        qw = f['q'][row['offset'],g*h:(g+1)*h]
        kw = f['k'][:n,g]
        values = decode(f['v'][:n,g])
    sq = np.sum(values**2,axis=1)
    vmax = max(norm_bounds(values[:m])[1])
    with localcontext() as ctx:
        ctx.prec=55
        w = np.array(actual_score_weights(qw,kw),dtype=float)
    fixed = {k:float(np.minimum(1.,w[:,:m].max(axis=0)/GRID[int(k)]).sum()) for k in row['fixed_level_expectation']}
    differences = [abs(v-row['fixed_level_expectation'][k]) for k,v in fixed.items()]
    assert max(differences)<1e-8
    ident = [row[k] for k in ('model','workload','nominal','layer','group','position')]
    roots = []; start=0
    for s in range(m.bit_length()-1,-1,-1):
        size=1<<s
        if m&size:
            roots.append((start,size)); start+=size
    assert start==m
    evidence=[]; tree={}
    for rep in row['replicas']:
        material=json.dumps([*ident,rep['replica']],separators=(',',':')).encode()
        seed=[0x4B3307,*np.frombuffer(sha256(material).digest()[:16],dtype='<u4').tolist()]
        u=ClockForest(roots,seed).complete(m)
        assert sha256(u.astype('<f8').tobytes()).hexdigest()==rep['shared_mark_sha256']
        direct=[recover(one,values,sq,m,u,vmax,GRID,EPS) for one in w]
        item={}
        for name, arm in rep['stops'].items():
            levels=[l[name] for l in direct]
            assert levels==arm['levels'] and not arm['fallback']
            t=GRID[levels,None]
            prop=np.minimum(1.,w[:,:m]/t).max(axis=0)
            rows=prop>=u
            assert sha256(rows.tobytes()).hexdigest()==arm['union_sha256'] and rows.sum()==arm['rows']
            assert abs(prop.sum()-arm['fixed_level_redraw_expected_before_fallback']) < 1e-8
            item[name]=dict(levels=levels,distinct_hits=int(rows.sum()),independent_redraw_rows=float(prop.sum()))
            if rep['replica']==0 and name=='entry':
                for kind,label in [('box','box_free_pivot'),('true','live_leaf_max_free_pivot')]:
                    nodes, proposed=forest_check(decode(qw),decode(kw),w,t[:,0],u,roots,kind)
                    trial=row['tree'][label]
                    assert (nodes,proposed)==(trial['sampling_headers'],trial['proposed'])
                    tree[kind]=dict(reached_headers=nodes,proposed_rows=proposed)
        evidence.append(item)
    return dict(identity=ident,source_receipt_sha256=digest(receipt),operand_sha256=digest(raw),
                visible=n,pool=m,fixed_grid_expectations=fixed,max_float64_curve_difference=max(differences),
                exact_integer_dot_decimal_precision=55,primary_tree_with_pivot_granted=tree,replicas=evidence)


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ('repo','work','raw','receipt','output'):ap.add_argument(k,type=Path)
    a=ap.parse_args()
    dest=a.output.resolve()
    dest.write_text(json.dumps(run(*(getattr(a,k).resolve() for k in ('repo','work','raw','receipt'))),
                               sort_keys=True,indent=2,allow_nan=False)+'\n')
