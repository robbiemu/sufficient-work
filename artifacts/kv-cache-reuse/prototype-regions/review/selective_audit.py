"""Rebuild both sparse K/V decisions and byte totals from the archived native operands."""
import argparse
import gzip
import json
import math
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import receipt_audit as wire


def pl(x):
    return ci.positive_sum_bounds(x)[0]


def pu(x):
    return ci.positive_sum_bounds(x)[1]


def prodlo(x, y):
    return np.maximum(0., ci.down(x*y))


def sqrtlo(t):
    raw = ci.down(np.sqrt(t))
    return np.where((raw >= 0) & (ci.up(raw*raw) <= t), raw, 0.)


def low_scale(z, energy):
    return prodlo(sqrtlo(z),sqrtlo(energy))


def reduce_at(lo, hi, starts, n):
    slack = ci._slack(n)
    low = np.add.reduceat(lo,starts,axis=1)
    high = np.add.reduceat(hi,starts,axis=1)
    return np.maximum(0.,ci.down(low*(1-slack))),ci.up(high*(1+slack))


def label_sums(lo, hi, labels):
    perm = np.argsort(labels,kind='stable')
    ends = np.r_[0, np.flatnonzero(labels[perm][1:] != labels[perm][:-1]) + 1]
    return reduce_at(lo[:,perm],hi[:,perm],ends,len(labels))


def choose_values(clo, chi, wlo, whi, vnlo, vnhi, tvnlo, tvnhi):
    zlo = np.maximum(0.,ci.down(pl(clo)+pl(wlo)))
    zhi = ci.up(pu(chi)+pu(whi))
    qlo = np.maximum(0.,ci.down(pl(prodlo(clo,prodlo(vnlo,vnlo))) + pl(prodlo(wlo,prodlo(tvnlo,tvnlo)))))
    rms = low_scale(zlo, qlo)
    mid = (clo+chi)/2
    rad = np.maximum(ci.up(chi-mid),ci.up(mid-clo))
    vmax = max(vnhi.max(),tvnhi.max())
    den = wlo.sum(axis=1) + mid.sum(axis=1)
    zout = np.maximum(ci.up(den-zlo),ci.up(zhi-den))
    uncertainty = ci.up(pu(ci.up(rad*vnhi)) + ci.up(pu(ci.up(whi-wlo))*vmax))
    rounding = ci.up(ci.up(ci._slack(len(vnhi)+wlo.shape[1]+16)*ci.up(zhi*vmax)) + 2.**-600)
    allowed = ci.down(.048*rms - ci.up(ci.up(uncertainty+rounding)+ci.up(zout*vmax)))
    cost = ci.up(mid*vnhi)
    perm = np.argsort(-np.max(cost/rms[:,None],axis=0),kind='stable')
    smallest = cost[:,perm[::-1]]
    prior = ci.up(np.cumsum(smallest,axis=1) * (1+ci._slack(len(perm))))
    # Longest common prefix of the cheapest-first ranking which all heads allow
    # determines the unbought classes. A rare unused negative budget forces all.
    can_omit = np.where((prior <= allowed[:,None]).all(axis=0))[0]
    k = 1 + max(can_omit) if can_omit.size else 0
    retained = perm[:len(perm)-k]
    selected = np.zeros(len(perm),dtype=bool)
    selected[retained] = True
    return selected, dict(minimum_scaled_removal_budget=float(np.min(allowed/rms)),
                          maximum_scaled_interval_charge=float(np.max(uncertainty/rms)),
                          remaining_allowed_classes=int(k))


def choose_regions(q, shift, gram, tails, native_weights, grid):
    labels, starts, counts, pos = gram.labels, gram.starts, gram.counts, gram.pos
    vnlo,vnhi,tvlo,tvhi,wlo,whi = tails
    lo = np.zeros((len(q),len(labels)))
    hi = np.full_like(lo,np.inf)
    lo[:,grid.single],hi[:,grid.single] = wire.scalar_single(q,shift,grid.single_box,ci)
    if grid.pair.any():
        lo[:,grid.pair],hi[:,grid.pair] = wire.scalar_pair(q,shift,grid.center,grid.diff,ci)
    vmax = max(vnhi.max(),tvhi.max())
    tlo = pl(wlo)
    qtail = pl(prodlo(wlo,prodlo(tvlo,tvlo)))
    order = np.argsort(-np.max((hi-lo)*(.5*(vnhi[labels]+vmax))/tlo[:,None],axis=0),kind='stable')
    rawlo, rawhi = native_weights
    exactlo, exacthi = reduce_at(rawlo[:,pos],rawhi[:,pos],starts,128)
    mask = np.zeros(len(labels),dtype=bool)
    for end in range(0,len(labels)+8,8):
        if end:
            next_ids = order[end-8:end]
            lo[:,next_ids] = exactlo[:,next_ids]
            hi[:,next_ids] = exacthi[:,next_ids]
            mask[next_ids] = True
        if np.isinf(hi).any():
            continue
        lz = np.maximum(0.,ci.down(tlo+pl(lo)))
        lq = np.maximum(0.,ci.down(qtail+pl(prodlo(lo,prodlo(vnlo,vnlo)[labels]))))
        radius = ci.up(ci.up(hi-lo)*ci.up(vnhi[labels]+vmax))*.5
        if np.all(pu(radius)/low_scale(lz,lq) <= .015) or mask.all():
            return *label_sums(lo,hi,labels), mask
    raise ValueError("unresolved regional mass")


def audit_history(h, native, captures, stores):
    name = h['id']
    root = stores/name
    assert all(wire.sha((root/f).read_bytes()) == sh for f,sh in h['store_sha256'].items())
    path = captures/name/'layer_00.npz'
    assert wire.sha(path.read_bytes()) == native['layer_file_sha256']['layer_00.npz']
    with np.load(path) as src:
        qw,kw,vw = (src[k] for k in ('q','k','v'))
        assert np.array_equal(src['query_positions'],native['query_positions'])
    assert all(wire.sha(arr.tobytes()) == native['operand_sha256_le_u16']['0'][k] for k,arr in zip(('q','k','v'),(qw,kw,vw)))
    m = h['pool']
    ids = np.fromfile(root/'indices.bin','<u2',count=m)
    bank = np.fromfile(root/'prototypes.bin','<u2').reshape(-1,2,2,128)
    assert np.array_equal(bank[ids,1],vw[:m])
    c = len(bank)
    totals,pos,labels,counts,starts = wire.groups_by_class(ids,c)
    gr = SimpleNamespace(labels=labels,starts=starts,counts=counts,pos=pos)
    norm_size = 2*wire.align(8*c)
    routing = 2*wire.align(2*len(labels))
    id_size, _ = wire.pack(ids[:,None])
    rebuilt = {}
    for group in (0,1):
        native_keys = wire.bf16(kw[:,group])
        values = bank[:,1,group]
        vnlo,vnhi = ci.norm_bounds(wire.bf16(values))
        vsize = wire.pack(values)[0]
        rawkeys = bank[:,0,group]
        ksize = wire.pack(rawkeys)[0]
        single = totals[labels] == 1
        sp = pos[starts[single]]
        sc,box,params = wire.grid(native_keys[sp],native_keys[sp],256)
        code_bytes,grid_bytes = wire.pack(sc)[0],len(params)
        may_pair = np.flatnonzero(totals[labels] == 2)
        pair = np.zeros_like(single)
        center,diff = None,None
        if group == 1:
            pair[may_pair[pos[starts[may_pair]+1]-pos[starts[may_pair]] <= 128]] = True
            a, b = pos[starts[pair]], pos[starts[pair]+1]
            if len(a):
                cc,dd = wire.positive_pair_grid(native_keys[a],native_keys[b])
                center,diff = cc[1],dd[1]
                grid_bytes += len(cc[2])+len(dd[2])
                code_bytes += wire.pack(cc[0] | (dd[0] << 4))[0]
        info = SimpleNamespace(single=single,single_box=box,pair=pair,center=center,diff=diff)
        eligible = np.zeros(c,dtype=bool)
        eligible[labels[single|pair]] = True
        bulk = wire.pack(rawkeys[~eligible])[0]
        flag_bill = wire.align((len(labels)+7)//8) if group else 0
        for call in h['calls']:
            off, n = call['offset'],call['n']
            assert native['query_positions'][off]+1 == n
            q = wire.bf16(qw[off,group*6:group*6+6])
            tk = native_keys[m:n]
            tv = wire.bf16(vw[m:n,group])
            tl,tu = ci.scores(q,tk)
            shift = tu.max(axis=1,keepdims=True)
            wlo,whi = ci.exp_bounds(ci.down(tl-shift),ci.up(tu-shift))
            tvlo,tvhi = ci.norm_bounds(tv)
            rl,ru = wire.native_interval(q,native_keys[:m],shift,ci)
            sum_lo,sum_hi = label_sums(rl,ru,ids)
            regional_lo,regional_hi,opened = choose_regions(q,shift,gr,(vnlo,vnhi,tvlo,tvhi,wlo,whi),(rl,ru),info)
            for method, lower, upper in [('full',sum_lo,sum_hi),('regional',regional_lo,regional_hi)]:
                row = call['methods'][method]['groups'][group]
                mask,diagnosis = choose_values(lower,upper,wlo,whi,vnlo,vnhi,tvlo,tvhi)
                assert np.packbits(mask,bitorder='little').tobytes().hex() == row['value_mask']
                count = int(mask.sum())
                assert count == row['used_value_classes']
                vbytes = min(count*256,vsize)
                assert row['value_policy'] == ('sparse_raw' if count*256<vsize else 'complete_packed')
                assert vbytes == row['read_value_bytes']
                assert max(row['bound']) <= .05 and np.all(np.asarray(row['observed']) <= np.asarray(row['bound'])+1e-13)
                bill = dict(header=128,exact_tail=(n-m)*512,value_norms=norm_size,values=vbytes)
                lines = set()
                if method == 'full':
                    bill.update(keys=ksize, ids=id_size)
                    assert row['closed_pairs'] == 0
                else:
                    lines = set((np.flatnonzero(np.repeat(opened,counts))//64).tolist())
                    only = int(eligible[np.unique(labels[opened])].sum())
                    bill.update(region_directory=routing,value_fields=0,grid=grid_bytes,codes=code_bytes,
                        eligibility=flag_bill,bulk_key_prototypes=bulk,refined_key_prototypes=256*only,
                        position_lines=128*len(lines),fallback=0)
                    assert row['closed_pairs'] == int((pair&~opened).sum())
                assert bill == row['components'] and sum(bill.values()) == row['group_bytes']
                rebuilt[off,group,method] = mask, bill, lines, diagnosis
    output = []
    for call in h['calls']:
        off, n = call['offset'], call['n']
        out = dict(id=name, workload=h['workload'], offset=off, dense=1024*n)
        masks_added,masks_removed = [],[]
        for method in ('full','regional'):
            a,b = [rebuilt[off,g,method] for g in (0,1)]
            shared = 128 + (id_size if method=='full' else routing+128*len(a[2]&b[2]))
            cost = sum(a[1].values())+sum(b[1].values())-shared
            assert cost == call['methods'][method]['layer_bytes']
            out[method] = cost
            out[method+'_values'] = a[1]['values']+b[1]['values']
            out[method+'_selection'] = [a[3],b[3]]
        for group in (0,1):
            full = rebuilt[off,group,'full'][0]
            reg = rebuilt[off,group,'regional'][0]
            masks_added.append(int((reg&~full).sum()))
            masks_removed.append(int((full&~reg).sum()))
        out.update(added_classes=masks_added,removed_classes=masks_removed)
        output.append(out)
    return output


def main(args):
    global ci
    sys.path.insert(0,str(args.repo/'scripts'))
    import kv_cert_intervals as ci
    data = json.loads(gzip.decompress(args.ledger.read_bytes()))
    assert not data['iterative'] and data['key_tolerance'] == .015
    assert wire.sha(args.manifest.read_bytes()) == data['manifest_sha256']
    mf = {r['id']:r for r in json.loads(args.manifest.read_bytes())['prompts']}
    obs = [c for h in data['histories'] for c in audit_history(h,mf[h['id']],args.captures,args.stores)]
    summary = {}
    for workload in ('pg19','ruler'):
        a = [c for c in obs if c['workload']==workload]
        delta = [c['regional']-c['full'] for c in a]
        delta_v = [c['regional_values']-c['full_values'] for c in a]
        summary[workload] = dict(calls=len(a), full_wins=sum(i>0 for i in delta),
            tie=sum(i==0 for i in delta), paired_p95_pp=wire.nr([100*i/c['dense'] for i,c in zip(delta,a)]),
            net_diff_range=[min(delta),max(delta)], value_diff_range=[min(delta_v),max(delta_v)],
            regional_wins_excluding_v=sum(i<j for i,j in zip(delta,delta_v)))
    result = dict(source_sha256=wire.sha(Path(__file__).read_bytes()),wire_helper_sha256=wire.sha(Path(wire.__file__).read_bytes()),
        ledger_sha256=wire.sha(args.ledger.read_bytes()),manifest_sha256=data['manifest_sha256'],
        interval_sha256=wire.sha(Path(ci.__file__).read_bytes()),numpy=np.__version__,summary=summary,calls=obs)
    args.output.write_text(json.dumps(result,indent=2)+'\n')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ['repo','captures','stores','manifest','ledger','output']:
        p.add_argument(name,type=Path)
    main(p.parse_args())
