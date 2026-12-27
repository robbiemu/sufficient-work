"""Self-check from acquired prefixes. Compare a serial schedule after grouping."""
import csv
from functools import lru_cache
from pathlib import Path
import sys
from replay import IDS, SUBSETS, WIDTHS, banks, dots, exact, fixed, high, query
from scan import reverse


def rounded(depths, width, layers):
    return width*sum((sum(d>h for d in depths)+width-1)//width for h in range(layers))


def prove(winners, bought, layers, width, lower, upper):
    """Only bound histories on purchased prefixes are available."""
    assert len(winners) == 16 and all(bought[i] == layers for i in winners)
    assert all(len(lower[i]) == len(upper[i]) == d+1 for i, d in enumerate(bought))
    threshold = min(upper[i][-1] for i in winners)
    outside = set(IDS)-set(winners)
    assert all(upper[i][-1]<threshold for i in outside)
    depths = [layers if i in winners else next(j for j,x in enumerate(upper[i]) if x<threshold)
              for i in IDS]
    least = max(lower[i][-1] for i in outside)
    other = [layers if i in outside else next(j for j,x in enumerate(lower[i]) if x>least)
             for i in IDS]
    return depths, rounded(other, width, layers)


def case(parts, full):
    subset = SUBSETS[0]
    depth = len(parts)
    energies = [query(p, subset) for p in parts+[full]]
    q = energies[-1]
    start = next(h for h, e in enumerate(energies) if 16*e >= 15*q)
    values = [list(zip(dots(p, subset), [p[i][i] for i in IDS])) for p in parts+[full]]
    @lru_cache(None)
    def endpoint(i,h,sign):
        if h == depth:
            return exact(*values[h][i], i, sign)
        return high(*values[h][i], q-energies[h], i, sign)
    def read(i,h):
        return endpoint(i,h,1)

    order = sorted(IDS, key=lambda i:read(i,start), reverse=True)
    for b in WIDTHS:
        wins, levels = fixed(order, 16, depth, b, start, read)
        got = [None]*64
        for j, i in enumerate(order):
            got[i] = levels[j//b]
        upper = [[read(i,h) for h in range(got[i]+1)] for i in IDS]
        lower = [[reverse(endpoint(i,h,-1)) for h in range(got[i]+1)] for i in IDS]
        needed, alt = prove(wins, got, depth, b, lower, upper)
        lower_price = rounded(needed,b,depth)
        after = rounded([max(h,start) for h in needed],b,depth)
        charge = b*sum(levels)
        assert lower_price <= after <= charge
        assert all(got[i] >= needed[i] for i in IDS)
        # Continue the first group until excluded or finished, then move on.
        prior = []
        serial = 0
        restarted = 0
        for j in range(0,64,b):
            group = order[j:j+b]
            target = prior[15][0] if len(prior) >= 16 else None
            for h in range(start,depth+1):
                if h == depth:
                    prior.extend((read(i,h),i) for i in group)
                    prior = sorted(prior,reverse=True)[:16]
                    break
                if target is not None and max(read(i,h) for i in group) < target:
                    break
            serial += b*h
            restarted += b*int(h>start)
        assert wins == sorted(i for _,i in prior)
        restarts = b*sum(level>start for level in levels)
        assert restarted == restarts
        # A second sweep for any group that was started after the common prefix.
        assert charge <= serial <= 64*depth
        yield dict(width=b, direct=64*depth, start=start, lower=lower_price, other=alt,
                   prefix=after-lower_price, grouping=charge-after,
                   paid=charge, self_ok=int(charge<=min(lower_price,alt)), serial=serial,
                   serial_restart=serial+start*restarts, extra_forwards=restarts)


def run():
    writer = None
    with Path(__file__).with_name('prices.csv').open() as f:
        recorded = {(r['task'],int(r['width'])):r for r in csv.DictReader(f) if r['query']=='0'}
    for group, task, name, layers, parts, full in banks():
        if name != 'suffix':
            continue
        for row in case(parts,full):
            earlier = recorded.pop((task,row['width']))
            assert row['lower']==int(earlier['ideal'])
            assert row['paid']==int(earlier['p15'])
            assert row['extra_forwards']==int(earlier['p15_calls'])-64
            assert row['serial_restart']<=int(earlier['p15_restart'])
            row=dict(group=group,task=task,**row)
            if not writer:
                writer=csv.DictWriter(sys.stdout,fieldnames=list(row),lineterminator='\n')
                writer.writeheader()
            writer.writerow(row)
    assert not recorded


if __name__=='__main__':
    assert __debug__
    run()
