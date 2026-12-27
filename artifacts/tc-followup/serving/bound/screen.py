"""Bound packed frontier bytes and logical search work from the given cells."""
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import service as s


def bytes_and_width(rows, bias):
    g = len(rows)
    off,v = s.coefficients(rows, bias)
    a,i,_ = s.ls.compress(off)
    b,j,_ = s.ls.compress(v,True)
    table = s.OVERHEAD+(2*i+7)//8+((10*g+8)*j+7)//8
    shifts = ([a] if any(off) else []) + ([b] if any(v) else [])
    h = max(off[t]+sum(max(0,x) for x in v[t:2*g:2]) for t in (0,1))
    h += sum(max(0,x) for x in v[2*g:])
    return table,max(1,h.bit_length()-min(shifts,default=0))


def price(n, width, g):
    return s.OVERHEAD+(2*n*width+7)//8+(n*(g+8)+7)//8


def uniform(loss, support, pattern):
    """One simultaneous flip improves on every remaining activation."""
    signs = [1-2*(pattern>>j & 1) for j in range(len(support))]
    hi = [0,0]
    for j in range(8):
        diffs = [loss[i][j] for i in support]
        hi[j//4] += max(sum(a*v for a,v in zip(signs,d)) for d in zip(*diffs))
    return max(hi)<=0 and min(hi)<0


def forbidden(rows, free, acts, masks, stop_when, degree):
    """For each removed subcube, record its flipped positions and old values."""
    diff = [[[rows[i][j][1][x]-rows[i][j][0][x] for x in options]
             for j,options in enumerate(acts)] for i in free]
    full = (1 << (1 << len(free)))-1
    zero = [full//((1 << (1 << i))+1) for i in range(len(free))]
    exclusions = []
    trials = 0
    for pos in combinations(range(len(free)),degree):
        for pat in range(1<<degree):
            hits = masks
            for i,j in enumerate(pos):
                hits &= ~zero[j] if pat>>i&1 else zero[j]
            if not hits:
                continue
            trials += 1
            if uniform(diff,pos,pat):
                masks ^= hits
                exclusions.append([list(pos),pat])
                if stop_when(masks.bit_count()):
                    return masks,trials,exclusions
    return masks,trials,exclusions


def screen(rows, bias, max_degree=3):
    """Read exact coefficients but never optimize or access archived results."""
    g = len(rows)
    table, width = bytes_and_width(rows,bias)
    weights,acts,_ = s.bs.reduce_box(rows)
    free = [i for i,z in enumerate(weights) if len(z)>1]
    n = 1<<len(free)
    m = 1<<sum(len(x)>1 for x in acts)
    work = (2*n-1)*m + n*(m*(m+1)//2-1)
    peak = 2*m*n
    info = dict(table=table,width=width,weights=n,branches=m,work=work,peak=peak,
                trials=0,rules=[],counts=[],status="cap not certified")
    if work>s.bs.LIMIT or peak>s.bs.STATES:
        return info
    def fits(k):
        return price(k,width,g) < table
    info["counts"].append(n)
    if not fits(n):
        masks = (1<<n)-1
        for d in range(2,min(max_degree,len(free))+1):
            masks,trials,ex = forbidden(rows,free,acts,masks,fits,d)
            info["rules"].extend(ex)
            info["counts"].append(masks.bit_count())
            info["trials"] += trials
            if fits(masks.bit_count()):
                break
    k = info["counts"][-1]
    info.update(status="smaller" if fits(k) else "abstain", bound=price(k,width,g))
    return info
