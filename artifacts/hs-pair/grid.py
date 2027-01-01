"""Small exact-restriction proxies. The disperser is not implemented.
Run python3 -B artifacts/hs-pair/grid.py with assertions.
"""
from random import Random
from collections import Counter
rng = Random(203371)
stats = Counter()
def sign():
    return rng.choice([-1, 1])
def perm(t):
    return rng.sample(range(t), t)
def factor(t):
    p, q = perm(t), perm(t)
    r, c = [sign() for _ in p], [sign() for _ in p]
    flip = t >= 16 and sign() == 1
    H = [[r[i] * c[j] * (-1)**((u & v).bit_count() + int(flip and u < 4 and v % 4 == 0))
          for j, v in enumerate(q)] for i, u in enumerate(p)]
    assert all(sum(a*b for a,b in zip(x,y)) == t*int(i==j)
               for i,x in enumerate(H) for j,y in enumerate(H))
    return H
def gram(templates):
    m = len(templates)
    if not m: return []
    n = len(templates[0])
    Z = 1 << (4*n).bit_length()
    code = sum(sum(x*Z**i for i,x in enumerate(col)) *
               sum(x*Z**(m*i) for i,x in enumerate(col))
               for col in zip(*templates))
    out = [0]*(m*m)
    for a in reversed(range(m*m)):
        scale = Z**a
        z = (2*code+scale)//(2*scale)
        out[a] = z
        code -= z*scale
    assert code == 0
    assert out == [sum(x*y for x,y in zip(v,u)) for u in templates for v in templates]
    stats["Gram decodes"] += 1
    return out
def extract(keys, T, t):
    if not keys: return []
    if len(keys) <= t: return [keys[0]]
    h = len(keys)//2
    left = extract(keys[:h], T, t)
    left_values = {T[i] for i in left}
    right = extract([i for i in keys[h:] if T[i] not in left_values], T, t)
    out = left + right
    assert len({T[i] for i in out}) == len(out)
    assert len(keys) <= t * (2*len(keys).bit_length()+1)*len(out)
    return out
def normalized(v):
    return tuple(x*v[0] for x in v)
def exercise(t, K, trial):
    d=t*t
    P,Q = [factor(t) for _ in range(t)], [factor(t) for _ in range(t)]
    rows = [divmod(i,t) for i in perm(d)]
    cols = [divmod(i,t) for i in perm(d)]
    A = [[P[y][a][b]*Q[b][y][j] for b,j in cols] for y,a in rows]
    # A proxy binning with exact whole hidden blocks.
    names = perm(t)
    bins = [[j for j,(b,_) in enumerate(cols) if b in names[u:u+K]]
            for u in range(0,t,K)]
    while True:
        W = min(bins, key=len)
        q = len(W)//t
        T = [normalized([v[j] for j in W]) for v in A]
        assert max(Counter(T).values()) * q <= t
        reps = []
        while len(reps) < t:
            used = {T[i] for i in reps}
            spare = [i for i in range(d) if T[i] not in used]
            assert spare
            reps.extend(extract(spare,T,t))
        reps = reps[:t]
        dots = gram([T[i] for i in reps])
        bad = next(((reps[u],reps[v]) for u in range(t) for v in range(u)
                    if dots[u*t+v]), None)
        if not bad: break
        i,k = bad
        assert rows[i][0] == rows[k][0]
        bins.remove(W)
        for s in (-1,1):
            part=[j for j in W if A[i][j]*A[k][j]==s]
            assert part and set(Counter(cols[j][0] for j in part).values())=={t}
            bins.append(part)
        stats["pilot refinements"] += 1
    assert max(Counter(rows[i][0] for i in reps).values()) <= q
    word=[0]*d
    for i,W in zip(reps, bins):
        for j in W: word[j]=A[i][j]
    assert all(word)
    peak=max(abs(sum(x*y for x,y in zip(v,word))) for v in A)
    assert peak <= K*q*t
    stats["terminal q="+str(q)] += 1
    stats["peak/t="+str(peak//t)] += 1
    # A noisy list, with bad positions chosen from distinct other groups.
    y0=trial%t
    H=[i for i,(y,a) in enumerate(rows) if y==y0][:t-t//8]
    for l in range(1,1+t//8):
        H.append(next(i for i,(y,a) in enumerate(rows) if y==(y0+l)%t))
    rng.shuffle(H)
    assert len(set(H)) == t
    for _ in range(t//8+1):
        T=[normalized([A[i][j] for i in H]) for j in range(d)]
        R=[]
        while True:
            seen={T[j] for j in R}
            spare=[j for j in range(d) if T[j] not in seen]
            if len(spare)*4 < d: break
            R.extend(extract(spare,T,t))
            g=gram([T[j] for j in R])
            pair = next(((R[u],R[v]) for u in range(len(R)) for v in range(u)
                         if (len(H)-abs(g[u*len(R)+v]))*4<=t), None)
            if pair: break
        if 4*len(spare)<d:
            c=max(R, key=lambda j:T.count(T[j]))
            pilot=[j for j in range(d) if T[j]==T[c]]
            assert len(pilot)>t//2 and len({cols[j][0] for j in pilot})==1
            stats["pure majorities"] += 1
            return
        j,k=pair
        assert cols[j][0]==cols[k][0]
        prod=[A[i][j]*A[i][k] for i in H]
        majority=1 if sum(prod)>0 else -1
        keep=[i for i,p in zip(H,prod) if p==majority]
        assert len(keep)<len(H)
        assert all(rows[i][0]!=y0 for i in set(H)-set(keep))
        assert len({rows[i][0] for i in keep}) < len({rows[i][0] for i in H})
        H=keep
        stats["whole-group removals"] += 1
    assert False
assert __debug__
for t in (8,16):
    for k in (2,4,8):
        for trial in range(8):
            exercise(t,k,trial)
print(dict(sorted(stats.items())))
