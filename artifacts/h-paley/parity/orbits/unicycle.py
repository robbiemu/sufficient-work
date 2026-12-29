"""Check the single-orbit pseudoforest and exact-history restrictions."""
from collections import Counter, defaultdict
from itertools import product

from klein import P, PERMS, require, signs_and_diagonal, span, transport
from partitions import partitions


def signs_agree(table, edges):
    marks, pairs = {}, {}
    for p,(x,y) in edges.items():
        bits = table[p][2]
        if marks.setdefault(x,bits[:2]) != bits[:2] or marks.setdefault(y,bits[2:4]) != bits[2:4]:
            return False
        if pairs.setdefault((x,y),bits) != bits:
            return False
    return True


def relaxed(table, d, edges, eq):
    """Generate supersets of the exact graphs. One determinant, or both."""
    critical = [i for i in P if d[i]]
    require(len(critical) in (0,2))
    ordered = [(p,m,s,edges[p]) for p,(m,s,_) in table.items()]
    sectors = {0: ordered}
    if critical:
        sectors.update({e:[v for v in ordered if v[1] == e] for e in (1,-1)})
    seen = set()
    for w in product((-1,0,1),repeat=5):
        if not any(w):
            continue
        for sector, maps in sectors.items():
            v = list(w)
            if not sector and critical:
                i,j = critical
                a,b = d[i]*w[i],d[j]*w[j]
                if max(a,b) <= 0 or (eq and min(a,b) > 0):
                    continue
                sign = -d[i]*d[j]//16
                v[i],v[j] = sign*w[j],sign*w[i]
            labels, groups = {}, defaultdict(set)
            for p,m,s,(x,y) in maps:
                u = [0]*5
                for i,r in enumerate(w if m == 1 else v):
                    u[p[i]] = s[i]*r
                if labels.setdefault(x,u[4]) != u[4] or labels.setdefault(y,u[3]) != u[3]:
                    break
                if any(u[:4]) and any(u[:3]+u[-1:]):
                    groups[tuple(u)].add((x,y))
            else:
                for group in groups.values():
                    g = frozenset(group)
                    if len(g) >= 4 and g not in seen:
                        seen.add(g)
                        yield g


def components(group):
    todo = set(group)
    while todo:
        part = [todo.pop()]
        for x,y in part:
            for e in list(todo):
                if e[0] == x or e[1] == y:
                    todo.remove(e)
                    part.append(e)
        yield set(part)


def cycle_of(part):
    left = {x for x,y in part}
    right = {y for x,y in part}
    # This checks the pseudoforest bound before any exact pruning.
    require(len(part) <= len(left)+len(right))
    if len(part) == len(left)+len(right):
        cycle = part
        while cycle:
            a,b = [Counter(e[i] for e in cycle) for i in (0,1)]
            keep = {(x,y) for x,y in cycle if a[x] >= 2 and b[y] >= 2}
            if keep == cycle:
                require(all(k == 2 for k in (*a.values(),*b.values())))
                return cycle
            cycle = keep
        raise ValueError('unicyclic component lost its cycle')


def minus(a, b):
    return tuple(x-y for x,y in zip(a,b))


def plus(a, b):
    return tuple(x+y for x,y in zip(a,b))


def scalar(x):
    return (0,0,0,0,0,x)


def forms(table, d, edges, eq):
    # Homogeneous coordinates W[0],...,W[4],1.
    profiles = defaultdict(list)
    base = []
    at_label = {}
    for p,(m,s,_) in table.items():
        key = [None]*5
        for i in P:
            key[p[i]] = tuple(s[i]*(int(k==i)+int(k==5)*(m-1)*d[i]) for k in range(6))
        profiles[edges[p]].append(key)
        x = edges[p][0]
        base.append(minus(at_label.setdefault(x,key[4]),key[4]))
    tests = [minus(at_label[x],scalar(4)) for x in eq]
    return profiles, list(span(base).values()), tests


def exact(data, required):
    profiles, base, tests = data
    key = profiles[next(iter(required))][0]
    rows = base + [minus(a,b) for edge in required for k in profiles[edge]
                   for a,b in zip(k,key)]
    basis = span(rows)
    if 5 in basis:
        return
    h = list(basis.values())

    def zero(f):
        return len(span(h+[f])) == len(h)

    if any(zero(t) for t in tests):
        return
    if any(all(zero(key[i]) for i in P if i != j) for j in (3,4)):
        return
    # Forced constants must have the same residue modulo eight.
    residues = {x%8 for f in key for x in range(-12,13,4) if zero(minus(f,scalar(x)))}
    if len(residues) > 1:
        return
    return key, zero


def classify(cycle, part, data):
    result = exact(data,cycle)
    if not result:
        return 'excluded'
    key, zero = result
    a,b,c,d,e = key

    def equal(r,s):
        return zero(minus(r,s))

    def opposite(r,s):
        return zero(plus(r,s))

    def same_size(r,s):
        return equal(r,s) or opposite(r,s)

    uniform_size = all(same_size(a,x) for x in key)
    if not uniform_size:
        # A tree attached to the cycle must already have a first edge.
        for edge in part-cycle:
            if any(x == edge[0] or y == edge[1] for x,y in cycle):
                more = exact(data,cycle | {edge})
                if more:
                    values, forced = more
                    require(all(forced(minus(values[0],x)) or forced(plus(values[0],x))
                                for x in values))
    if len(cycle) == 6:
        if equal(c,d) and equal(d,e) and (opposite(a,b) or equal(plus(a,b),scalar(8))):
            return '6a'
        if equal(b,d) and equal(d,e) and (equal(a,c) or equal(minus(c,a),scalar(8))):
            return '6b'
        if opposite(d,e) and same_size(a,d) and (equal(b,c) or equal(plus(b,c),scalar(8))):
            return '6c'
        if equal(d,e) and opposite(a,b) and equal(a,c):
            return '6d'
        if equal(d,e) and equal(b,c) and equal(b,d):
            return '6e'
        if equal(d,e) and equal(b,c) and opposite(b,d) and same_size(a,d):
            return '6f'
    if len(cycle) == 10:
        if uniform_size and sum(equal(a,x) for x in key[1:]) == 2:
            return '10'
    if len(cycle) == 12:
        for x,y in ((d,e),(e,d)):
            if not equal(y,scalar(4)):
                continue
            if equal(c,scalar(4)) and equal(a,b) and opposite(a,x):
                return '12'
            if equal(b,scalar(4)) and opposite(a,c) and equal(a,x):
                return '12'
    raise ValueError('cycle without a listed exact-key restriction')


def main():
    counts = Counter()
    choices = []
    for bits in product((-1,1),repeat=5):
        t,d = signs_and_diagonal(bits)
        choices.append(({p:transport(t,p) for p in PERMS}, d))
    for edges,eq in partitions():
        counts['partitions'] += 1
        for table,d in choices:
            if not signs_agree(table,edges):
                continue
            counts['tournaments'] += 1
            data = forms(table,d,edges,eq)
            for group in relaxed(table,d,edges,eq):
                counts['graphs'] += 1
                for part in components(group):
                    cycle = cycle_of(part)
                    if cycle:
                        counts[classify(cycle,part,data)] += 1
    print(sorted(counts.items()))


if __name__ == '__main__':
    main()
