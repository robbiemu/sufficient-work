"""Rule out two-orbit cores with a non-Klein pair and both moving vectors nonzero."""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product

from klein import P, PERMS, NEXT, require, signs_and_diagonal, transport
from partitions import partitions
from unicycle import components, cycle_of, exact, forms, relaxed, signs_agree


def saturated(group):
    """Every selected component contains its whole cycle and connected extras."""
    options = [frozenset()]
    for part in components(group):
        cycle = cycle_of(part)
        if not cycle:
            continue
        queue = [frozenset(cycle)]
        seen = set(queue)
        for h in queue:
            for e in part-h:
                if any(e[0] == x or e[1] == y for x,y in h):
                    k = h | {e}
                    if k not in seen:
                        queue.append(k)
                        seen.add(k)
        options = [h | k for h in options for k in [frozenset()]+queue]
    return options[1:]


def alphabet(edges):
    """All six images of each label, using a fixed order on anchor permutations."""
    action = {}
    for p,(x,y) in edges.items():
        values = tuple(edges[tuple(g[i] for i in p)][0]
                       for a in permutations(range(3)) for g in [a+(3,4)])
        require(action.setdefault(x,values) == values)
    return action


def candidates():
    choices = []
    for bits in product((-1,1),repeat=5):
        t,d = signs_and_diagonal(bits)
        choices.append(({p:transport(t,p) for p in PERMS},d))
    for edges,eq in partitions():
        action = alphabet(edges)
        klein = {(edges[p],edges[t]) for p in PERMS for j in (3,4) for t in NEXT[p,j]}
        for table,d in choices:
            if not signs_agree(table,edges):
                continue
            data = forms(table,d,edges,eq)
            flags = {x:table[p][2][:2] for p,(x,y) in edges.items()}
            seen = set()
            for g in relaxed(table,d,edges,eq):
                for h in saturated(g):
                    if len(h) < 8 or h in seen:
                        continue
                    seen.add(h)
                    if min(len({e[i] for e in h}) for i in (0,1)) < 4:
                        continue
                    if not exact(data,h):
                        continue
                    other = any((e,f) not in klein and (e[0] == f[0] or e[1] == f[1])
                                for e,f in combinations(h,2))
                    yield other,h,action,flags,set(edges.values())


def code(action, flags, h, reverse):
    left,right = [Counter(e[i] for e in h) for i in (0,1)]

    def item(x):
        a,b = left[x],right[x]
        require(max(a,b) <= 3)
        if reverse:
            a,b = (4-a)%4,(4-b)%4
        return flags[x]+(a,b)

    classes = {frozenset(action[x]) for x in set(left)|set(right)}
    desc = defaultdict(list)
    for S in classes:
        options = [(tuple(item(z) for z in action[x]),action[x]) for x in S]
        key = min(v for v,r in options)
        desc[key].append([r for v,r in options if v == key])
    return tuple(sorted(k for k,a in desc.items() for _ in a)),desc


def identifications(a, b):
    def blocks(key):
        origin = [v[0] for v in a[key]]
        for order in permutations(b[key]):
            for choice in product(*order):
                # Harmonic or equianharmonic orbits have repeated entries.
                # Both words must have exactly the same equality pattern.
                pairs = [(x,y) for u,v in zip(origin,choice) for x,y in zip(u,v)]
                match = dict(pairs)
                if len(set(match.values())) == len(match) and all(match[x]==y for x,y in pairs):
                    yield match
    for parts in product(*(blocks(t) for t in a)):
        yield {x:y for m in parts for x,y in m.items()}


def main():
    todo = []
    index = defaultdict(list)
    stats = Counter()
    for other,h,action,flags,full in candidates():
        stats['candidates'] += 1
        key,d = code(action,flags,h,False)
        index[key].append((h,d,full))
        if other:
            stats['with non-Klein pair'] += 1
            key,d = code(action,flags,h,True)
            todo.append((key,h,d,full))
    for key,h,d,full in todo:
        for g,f,second in index[key]:
            stats['pairs'] += 1
            for match in identifications(d,f):
                stats['matchings'] += 1
                if not any((match[x],match[y]) in g for x,y in h):
                    stats['disjoint selections'] += 1
                require(any((match[x],match[y]) in second for x,y in full
                            if x in match and y in match))
    print(sorted(stats.items()))


if __name__ == '__main__':
    main()
