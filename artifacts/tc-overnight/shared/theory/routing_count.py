"""Count support slack and assemble proposed factor predictions over the rationals.

Slots are nonnegative integer labels below n. The local coordinates are columns
listed in the corresponding neighborhood's order, before column weighting.
"""
from collections import deque
from fractions import Fraction as F
from itertools import combinations


def forced_excess(sets,k,force):
    """One integral min cut. Return the value and a minimizing class subset."""
    sets = tuple(tuple(row) for row in sets)
    force = frozenset(force)
    count = len(sets)
    slots = sorted(set().union(*sets))
    index = {c:i+count for i,c in enumerate(slots)}
    s = count+len(slots)
    t = s+1
    rem = [dict() for _ in range(t+1)]
    total = sum(len(row)-k for row in sets)
    inf = total+len(slots)+1

    def edge(i,j,value):
        rem[i][j] = value
        rem[j][i] = 0

    for i,row in enumerate(sets):
        edge(s,i,len(row)-k+(inf if i in force else 0))
        for c in row:
            edge(i,index[c],inf)
    for j in index.values():
        edge(j,t,1)
    value = 0
    while True:
        parent = {s:None}
        queue = deque([s])
        while queue and t not in parent:
            i = queue.popleft()
            for j,cap in rem[i].items():
                if cap and j not in parent:
                    parent[j] = i
                    queue.append(j)
        if t not in parent:
            break
        # Every simple augmenting path ends with a unit residual edge.
        j = t
        while j!=s:
            i = parent[j]
            rem[i][j] -= 1
            rem[j][i] += 1
            j = i
        value += 1
    chosen = [i for i in range(count) if i in parent]
    assert set(force)<=set(chosen)
    answer = len(set().union(*(sets[i] for i in chosen)))-sum(len(sets[i])-k for i in chosen)
    assert answer==value-total
    return answer,chosen


def screen(rows,k):
    rows = tuple(tuple(row) for row in rows)
    if k<1 or any(len(set(row))!=len(row) or len(row)==0 for row in rows):
        raise ValueError("positive width and nonempty slot sets required")
    large = sorted(set(tuple(sorted(row)) for row in rows if len(row)>k))
    small = [set(row) for row in rows if len(row)<=k]
    indices = range(len(large))
    for size in (1,2):
        for group in combinations(indices,size):
            slack,used = forced_excess(large,k,group)
            if slack<k+size-1:
                return dict(count=size==2,spare=False,used=[large[i] for i in used],excess=slack)
    for row in small:
        for a in large:
            if len(row.intersection(a))>=k:
                return dict(count=True,spare=False,used=[a,tuple(sorted(row))],excess=k)
    return dict(count=True,spare=True)


def reduce_rows(rows,n):
    """Rational row reduction, pivots and a nullspace basis."""
    mat = [list(map(F,r)) for r in rows]
    assert all(len(r)==n for r in mat)
    pivots = {}
    for col in range(n):
        rank = len(pivots)
        i = next((a for a in range(rank,len(mat)) if mat[a][col]),None)
        if i is None:
            continue
        mat[i],mat[rank] = mat[rank],mat[i]
        y = mat[rank]
        mat[rank] = [x/y[col] for x in y]
        for a,z in enumerate(mat):
            if a!=rank and z[col]:
                mat[a] = [x-z[col]*w for x,w in zip(z,mat[rank])]
        pivots[col] = rank
    free = [i for i in range(n) if i not in pivots]
    basis = [[-mat[pivots[i]][j] if i in pivots else F(i==j) for i in range(n)] for j in free]
    return mat[:len(pivots)],tuple(pivots),basis


def restrict(rows,columns):
    return [[row[i] for i in columns] for row in rows]


def normalize(n,k,local,small):
    local = tuple((tuple(cols),tuple(tuple(row) for row in z)) for cols,z in local)
    small = tuple(tuple(row) for row in small)
    if k<1 or n<0 or any(not 1<=len(row)<=k for row in small):
        raise ValueError("invalid width, slot count or small neighborhood")
    for cols in [c for c,_ in local]+list(small):
        if len(set(cols))!=len(cols) or any(type(j)!=int or not 0<=j<n for j in cols):
            raise ValueError("neighborhood requires distinct in-range integer slots")
    return local,small


def assembly_space(n,k,local,small):
    """Return L0 and a list of failed rank checks. local pairs are (slots,Z)."""
    local,small = normalize(n,k,local,small)
    constraints = []
    for slots,z in local:
        assert len(slots)>k and len(z)==k
        _,piv,basis = reduce_rows(z,len(slots))
        if len(piv)!=k:
            raise ValueError("need rank k private coordinates")
        for x in basis:
            row = [F(0)]*n
            for j,c in enumerate(slots):
                row[c] = x[j]
            constraints.append(row)
    _,_,space = reduce_rows(constraints,n)
    failures = []
    for cols in [c for c,_ in local]+list(small):
        _,piv,_ = reduce_rows(restrict(space,cols),len(cols))
        if len(piv)<min(k,len(cols)):
            failures.append(tuple(cols))
    return space,failures


def realize(n,k,local,small):
    """Deterministic row construction. None means this sufficient test failed.

    Grow one row at a time. On each still unsaturated restriction one rejected
    linear subspace of coefficient vectors must be avoided.
    """
    local,small = normalize(n,k,local,small)
    space,bad = assembly_space(n,k,local,small)
    if bad:
        return None
    out = []
    sets = [cols for cols,_ in local]+list(small)
    for step in range(k):
        live = [cols for cols in sets if len(cols)>step]
        if not live:
            out.append([F(0)]*n)
            continue
        for t in range((len(space)-1)*len(live)+1):
            row = [sum(v*t**i for i,v in enumerate(col)) for col in zip(*space)]
            if all(len(reduce_rows(restrict(out+[row],cols),len(cols))[1])==step+1 for cols in live):
                out.append(row)
                break
        else:
            raise ArithmeticError("row avoidance bound failed")
    for slots,z in local:
        assert reduce_rows(restrict(out,slots),len(slots))[0]==reduce_rows(z,len(slots))[0]
    for slots in small:
        assert len(reduce_rows(restrict(out,slots),len(slots))[1])==len(slots)
    return out
