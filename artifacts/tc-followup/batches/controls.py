"""Two panels requiring conflicting batch choices and a sharp fixed-group price."""
from replay import fixed, regroup, high, exact
from itertools import permutations, product


def fork(y):
    q = (2, 1, 1)
    rows = [(4, 0, y), (1, -2, 0), (-1, 4, 0), (-1, 0, 0)]
    def read(i, h):
        a = sum(u*v for u,v in zip(rows[i][:h+1], q))
        d = sum(z*z for z in rows[i][:h+1])
        return high(a,d,2-h,i,1) if h<2 else exact(a,d,i,1)
    assert sorted(range(4), key=lambda i:read(i,2), reverse=True) == [0,2,1,3]
    w = read(0, 2)
    necessary = [[i for i in range(4) if read(i,h)>=w] for h in (0,1)]
    got, counts, mixed = regroup(4, 1, 2, 2, read)
    assert got == [0]
    print('tail', y, 'rows needed', necessary, 'stages paid', counts)
    return necessary, counts


def partitions():
    # Query (1,1). Each purchased pair advances to the final coordinate.
    total = 0
    for xs in product((-1, 1),repeat=4):
        for ys in product((-1,1),repeat=4):
            def read(i,h):
                return exact(xs[i]+ys[i], 2, i, 1) if h else high(xs[i], 1, 1, i, 1)
            order = sorted(range(4), key=lambda i:read(i,1), reverse=True)
            for k in (1,2,3):
                threshold = read(order[k-1],1)
                for j in (1,2,3):
                    ids = [0, j]+[i for i in (1,2,3) if i!=j]
                    f, cost = fixed(ids,k,1,2,0,read)
                    assert f==sorted(order[:k])
                    assert cost==[int(any(read(i,0)>=threshold for i in ids[s:s+2]))
                                  for s in (0,2)]
                    total += 1
    print(total,'fixed partition prices and sets')


def sharp():
    for order in permutations(range(4)):
        # Four groups, two candidates per group. Two positive groups.
        pos = [i<2 for i in order]
        end = min(max(i for i,z in enumerate(pos) if z==t) for t in (True,False))
        j = order[end]*2
        x = [1]*4+[-1]*4
        y = x[:]
        y[j] *= -1
        def read(i,h):
            return exact(x[i]+y[i],2,i,1) if h else high(x[i],1,1,i,1)
        def opposite(i,h):
            return exact(x[i]+y[i],2,i,-1) if h else high(x[i],1,1,i,-1)
        assert sorted(range(8), key=lambda i:read(i,1), reverse=True)[:4] in (
            [0,1,2,3], [0,1,3,2], [1,2,3,0])
        a, b = [fixed(range(8),4,1,2,0,f) for f in (read,opposite)]
        assert a[0] == [0,1,2,3] and b[0] == [4,5,6,7]
        assert sorted([sum(a[1]),sum(b[1])]) == [2,4]
    print('24 first-completion orders checked at four groups of two')


if __name__ == '__main__':
    assert __debug__
    assert fork(2) == ([[0,1],[0]], [1,1])
    assert fork(-3) == ([[0,1,2,3],[0,2]], [2,2])
    partitions()
    sharp()
