"""Geometry alone admits two orbits at p=199. Run next to boundary.py and klein.py."""
from collections import Counter

from boundary import canonical, key
from klein import P, PERMS, require, signs_and_diagonal, transport

p = 199
squares = {x*x % p for x in range(1,p)}
want = (0,0,0,0,8)


def chi(x):
    require(x % p)
    return 1 if x % p in squares else -1


def determinant(a,b):
    return 1 if a == p else -1 if b == p else a-b


def normalized(pair, perm):
    marks = (p,0,1)+pair
    x,y,t,c,z = (marks[perm.index(i)] for i in P)
    def cross(u):
        return (determinant(u,y)*determinant(t,x)*
                pow(determinant(u,x)*determinant(t,y),-1,p)) % p
    return cross(c),cross(z)


def signs(pair):
    c,z = pair
    return (chi(c),chi(c-1),chi(z),chi(z-1),chi(z-c))


def main():
    labels,pairs = {},{}
    for pair,tau in (((3,146),-1),((3,129),1)):
        require(signs(pair) == (-1,1,-1,1,tau))
        t,d = signs_and_diagonal(signs(pair))
        require(d == (0,0,0,4,4))
        for perm in PERMS:
            m,s,bits = transport(t,perm)
            x,y = normalized(pair,perm)
            require(bits == signs((x,y)))
            w = [0]*5
            for i in P:
                w[perm[i]] = s[i]*(want[i]+(m-1)*d[i])
            require(labels.setdefault(x,w[4]) == w[4])
            require(labels.setdefault(y,w[3]) == w[3])
            require(pairs.setdefault((x,y),tuple(w)) == tuple(w))
    require(len(pairs) == 240)
    all_edges = {e for e,v in pairs.items() if v == want}
    require(len(all_edges) == 48)
    rights = {10,22,60,64,172,180}
    core = {(x,y) for x,y in all_edges if y in rights}
    require(len(core) == 24)
    for i in (0,1):
        counts = Counter(e[i] for e in core)
        require(len(counts) == 6 and set(counts.values()) == {4})
        print('left' if i == 0 else 'right',sorted(counts))
    orbits = Counter(canonical(p,*e) for e in core)
    require(orbits == {(3,10):12,(3,22):12})
    physical = {key(p,*e) for e in core}
    target = (25,24,24,24,-1)
    require(len(physical) == 24 and target not in physical)
    print('orbit counts',sorted(orbits.items()))
    print('physical keys',len(physical),'physical target hits',0)


if __name__ == '__main__':
    main()
