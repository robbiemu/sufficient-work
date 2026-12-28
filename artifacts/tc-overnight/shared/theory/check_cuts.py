"""Exact capacity, coupling and bit tests for bit-cuts.md. Python 3.11."""
from collections import defaultdict, deque
from fractions import Fraction as Q
from itertools import product

pos = lambda v: max(Q(0), v)


class Net:
    def __init__(self):
        self.flow = defaultdict(Q)
        self.cap = defaultdict(Q)
        self.adj = defaultdict(set)

    def add(self, i, j, value):
        assert value > 0 and self.cap[j, i] == 0
        self.cap[i, j] += value
        self.adj[i].add(j)
        self.adj[j].add(i)

    def solve(self):
        # The source and sink are -1 and -2. Extract the largest optimal side.
        while True:
            parent = {-1: None}
            todo = deque([-1])
            while todo:
                a = todo.popleft()
                for b in sorted(self.adj[a]):
                    if b not in parent and self.cap[a, b] > self.flow[a, b]:
                        parent[b] = a
                        todo.append(b)
            if -2 not in parent:
                break
            b, path = -2, []
            while b != -1:
                path.append((parent[b], b))
                b = parent[b]
            d = min(self.cap[x] - self.flow[x] for x in path)
            for i, j in path:
                self.flow[i, j] += d
                self.flow[j, i] -= d
        reached = {-2}
        todo = [-2]
        while todo:
            i = todo.pop()
            for j in self.adj[i]:
                if j not in reached and self.cap[j, i] > self.flow[j, i]:
                    reached.add(j)
                    todo.append(j)
        side = set(self.adj) - reached
        assert -1 in side
        assert all(self.flow[i, j] <= self.cap[i, j] for i in self.adj for j in self.adj[i])
        for i in self.adj:
            if i >= 0:
                assert sum(self.flow[i, j] for j in self.adj[i]) == 0
        assert sum(self.flow[-1, j] for j in self.adj[-1]) == sum(
            v for (i, j), v in self.cap.items() if i in side and j in reached)
        return side - {-1}


def floor_entry(p, q):
    overlap = min(p, q) if 2*p*q > 1 else pos(p+q-1)
    return (p*q)**2 + (1-2*p*q)*overlap


class Instance:
    def __init__(self, p, q, r, s):
        self.p, self.q, self.r, self.s = p, q, r, s
        self.grid = [p, q, r, s]
        assert all(0 < x < 1 for bank in self.grid for x in bank)
        self.n = len(q)
        self.M, self.N, self.J, self.L = [range(len(b)) for b in self.grid]
        self.c = [1-x for x in r]
        self.h = [1-x for x in p]
        self.e = [1-x for x in s]
        c = max(self.c)
        assert c <= min(self.h) and max(self.h) <= min(self.e)
        assert max(self.e)+c <= min(q) and c <= 1-max(q)
        self.X = {(i,j):2*p[i]*r[j]-1 for i in self.M for j in self.J}
        self.Y = {(a,j):2*q[a]*r[j]-1 for a in self.N for j in self.J}
        self.Z = {(i,l):2*p[i]*s[l]-1 for i in self.M for l in self.L}
        self.W = {(a,l):1-2*q[a]*s[l] for a in self.N for l in self.L}
        assert all(x>0 for table in [self.X,self.Y,self.Z,self.W] for x in table.values())
        self.total = [sum(self.Z[i,l] for i in self.M) for l in self.L]
        self.floors = tuple(sum(floor_entry(a,b) for a in p+q for b in bank) for bank in [r,s])
        self.ok = all(self.X[i,j] >= sum(self.Y[a,j] for a in self.N)*
                      max(self.Z[i,l]/self.total[l] for l in self.L)
                      for i in self.M for j in self.J)

    def cost(self, u, z):
        return (sum(w*pos(self.c[j]-u[a]) for (a,j),w in self.Y.items()),
                sum(w*x for w,x in zip(self.total,z))+
                sum(w*pos(u[a]-z[l]) for (a,l),w in self.W.items()))

    def witness(self, u, z, events=None):
        if events is None:
            events = [[[(0,h)] for h in self.h],
                      [[(0,x),(q+x,1)] for q,x in zip(self.q,u)],
                      [[(0,c)] for c in self.c],
                      [[(x,x+e)] for x,e in zip(z,self.e)]]
        cuts = sorted({0,1} | {pt for group in events for row in group for arc in row for pt in arc})
        assert cuts[0] == 0 and cuts[-1] == 1
        means = [[Q(0)]*len(bank) for bank in self.grid]
        losses = [Q(0), Q(0)]
        for left,right in zip(cuts,cuts[1:]):
            mass = right-left
            bits = [[int(not any(lo <= left < hi for lo,hi in row)) for row in group]
                    for group in events]
            for row,word in zip(means,bits):
                for i,bit in enumerate(word):
                    row[i] += bit*mass
            for t in [0,1]:
                losses[t] += mass*sum((u*v-a*b)**2
                    for u,a in zip(bits[0]+bits[1],self.p+self.q)
                    for v,b in zip(bits[t+2],self.grid[t+2]))
        assert means == self.grid
        gap = tuple(x-y for x,y in zip(losses,self.floors))
        if u is not None:
            assert gap == self.cost(u,z)
        return gap

    def price(self, lam, exhaustive):
        assert self.ok and lam>0
        f, n = Net(), self.n
        for (a,l),value in self.W.items():
            f.add(a,n+l,lam*value)
        for l,cap in enumerate(self.total):
            f.add(n+l,-2,lam*cap)
        t = [Q(0)]*(n+len(self.L))
        before, previous, gamma = [Q(0)]*n, set(), {}
        # Increase source capacities in decreasing order of the complement masses.
        # Keep the previous flow. Its increases by batch give a dual witness.
        levels = sorted(set(self.c),reverse=True)+[Q(0)]
        for c,b in zip(levels,levels[1:]):
            batch = [j for j in self.J if self.c[j]==c]
            for a in self.N:
                f.add(-1,a,sum(self.Y[a,j] for j in batch))
            side = f.solve()
            assert previous <= side
            for k in side:
                t[k] += c-b
            previous = side
            for a in self.N:
                gain = f.flow[-1,a]-before[a]
                assert gain>=0
                for j in batch:
                    take = min(self.Y[a,j],gain)
                    gamma[a,j] = take
                    gain -= take
                assert gain == 0
                before[a] = f.flow[-1,a]
        # Check an independent lower certificate on the original shortfalls.
        theta = {(a,j,l):v*f.flow[a,n+l]/before[a] if before[a] else Q(0)
                 for (a,j),v in gamma.items() for l in self.L}
        assert all(x>=0 for x in theta.values())
        assert all(sum(theta[a,j,l] for l in self.L)<=y for (a,j),y in self.Y.items())
        assert all(sum(theta[a,j,l] for j in self.J)<=lam*w for (a,l),w in self.W.items())
        assert all(sum(theta[a,j,l] for a in self.N for j in self.J)<=lam*z
                   for l,z in enumerate(self.total))
        assert all(sum(theta[a,j,l]*self.Z[i,l]/self.total[l]
                       for a in self.N for l in self.L)<=x for (i,j),x in self.X.items())
        assert all(sum(theta[a,j,l]*self.Z[i,l]/self.total[l]
                       for a in self.N for j in self.J)<=lam*z for (i,l),z in self.Z.items())
        d1,d2 = self.witness(t[:n],t[n:])
        assert d1+lam*d2 == sum(x*self.c[j] for (a,j),x in gamma.items())
        if exhaustive:
            for bits in product([0,1],repeat=sum(map(len,self.grid))):
                m = len(self.M)
                h,k,cc,e = bits[:m],bits[m:m+n],bits[m+n:m+n+len(self.J)],bits[m+n+len(self.J):]
                price = sum(x*cc[j]*(1-h[i]) for (i,j),x in self.X.items())
                price += sum(y*cc[j]*(1-k[a]) for (a,j),y in self.Y.items())
                price += lam*sum(z*h[i]*(1-e[l]) for (i,l),z in self.Z.items())
                price += lam*sum(w*k[a]*e[l] for (a,l),w in self.W.items())
                assert price>=sum(x*cc[j] for (a,j),x in gamma.items())
        return d2,d1

    def sweep(self, exhaustive=False):
        c = max(self.c)
        left = (Q(0),self.witness([0]*self.n,[0]*len(self.L))[0])
        zz = [c if self.total[l]<=sum(self.W[a,l] for a in self.N) else Q(0)
              for l in self.L]
        right = (self.witness([c]*self.n,zz)[1],Q(0))

        def split(p,q):
            lam = (p[1]-q[1])/(q[0]-p[0])
            w = self.price(lam,exhaustive)
            if w[1]+lam*w[0]==p[1]+lam*p[0]:
                return [p]
            assert w[1]+lam*w[0]<p[1]+lam*p[0] and p[0]<w[0]<q[0]
            return split(p,w)+split(w,q)

        vertices = split(left,right)+[right]
        assert len(vertices)<=1+self.n*len(set(self.c))
        return vertices


def sample(*banks):
    return Instance(*[[Q(x,100) for x in values] for values in banks])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    small = sample([90],[60],[90,95],[60])
    vertices = small.sweep(True)
    assert vertices==[(0,Q(15,1000)), (Q(4,1000),Q(4,1000)), (Q(8,1000),0)]
    assert small.witness([Q(1,40)],[Q(1,40)])==(Q(19,2000),Q(1,500))
    print("five bits, (beta1,beta2)",small.floors)
    print("excess (D2,D1)",vertices)
    for grid in [([87,89],[60,62],[91,92,94],[60,62]),
                 ([87,89],[60,62],[91,91],[60,61]),
                 ([87,89,89],[63,74],[91,94],[60,65])]:
        case = sample(*grid)
        v = case.sweep(True)
        print("bits", sum(map(len,grid)), "vertices", len(v), "excess",v)
    n = 4
    sharp = Instance([Q(88,100)+Q(1,2**(i+9)) for i in range(8*n)],
                     [Q(60,100)+Q(a,1000) for a in range(n)],
                     [Q(j,100) for j in range(91,95)], [Q(60,100)])
    v = sharp.sweep()
    assert len(v)==17
    print("sharp example",sum(map(len,sharp.grid)),"bits",len(v),"vertices")
    flaw = sample([90],[80,80],[90],[60])
    assert not flaw.ok
    events = [[[(0,Q(1,10))]], [[(Q(2,5),Q(3,5))]]*2, [[(Q(2,5),Q(1,2))]], [[(0,Q(2,5))]]]
    actual = flaw.witness(None,None,events)
    wrong = flaw.cost([0,0],[0])
    assert actual==(Q(31,500),0) and wrong==(Q(11,125),0)
    print("outside condition (1), actual and spurious excess",actual[0],wrong[0])
