"""Recompute the Kendall hinge certificate with independently packed integers."""
from fractions import Fraction as F
from math import comb

# B for radii 0..40 packed as digits in base 2**80. Total possible
# 40*2**64 < 2**79, so each comparison has one spare high bit.
R = 40
unit = 1 << 80
power = unit**(R+1)
ones = (power-1)//(unit-1)
guard = ones*(unit//2)
zeroedge = sum(i*unit**i for i in range(R+1))


def pointwise_max(x, y):
    ge = ((guard + x - y) & guard) >> 79
    choose_x = ge*(unit-1)
    return (choose_x & x) | (~choose_x & y)


assert pointwise_max(zeroedge, 20*ones) == sum(max(20,i)*unit**i for i in range(R+1))


def upper_bound(n, edges, sample):
    table = {(0,0):zeroedge}
    for size in range(1,n+1):
        nxt = {}
        for (e,j), value in table.items():
            # Extend a state by adding one universal or isolated vertex.
            # For j-subsets containing it, a universal vertex adds j-1 edges.
            for total, shift in ((e, 0), (e+size-1, j)):
                if total > edges or total + comb(n, 2)-comb(size, 2) < edges:
                    continue
                if 0 < j and j <= sample and j >= sample-(n-size):
                    with_vertex = table[e, j-1]
                    if shift:
                        with_vertex = (with_vertex << (80*(shift-1))) % power
                    both = value + with_vertex
                    nxt[total,j] = pointwise_max(both, nxt.get((total,j),0))
                if j == 0 and sample <= n-size:
                    nxt[total,0] = zeroedge
                if j == size-1 and size <= sample:
                    nxt[total,size] = zeroedge*(unit**total)%power if total <= R else 0
        # Keep the zero-size state needed when a later transition includes a vertex.
        table = nxt
    return table[edges,sample] >> (80*R)


# Forward reachability with both j and j-1 requires j retained as soon as
# the preceding size is allowed. Keep all sizes up to the final sample.
upper = upper_bound(64, 505, 29)
assert upper == 613282303474048184
w = sum(comb(16, h) * comb(48, 29-h) for h in range(7,11))
assert w == 884359469524090560
# Count fitting subsets containing a given population pair. Divide by the
# chance of that pair occurring in the pilot to obtain conditional weights.
weights = []
for a,b in ((2,0), (0,2), (1,1)):
    favorable = sum(comb(16-a,h-a)*comb(48-b,29-h-b) for h in range(7,11))
    incl = F(comb(10,a)*comb(22,b), comb(16,a)*comb(48,b))
    weights.append(F(favorable,w)/incl)
assert all(F(x,1000) >= y for x,y in zip((646,905,764),weights))
risk = F(upper,14*w)
assert risk == F(76660287934256023,1547629071667158480) < F(1,20)
print('Kendall B', upper, 'W', w, 'weights', *weights, 'risk', risk)
