"""Four cyclic words on ten points, every point used twice.

Each point i has neighbors a,b in one cycle and c,d in the other.
Then x_a*x_b=x_c*x_d=1-x_i, hence the row e_a+e_b-e_c-e_d
specifies a monomial equal to one. Find integer combinations yielding
x_i^2=x_j^2 (or fourth powers) or at least four equal cubes. Verify every
combination directly. Python 3.11+, standard library.
"""
from collections import Counter
from itertools import combinations, permutations, product

I = range(10)
unit = [[int(i==j) for i in I] for j in I]

def layouts(pattern):
    # First repeated edge is 01, then 02, then 03. Opposite multiplicities agree.
    ends = []
    for j, m in enumerate(pattern,1):
        ends += [(0,j)]*m + [tuple(k for k in range(1,4) if k!=j)]*m

    def cycles(v):
        a,*rest = (k for k,e in enumerate(ends) if v in e)
        return [(a,)+p for p in permutations(rest) if p[0]<p[-1]]

    for words in product(*(cycles(i) for i in range(4))):
        # Pairs of letters cannot have matching adjacency in both words.
        rows = []
        for i in I:
            a,b = ends[i]
            u,v = words[a],words[b]
            nu = {u[(u.index(i)+d)%5] for d in (-1,1)}
            nv = {v[(v.index(i)+d)%5] for d in (-1,1)}
            if (nu & nv) or (set(u) & set(v)) - (nu | nv | {i}):
                break
            rows.append([int(j in nu)-int(j in nv) for j in I])
        else:
            yield words, rows

def certificate(rows):
    def sub(a,m,b):
        return [x - m*y for x,y in zip(a,b)]
    pivots = {}
    for i,row in enumerate(rows):
        r = row+unit[i]
        for j in I:
            while r[j] and j in pivots:
                if abs(r[j])<abs(pivots[j][j]):
                    r,pivots[j] = pivots[j],r
                r = sub(r, r[j]//pivots[j][j], pivots[j])
            if r[j]:
                pivots[j] = r
                break
    def implies(a,b,k):
        target = [k*(x-y) for x,y in zip(unit[a],unit[b])]
        r = target+[0]*10
        for i in I:
            if r[i]:
                if i not in pivots or r[i]%pivots[i][i]:
                    return False
                r = sub(r,r[i]//pivots[i][i],pivots[i])
        coeffs = [-c for c in r[10:]]
        if any(sum(c*row[j] for c,row in zip(coeffs,rows))!=target[j] for j in I):
            raise ArithmeticError("invalid certificate")
        return True
    for k in (1,2,4,3):
        for i in I:
            size = 1
            for j in range(i+1,10):
                if implies(i,j,k):
                    size += 1
                    if k!=3 or size>k:
                        return k
    raise ArithmeticError("not eliminated")

if __name__=="__main__":
    for pattern in ((3,1,1),(3,2,0),(2,2,1)):
        results = Counter(certificate(rows) for words,rows in layouts(pattern))
        print(pattern, sum(results.values()), sorted(results.items()))
