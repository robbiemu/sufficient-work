"""Independent exact small examples for forced-budgets.md. Run without -O."""
from fractions import Fraction as Q
from itertools import combinations

if not __debug__:
    raise RuntimeError("Run without optimization so assertions execute")

e0, e1, e2 = axes = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
g = (1, 1, 0)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True) if a and b)


def trans(A):
    return tuple(zip(*A, strict=True))


def col(v):
    return trans((v,))


def product(A, B):
    return tuple(tuple(dot(row, v) for v in trans(B)) for row in A)


def block(A, B):
    return (tuple(row + (0,) * len(B[0]) for row in A)
            + tuple((0,) * len(A[0]) + row for row in B))


def tag(i, scale=1):
    return tuple(tuple(scale * x * u for u in row) for x in (1, i) for row in axes)


def distance(A, B):
    return sum((a-b)**2 for x, y in zip(A, B, strict=True)
               for a, b in zip(x, y, strict=True) if a != b)


def mean_gram(data):
    values = [(mass, product(A, trans(A))) for mass, A in data]
    return tuple(tuple(sum(m * V[i][j] for m, V in values if V[i][j])
                       for j in range(9)) for i in range(9))


def det(a, b):
    return a[0]*b[1] - a[1]*b[0]


def forcing(p, q, M):
    # For S with columns (1,i), (1,j), test 4q² SᵀS - I positive definite.
    k = 4*q*q
    for i, j in combinations(range(1, q+1), 2):
        assert k*(1+i*i) > 1
        assert k*k*(i-j)**2 - k*(2+i*i+j*j) + 1 > 0
    assert Q(M*M, k) > 8*q*q
    assert 4*q*q > 2*q*q + 2
    cap = p*q
    splits = [(a,d,e) for a in range(1, cap+1) for d in range(1, cap//a+1)
              for e in range(1, cap//(a*d)+1)]
    assert [(a,d,e) for a,d,e in splits if a >= p and d >= q] == [(p,q,1)]
    return len(splits)


def endpoint(t):
    # Pairs represent a + b*r at the positive root of r² + r = 1.
    def mul(x, y):
        a, b = x
        c, d = y
        return a*c+b*d, a*d+b*c-b*d

    r, r2 = (0,1), (1,-1)
    n = (2,-1)  # 1+r²
    assert mul(r, r) == r2
    assert mul(n, n) == mul((5,0), r2)  # r/(1+r²) = 1/sqrt(5)
    assert mul((2*t+1,-1), r) == (-1,2*t+2)  # first coordinate of A(r,1,0)
    assert mul((2*t+1,-1), n) == (4*t+3,-2*t-4)  # residual Rayleigh numerator
    assert mul((1,-1), (2,1)) == (1,0)  # 1-r has an inverse


def check(pair_list):
    t = len(pair_list)
    N = 6*t + 4
    p, q = 1 << (2*t).bit_length(), 1 << (N-1).bit_length()
    M = 16*q*q
    count = forcing(p, q, M)
    endpoint(t)
    legs = [(Q(a,z), Q(b,z)) for a,b,z in pair_list]
    assert all(c*c+s*s == 1 and c*s > 0 for c,s in legs)
    holes = {c*c/2 for c,s in legs}
    assert len(holes) == t
    main, assigned = {}, []
    for c, s in legs:
        for sign in (-1,1):
            assigned.append(len(main)+1)
            for f in ((0,c,sign*s), (0,s,-sign*c), e0):
                main[len(main)+1] = f
    for f in [(1,-1,0), e2, e2] + [e0]*(q-N+1):
        main[len(main)+1] = f
    aux = {i: assigned[(i-2) % (2*t)] for i in range(2,p+1)}
    assert set(aux.values()) == set(assigned)
    F, G, mass, spectra = {}, {}, {}, []
    for i,j in [(1,j) for j in main] + list(aux.items()):
        f,h = (main[j],g) if i == 1 else (e0,e1)
        X = block(tag(i,M), trans((f,h)))
        Y = block(trans(tag(j)), col((1,0)))
        F[i,j], G[i,j] = product(X,Y), product(X,col((0,0,0,0,1)))
        mass[i,j] = Q(1,2*N*(q-N+1 if j >= N else 1)) if i == 1 else Q(1,2*(p-1))
        assert F[i,j] == block(product(tag(i,M),trans(tag(j))),col(f))
        assert G[i,j] == col((0,)*6+h)
        spectra.append((mass[i,j], M*M*(1+i*i)*(1+j*j), dot(f,f), dot(h,h)))
    assert len(mass) == p+q-1 and sum(mass.values()) == 1
    assert min(mass.values()) >= Q(1,2*q*q)
    grams = [mean_gram((mass[k], Z[k]) for k in mass) for Z in (F,G)]
    S = mean_gram((2*N*mass[1,j], F[1,j]) for j in main)
    A = tuple(row[6:] for row in S[6:])
    assert A == ((2*t+2,-1,0),(-1,2*t+1,0),(0,0,2*t+2))
    assert all(S[i][j] == S[0][0] * int(i % 3 == j % 3) for i in range(6) for j in range(6))
    assert 2*S[0][0] > 6*t+7
    cross = sum(mass[k]*dot(trans(F[k])[-1],trans(G[k])[0]) for k in mass)

    # Use unnormalized planes and an independent certificate H - rho I >= 0.
    trials = []
    for w in [e1,e2,(0,1,1),(0,1,-1)] + [(0,s,z*c) for c,s in legs for z in (-1,1)]:
        B = Q(w[2]**2, 2*dot(w,w))
        trials.append(((e0,w), 1, B, (2*t+2-2*B)/(2*N)))
    for r in map(Q, ['0','1/3','1/2','3/5','21/34']):
        B = Q(1,2) + r/(1+r*r)
        trials.append((((1,-r,0),e2), 1-r/(1-r*r), B,
                       (2*t+1+(r*r-2*r)/(1+r*r))/(2*N)))

    masks, replayed = {}, 0
    for plane, mu, B, L in trials:
        assert 0 <= mu <= 1 and dot(*plane) == 0
        rho = 2*N*L+2*mu*B
        R = [[A[i][j] + mu*g[i]*g[j] - (i == j)*rho for j in range(3)] for i in range(3)]
        assert R[0][2] == R[1][2] == 0
        assert min(R[i][i] for i in range(3)) >= 0
        minor = R[0][0]*R[1][1] - R[0][1]**2
        assert minor >= 0 and minor*R[2][2] == 0

        def coords(f):
            return tuple(Q(dot(f,w), dot(w,w)) for w in plane)

        beta = coords(g)
        alpha = {j: coords(f) for j,f in main.items()}
        assert any(det(x,y) for x,y in combinations(alpha.values(),2))
        blocked = [j for j in assigned if not det(alpha[j],beta)]
        assert len(blocked) == int(B in holes)
        if blocked:
            j, = blocked
            assert alpha[j] == (0,0) and dot(plane[1],plane[1]) == 1
            masks.setdefault(B,set()).add(j)

        for delta in ([Q(1,8),Q(1,1024)] if blocked else [Q(0)]):
            if blocked:
                alpha[blocked[0]] = (0,delta)
            U = {1: block(tag(1,M), trans(plane))}
            W = col((0,0,0)+beta)
            V = {j: block(trans(tag(j)),col(alpha[j])) for j in main}
            for i,j in aux.items():
                x,y = alpha[j]
                z,w = beta
                d = det((x,y),beta)
                U[i] = block(tag(i,M), ((w/d,-z/d),(-y/d,x/d),(0,0)))
            D1, D2 = Q(0), Q(0)
            for (i,j), m in mass.items():
                f = distance(product(U[i],V[j]), F[i,j])
                h = distance(product(U[i],W), G[i,j])
                assert (i == 1 and f <= 2*q*q) or (i != 1 and f == h == 0)
                D1 += m*f
                D2 += m*h
            assert D1 == L+delta**2/(2*N) and D2 == B and D1 < 1
            replayed += 1
            if B == 0:
                # Two rare mistakes at the first atom. Both keep D1 below one.
                good = distance(product(U[1],V[1]), F[1,1])
                for i,j in ((1,2),(2,1)):
                    bad = distance(product(U[i],V[j]), F[1,1])
                    penalty = distance(product(U[i],W), G[1,1])
                    eps = Q(1,1+bad)
                    assert bad > 4*q*q and D1+mass[1,1]*eps*(bad-good) < 1
                    assert (1-eps)*good+eps*(bad+Q(penalty,N)) > good
    assert set(masks) == holes and all(len(ids) == 2 for ids in masks.values())
    print(f"t={t} N={N} split={p},{q},1 candidate_splits={count} "
          f"atoms={len(mass)} codes={replayed} missing={','.join(map(str,sorted(masks)))}")
    return (spectra, grams), cross


for left, right in [
    ([(3,4,5)], [(5,12,13)]),
    ([(3,4,5),(4,3,5)], [(40,399,401),(399,40,401)]),
    ([(3,4,5),(4,3,5),(12,5,13)], [(5,12,13),(7,24,25),(15,8,17)]),
]:
    first, cross1 = check(left)
    second, cross2 = check(right)
    assert first == second and cross1 != cross2
print("PASS. Paired singular spectra and individual left Grams agree. Cross moments differ.")
