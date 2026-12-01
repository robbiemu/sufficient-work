"""Exact rational indistinguishability for the two-level FD rounding decision."""
from fractions import Fraction as F
import json

# X_plus and X_minus have first row (1,+/-1,0,0,0), followed by
# 2e3, 3e4, 4e5 and a zero row. The nonzero rows are orthogonal.
width, fine, coarse = 5, 4, 2
shape = [5,5]
spectrum = [16, 9, 4, 2, 0]
delta_f = spectrum[fine-1]
retained_f = [s-delta_f for s in spectrum[:fine-1]]
extra = retained_f[coarse-1]
retained_c = [s-extra for s in retained_f[:coarse-1]]
energy = sum(spectrum)
ridge = F(1,50)*energy/width
w0, w1 = F(1,4), F(1,2)
f = round(w0)-w0
conditional = [w1-(sign*f)/(1+ridge) for sign in (-1,1)]
assert conditional == [F(78,281),F(203,281)] and list(map(round,conditional)) == [0,1]
assert (retained_f,delta_f,retained_c,delta_f+extra) == ([14,7,2],2,[7],9)
for sign, claimed in zip((-1,1),conditional):
    X = [[1,sign,0,0,0],[0,0,2,0,0],[0,0,0,3,0],[0,0,0,0,4],[0,0,0,0,0]]
    left = [[sum(a*b for a,b in zip(i,j)) for j in X] for i in X]
    assert all(left[i][j]==0 for i in range(5) for j in range(5) if i!=j)
    assert sorted([left[i][i] for i in range(5)],reverse=True) == spectrum
    G = [[sum(row[i]*row[j] for row in X) for j in range(5)] for i in range(5)]
    assert sum(G[i][i] for i in range(5)) == energy
    assert all(a == 0 for a in G[1][2:])
    assert w1-G[1][0]*f/(G[1][1]+ridge) == claimed
assert [round(F(i,2)) for i in (-5,-3,-1,1,3,5)] == [-2,-2,0,0,2,2]
print(json.dumps(dict(shape=shape,weight_grid=["1/4","1/2",3,0,0],first_code=round(w0),ridge=str(ridge),
                      fine_diagonal=list(reversed([*retained_f,0,0])),fine_delta=delta_f,
                      coarse_diagonal=[0,0,0,0,7],coarse_delta=delta_f+extra,
                      true_conditionals=list(map(str,conditional)),true_codes=list(map(round,conditional)))))
