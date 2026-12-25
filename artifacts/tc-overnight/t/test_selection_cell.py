"""All candidate-set cells on small banks, with ties and singular Grams."""
from fractions import Fraction as F
from itertools import combinations
from random import Random

from selection_cell import audit, smallest


def direct(tab,k):
    a = {i:sum(row) for i,row in tab.items()}
    choice = set(sorted(a,key=lambda i:(-a[i],i))[:k])
    d = len(next(iter(tab.values())))
    def winners(j,t):
        return set(sorted(a,key=lambda i:(-(1-t)*a[i]-t*d*tab[i][j],i))[:k])
    result = F(1),True
    for j in range(d):
        times = {F(0),F(1)}
        for i,l in combinations(a,2):
            left = a[i]-a[l]
            right = d*(tab[i][j]-tab[l][j])
            if left!=right:
                t = F(left,left-right)
                if 0<=t<=1:
                    times.add(t)
        x = sorted(times)
        for z,t in enumerate(x):
            if winners(j,t)!=choice:
                result = min(result,(t,False))
                break
            if t<1 and winners(j,(t+x[z+1])/2)!=choice:
                result = min(result,(t,True))
                break
    return choice,result


def main():
    rng = Random(37199)
    n = 0
    for d in [1,2,3,4]:
        for count in range(2,9):
            for _ in range(12):
                data = {i:[rng.randint(-4,4) for j in range(d)] for i in range(count)}
                for k in range(1,count):
                    assert audit(data,k)[:2]==direct(data,k)
                    n += 1
    assert audit({0:[2,0],1:[0,1]},1)[1]==(F(1,3),True)
    assert audit({1:[2,0],0:[0,1]},1)[1]==(F(1,3),False)
    assert smallest([[1,1],[1,1]])[0]==1
    assert smallest([[1,-1],[-1,1]])[0]==0
    assert smallest([[0,0],[0,0]])[0]==0
    assert smallest([[1,-2],[-2,1]])[0]==-F(1,2)
    assert smallest([[1,-2],[2,1]])[0]==F(1,2)
    assert smallest([[4,0,0],[0,2,0],[0,0,4]])[0]==1
    print(n,"banks and cutoffs, two tie priorities, six norm extrema")


if __name__=="__main__":
    main()
