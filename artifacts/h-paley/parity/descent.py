# F_71[c]/(c^3+c+1), coordinates a + bc + dc^2.
p=71
assert all((z**3+z+1)%p for z in range(p))
q=p**3
def square(a,b,d):
    return ((a*a-2*b*d)%p) + p*((2*a*b-2*b*d-d*d)%p)+p*p*((2*a*d+b*b-d*d)%p)
paley=[-1]*q
for i in range(1,q):
    paley[square(i%p,i//p%p,i//(p*p))]=1
assert sum(paley)==-1 and paley[0]==-1
def F(x):
    return 1+sum(paley[i+j]*paley[i+((j-1)%p)]*paley[i+((j-x)%p)] for i in range(0,q,p) for j in range(p))
got=[F(x) for x in [31,39,-31,-39,31**2,39**2]]
S=[4,-12,-8,8,0,0]
expected=[s**3-3*p*s+4*(i<2) for i,s in enumerate(S)]
print(q,got,expected)
assert got==expected
