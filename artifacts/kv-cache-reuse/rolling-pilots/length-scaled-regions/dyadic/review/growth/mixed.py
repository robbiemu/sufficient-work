from check_reader import np,store,bf16,PHASE,issue
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
n,m=192,128
q = np.zeros((4,128)); q[:,0] = [16,17,18,19]
k = np.zeros((n,128)); k[1:m,0]=-9.; k[m::2,0]=-.25
v = ((np.arange(n*128).reshape(n,128)*137+69)%257-128).astype(float)/8
w = store(bf16(k),bf16(v))
saved = issue.LIMIT
try:
    issue.LIMIT = 0
    r = issue.Run(w,q,PHASE,11217)
finally:
    issue.LIMIT = saved
assert r.log["issued"] and r.counters["terminal_checks"] == 4
assert all(start == 0 for start in r.stops)
tape = r.tape.complete(m)
ret=[0]+list(range(m,n))
for _,h,rows,hot,_,x,_ in r.events:
    tau=r.grid[h][0]
    with localcontext() as c:
        c.prec=130
        wtrue=(D(-9*int(q[h,0]))/D(128).sqrt()).exp()
        retained_true=(D(-int(q[h,0]))/4/D(128).sqrt()).exp()
    a,b = (F(z) for z in (wtrue,retained_true))
    assert all(F(float(lo))<= (b if k[i,0] else 1) <=F(float(hi)) for i,lo,hi in zip(ret,r.rlo[h],r.rhi[h]))
    assert all(F(float(low)) <= a <= F(float(high)) for low,high in zip(r.b.lo[h],r.b.hi[h]))
    expected = []
    for i in range(1,m):
        l,u=tape.interval(i,192)
        assert u*tau < a-F(1,10**99) or l*tau > a+F(1,10**99)
        if u*tau<a:
            expected.append(i)
    assert not hot.any() and expected == rows.tolist()
    ids = ret+expected
    coeffs = [F(float(t)) for t in r.rlo[h]]+[tau]*len(expected)
    for j,word in enumerate(x):
        ratio=sum(c*int(v[idx,j]*8) for idx,c in zip(ids,coeffs))/(8*sum(coeffs))
        candidates=[word,np.nextafter(word,np.float32(-np.inf)),np.nextafter(word,np.float32(np.inf))]
        best=min(candidates,key=lambda f:(abs(F(float(f))-ratio),int(f.view("u4"))%2))
        assert word.tobytes()==best.tobytes()
    print(h,len(rows),len(r.proposed),len(x))
print(r.log["output_sha256"])
