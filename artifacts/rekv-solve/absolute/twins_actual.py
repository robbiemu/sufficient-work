"""Same keys and value headers, different output-dependent required opens."""
import json
import numpy as np
from compact import AbsoluteCache,Group,compact,plain_cost
from directed import down,up,exact_sum,rounded,round_bf16
from centered import CenterReader,MODES,UNIT,dense_eta_low,prepare,run,floor_cost

def bf16(a):
    x=a.astype('f4').view('u4')
    assert (x&65535==0).all()
    return (x>>16).astype('u2')

def data(turn):
    n=1024
    k=np.full((n+1,128),2.**-12)
    k[:,:2]=-12
    v=np.zeros_like(k)
    q=np.zeros((6,128))
    q[:3,0]=q[3:,1]=11.3125
    bf16(q)
    for p in range(32):
        i=p*32
        if p<1:
            k[i,0]=k[i+1,1]=5.
            v[i+turn,0]=1.
            v[i+2,0]=-1.
        else:
            v[i+2,0]=1./16
            v[i+3,0]=-1./16
            if p<17:
                k[i,(p-1)//8]=2.
    d=Group(AbsoluteCache(bf16(k),bf16(v),n,3,5,True),q,n+1,audit=True)
    compact(d)
    prepare(d)
    return d

def fixed_order(d,order):
    r=CenterReader(d,'fixed')
    r.initial()
    for i in order:
        r.expand(np.array([i]))
        if r.can_stop():
            c=r.candidate()
            if (c[1]<=np.nextafter(.05,0.)).all(): return r.report(*c)
    assert False

def twins():
    a,b=data(0),data(1)
    for field in ('q','c','suffix','suffix_num','planes','coeff','b','vlo','vhi','anchor','T','proxy','gain_share','mass'):
        assert np.array_equal(getattr(a,field),getattr(b,field)),field
    for field in ('keys','vcenter','verr','anchor','anchor_norm','center_cap','rho','max_dev','scale'):
        assert np.array_equal(getattr(a.cache,field),getattr(b.cache,field)),field
    assert a.tape12==b.tape12
    common=[0]+list(range(1,8))+list(range(9,16))+[8,16]+list(range(17,32))
    rows=[]
    for ix,d in enumerate((a,b)):
        eta,w=floor_cost(d)
        h=3*ix
        # The sum of all negative entries is a safe weakening, even if zero.
        credit=sum(min(0,x) for x in w[h])
        reveal=w[h,:1].min()
        pressure=w[h,1+8*ix:9+8*ix].min()
        assert reveal+credit>UNIT and 2*pressure+credit>UNIT
        r=CenterReader(d,'observed')
        order=r.initial()
        assert order[0]==0
        methods={tag:run(d,tag,1) for tag in MODES}
        methods['attaining']=fixed_order(d,common)
        assert methods['observed']['opened']==8
        assert methods['attaining']['opened']==8+ix*7
        # Stronger check for the emitted mixed BF16 return itself. No
        # other numerator can affect coordinate zero, in any batch/order.
        assert np.all(d.cache.vcenter==0) and np.all(d.nums[1:]==0)
        assert np.all(d.suffix_num==0) and np.isfinite(d.nums).all()
        assert d.reference.lower[h,0]>.05
        mnom=d.coeff[1,h];zlow=d.mass[0,h]
        zmax=np.maximum(mnom,zlow)
        active=np.arange(1+8*ix,9+8*ix)
        assert np.all(zlow[active]==zlow[active[0]])
        assert np.all(mnom[active]==mnom[active[0]]) and zlow[active[0]]>mnom[active[0]]
        zmax[active[:2]]=mnom[active[:2]]
        den=rounded(d.suffix[0,h]+exact_sum(zmax),up)
        smallest=round_bf16(np.asarray([down(d.nums[0,h,0]/den)]))[0]
        assert down(smallest-d.reference.upper[h,0])>.05
        rows.append(dict(world=ix,min_error=float(down(smallest-d.reference.upper[h,0])),plain=plain_cost(d),matched=d.packed,
                          eta=eta.tolist(),negative_units=int(credit),reveal_units=int(reveal),
                          pressure_units=int(pressure),methods=methods))
    return rows

if __name__=='__main__':
    if not __debug__:raise RuntimeError('verification requires assertions')
    print(json.dumps(twins(),allow_nan=False))
