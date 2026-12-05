"""Integer range checks and synthetic acceptance/rejection cases."""
import json
import numpy as n
from integer_oracle import W, common, split, intdot, Capture, compare, PASS
assert float(PASS)<1/20
i=n.arange(-W,W+1,dtype=n.int32)
h,l=split(i)
assert n.array_equal(256*h.astype(n.int32)+l,i)
for size in (8,9,10):
    b=2**(size-8)
    top=2**(size-1)
    k=n.arange(-top,top,dtype=n.int16)
    v=n.arange(-2**(15-size),2**(15-size),dtype=n.int16)
    high=(k//b).astype(n.int8)
    share=(v[:,None]*b+(k&(b-1))[None,:]).astype(n.int8)
    assert n.all(high[None,:].astype(n.int32)*b+(share&(b-1))==k[None,:])
    assert n.all(share.astype(n.int32)//b==v[:,None])
    a=n.array([-W,-W+127,-129,128,W-128,W],n.int32)
    i=n.tile(a[:,None,None],(1,1,128))
    c=n.tile(k[None,None,:],(1,128,1))
    assert n.array_equal(intdot(i,(c//b).astype(n.int8))*b+intdot(i,(c&(b-1)).astype(n.int8)),
                         a[:,None,None].astype(n.int64)*128*k)
print(json.dumps(dict(checked_signed_queries=2*W+1,checked_kv_byte_pairs=3*65536)))
nrows=257
Q=n.zeros((6,128));K=n.zeros((nrows,128));V=n.zeros((nrows,128))
def case(name,q,k,v,accept):
    inp=tuple(common.bf16_words(common.round_bf16(x)) for x in (q,k,v))
    a=Capture(name,10,(*inp,256,name))
    o=compare(a,2,True)['arms']['feedback']
    assert o['pass_all']==accept
    print(json.dumps(dict(name=name,**o)))
case('zeros',Q,K,V,True)
V[::2]=1;V[1::2]=-1
case('cancelling',Q,K,V,True)
case('small-scale',Q+2.**-55,K+2.**-55,V*2.**-33,True)
Q[:,0]=1
K[:,0]=n.linspace(-2000.,0,nrows)
case('exponential-underflow',Q,K,V,True)
Q[:,0]=2.**16;K[:128,0]=-2.**16;K[128:,0]=2.**16
case('hidden-bad-score',Q,K,V,False)
try:
    case('subnormal-rejection',Q,K,V*2.**-133,True)
except ValueError as e:
    print(json.dumps(dict(name='subnormal-rejection',cause=str(e))))
else:
    raise ArithmeticError('subnormal input was accepted')
