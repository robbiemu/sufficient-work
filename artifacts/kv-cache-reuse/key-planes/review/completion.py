"""Exhaust a small shared-transcript certificate with a missing value direction."""
from decimal import Decimal, localcontext
import numpy as np

from audit_wire import candidate as K, value, scalar_pair
from audit_native import decode, rn32_bf16, grouped, ws


def main():
    ids=np.array([0,1,0,0],dtype="<u2")
    hist=K.Positions(ids)
    before=np.zeros((2,128),dtype="<u2")
    before[0,0],before[0,64]=0x3f90,0xbfc0
    mask=np.zeros(128,dtype="<u2");mask[[0,64]]=15
    box=hist.bounds(before,mask)
    q=np.zeros((6,128));q[:,0]=[1.,-.75,.125,.25,.75,-.375];q[:,64]=[.5,1.25,-.25,.5,-1.,-.125]
    # Deterministic BF16 values with one class small enough to omit at every head.
    iid=np.arange(128)
    base=(np.mod(iid*53+1,251)-123)/128.
    values=np.stack((base,base/1024.))
    vals=rn32_bf16(values)
    tailvals=np.stack((base[::-1],-base))
    tailvals=decode(rn32_bf16(tailvals)).astype("f8")
    tailkeys=np.zeros((2,128));tailkeys[:,0]=[.75,-1.];tailkeys[:,64]=[-.5,1.25]
    shift=K.ci.scores(q,tailkeys)[1].max(1);tw=ws(q,tailkeys,shift)
    lo,hi=grouped(*hist.weights(q,box,shift),ids)
    vdecoded=decode(vals).astype("f8")
    norms=K.ci.norm_bounds(vdecoded)
    pkt=K.packed.Packed(vals)
    x,detail=K.sparse.output(q,tw,tailvals,lo,hi,norms,vals,pkt,False)
    assert detail["used_value_classes"]==1 and detail["value_mask"]=="01"
    assert detail["value_policy"]=="sparse_raw"
    # The sign change leaves the public norm bytes, paid V and actual receipt fields identical.
    revers=vals.copy();revers[1]^=32768
    other=decode(revers).astype("f8")
    ou=K.ci.norm_bounds(other)
    assert np.array_equal(ou,norms)
    other_packet=K.packed.Packed(revers)
    assert other_packet.bill()==pkt.bill()
    y,info=K.sparse.output(q,tw,tailvals,lo,hi,ou,revers,other_packet,False)
    assert np.array_equal(y,x) and info==detail
    bounds=detail["bound"]
    max_seen=np.zeros(6)
    with localcontext() as ctx:
        ctx.prec=60
        d=Decimal(128).sqrt()
        dt=lambda f:Decimal.from_float(float(f))
        qx=[dt(w) for w in q[:,0]];qy=[dt(w) for w in q[:,64]]
        Dv=[[dt(w) for w in v] for v in np.r_[vdecoded,tailvals]]
        energy=[sum(v*v for v in vector) for vector in Dv]
        for a in range(16):
            for b in range(16):
                r0=[scalar_pair(value(0x3f90+a),value(0xbfc0+b),
                                float(hist.cos[i,0]),float(hist.sin[i,0])) for i in (0,2,3)]
                for h in range(6):
                    def weight(k0,k1):
                        return ((qx[h]*dt(k0)+qy[h]*dt(k1))/d).exp()
                    m0=sum(weight(u,v) for u,v in r0)
                    weights=[m0,Decimal(1),weight(.75,-.5),weight(-1.,1.25)]
                    Z=sum(weights);E=sum(w*e for w,e in zip(weights,energy))
                    for sign in (-1,1):
                        coeff=[m0,Decimal(sign),weights[2],weights[3]]
                        err2=Decimal(0)
                        for j in range(128):
                            target=sum(c*v[j] for c,v in zip(coeff,Dv))/Z
                            err2+=(dt(x[h,j])-target)**2
                        err=(err2/(E/Z)).sqrt()
                        assert err<=dt(bounds[h])
                        max_seen[h]=max(max_seen[h],float(err))
    print("512 completions x six heads, key low nibbles and unfetched V direction")
    print("actual maxima",max_seen.tolist())
    print("certificate",bounds,"value mask",detail["value_mask"],"bytes",detail["read_value_bytes"])


if __name__=="__main__":main()
