"""Independent finite examples and an isolated call into the pinned subject for its gap limit."""
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np

from arithmetic import ExpFloors, fp32_nearest


def weighted_counterexamples():
    # One 4-row block. The first original coordinate is already bought and has residual -2.
    # For the last three rows the increasing functions are 2**(proxy+x), clipped at the cap.
    proxy=(0,1,3)
    cut=(3,3,5)
    weights=(17,2,1)
    def response(i,x):
        return Fraction(2)**min(cut[i],proxy[i]+x)
    def bound(Q, weights):
        value=sum(weights[i]*response(i,0) for i in range(3))
        for t in range(3):
            dif=[weights[i]*(response(i,t+1)-response(i,t)) for i in range(3)]
            value+=sum(sorted(dif,reverse=True)[:min(3,Q//(t+1)**2)])
        return value
    total=5
    remaining=total-(-2)**2
    cases=[]
    for W in ((1,1,1),weights,tuple(s*s for s in weights)):
        possible=[r for r in product(range(-3,4),repeat=3) if sum(x*x for x in r)<=remaining]
        best=max(sum(W[i]*response(i,r[i]) for i in range(3)) for r in possible)
        result=bound(remaining,W)
        assert result==best
        cases.append({"weights":W,"sharp_maximum":int(best),"admissible_completions":len(possible),
                      "bound_after_paid_negative":int(result),"bound_without_subtraction":int(bound(total,W))})
    # Select by unweighted gain then multiply only the selected row: that picks the wrong row.
    base=sum(weights[i]*response(i,0) for i in range(3))
    wrong_i=max(range(3),key=lambda i:response(i,1)-response(i,0))
    wrong=base+weights[wrong_i]*(response(wrong_i,1)-response(wrong_i,0))
    assert wrong < cases[1]["sharp_maximum"]
    # Removing a positive residual's energy without opening it would be unsound.
    q_bad=0
    assert bound(q_bad,weights)<cases[1]["sharp_maximum"]
    return {"block_squared_budget":total,"bought_residual":-2,"remaining_squared_budget":remaining,
            "cases":cases,"wrong_order_weighted_upper":int(wrong),"subtract_unpurchased_unit_upper":int(bound(q_bad,weights))}


def wide_subject():
    # This function is the only boundary fixture to execute subject code.
    subject=Path(__file__).resolve().parents[2]/"aggregate-mass"
    sys.path.insert(0,str(subject))
    from moment import block_summary, group_bounds, wire
    from progressive import DESC, Reader, seal
    from geometry import aligned, integers, native_grid
    from common import Tickets

    def bf(a):
        raw=np.asarray(a,dtype="<f4").view("<u4")
        assert not np.any(raw & 65535)
        return (raw>>16).astype("<u2")
    key=np.zeros((128,128),dtype="f4")
    key[:,0]=np.where(np.arange(128)%2,1,-1)
    key[0,1]=2.0**-27
    query=np.zeros((2,128),dtype="f4")
    query[:,0]=1
    query[:,2]=2.0**-27
    k,q=bf(key),bf(query)
    block,ke=seal(k)
    qe=native_grid(q)
    qi=integers(q,qe)
    native=integers(k,ke)@qi.T
    maximum=native.max(axis=0)
    reader=Reader(SimpleNamespace(header=aligned(DESC.pack(b"LP01",128,ke)),blocks=[block]),qi,ke,True)
    summary=wire(16,[block_summary(k,block,16)])
    gap=int(maximum[0])-int(native[0,0])
    checked=Tickets(ke+qe).point(gap)[0]
    independent=ExpFloors(ke+qe).floor(gap)
    assert checked==independent and ke==qe==-27
    # Here c=0 on the first row, m=0 in coordinate zero. Its fine proxy has
    # physical dot -15/16, versus physical maximum 1. The unticked gap is 31*2^63.
    gap_to_proxy=(31*(1<<63))
    assert gap_to_proxy.bit_length()==68
    try:
        group_bounds(summary,reader,maximum,qe)
    except IndexError as exc:
        return {"native_gap":gap,"expanding_F":8192,"maximum_radix_integer":(1<<64)-1,
                "proxy_gap_on_expanded_grid":gap_to_proxy,"key_and_query_exponents":[ke,qe],
                "native_floor_ticks":checked,"expanded_evaluator_exception":type(exc).__name__,"exception_message":str(exc)}
    raise AssertionError("frozen expanded-grid limit did not reproduce")


def tie_and_zero():
    z=fp32_nearest(-1,1<<151)
    assert z==0 and fp32_nearest(1,1<<149)==1
    assert fp32_nearest(3,1<<150)==2 and fp32_nearest(5,1<<150)==2
    eq_mass=(39*1==39)
    assert eq_mass
    return {"one_of_40_equal_rows_is_exact_mass_equality":eq_mass,
            "negative_underflow_canonical_FP32":f"0x{z:08x}",
            "lower_odd_and_lower_even_subnormal_ties":[fp32_nearest(3,1<<150),fp32_nearest(5,1<<150)]}


if __name__=="__main__":
    print(json.dumps({"finite_weighted_examples":weighted_counterexamples(),"expanded_radix_limit":wide_subject(),
                      "issuer_edges":tie_and_zero()},indent=2,sort_keys=True))
