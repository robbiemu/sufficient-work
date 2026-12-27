"""Integer-ray and malformed-report controls for the service guard."""
from itertools import product
from strict import decide, full, run
from encoder import encode
from ledger import decide as ledger_decide, optimum


def sessions():
    def stop():
        raise AssertionError('visited after a stop')
    def short():
        yield None
        yield (0,0,16,0,0)
        yield (1,1,0,0,0)
        stop()
    assert run(short(),stop,16)==(False,False,3)
    assert run([],lambda:(2,2),16)==(True,True,0)
    assert run([(1,1,1,0,0)],lambda:(0,2),16)==(False,True,1)
    assert run([(1,1,1,0,0)],lambda:(2,2),16)==(True,True,1)
    for invalid in [(1,0,1,0,0),(1,1,-1,0,0),(1,1,17,0,0),
                    (5,1,1,0,0),(1,1,1,3,8),('x',1,1,0,0)]:
        assert run([invalid],lambda:(2,2),16)==(True,True,1)
    # End of the first half-open cell. An enclosure may ask for the full row.
    U=1<<192
    assert run([(U,U,U,1,0)],lambda:(U,U),2*U,0)==(True,True,1)
    assert run([(U,U,U,1,1)],lambda:(0,2*U),2*U,0)==(False,True,1)
    assert full(1,1,16) is False
    try:
        full(0,0,1)
    except ValueError:
        pass
    else:
        raise AssertionError('zero denominator accepted')
    print('missing, malformed, truncated, contact, strict tie, both completions and invalid reference checked')


def rays():
    n=early=0
    for p,v,h,u in product(range(-3,4),repeat=4):
        if not h or (not p and not v):
            continue
        a,d,q,vv=p*h,h*h,p*p+v*v,v*v
        for w in [0,1,3,6]:
            code=encode(d,u*u,w)
            for t in (-1,0,1,2):
                spec=p*h+v*u
                truth=(16*spec*abs(spec)>t*abs(t)*q*(d+u*u))
                result=decide(a,d,vv,q,t,4,w,code)
                assert full(spec,d+u*u,q,t)==truth
                n+=1
                if result is not None:
                    assert result==truth
                    early+=1
    print(n,'scalar controls',early,'certified, zero wrong')


def contacts():
    # Cumulative optimization with G normalized to one.
    from ledger import G
    assert optimum([1,3],[(0,G),(G,G)],0)==[(4,G)]
    assert optimum([1,3],[(G//2,G),(G,G)],0)==[(1,G//2),(3,G//2)]
    assert optimum([3,1],[(0,G//2),(G,G)],0)==[(3,G//2),(1,G//2)]
    # Legal fields can squeeze the current full-norm fraction into less than one tick.
    d=1<<120
    norms=[d//2,d//2+1]
    words=[encode(x,d-x,3) for x in norms]
    assert words==[4,3] and ledger_decide(0,norms,[1],1,words)==(None,False)
    print('both binding directions, the unconstrained segment and inner-grid fallback checked')


if __name__=='__main__':
    assert __debug__
    sessions()
    rays()
    contacts()
