"""Small exact comparisons and boundary tests for the cutoff packets."""
from fractions import Fraction as F
from itertools import permutations, product
from math import factorial, prod

from cut_order import build, compress, decision, decode, decode_permutation, encode_permutation
from cut_order import perfect_search, rounds, search, verify


def check(rows,t,parallel=False):
    n=len(rows)
    p=build(rows)
    assert verify(rows,p)
    def read(ids):
        return [decision(rows[i],t) for i in ids]
    want=sum(1<<i for i,b in enumerate(read(range(n))) if b)
    mask,trace=search(p,read)
    assert mask==want and len(trace)<=n.bit_length()
    if parallel:
        for r in range(1,n.bit_length()+1):
            schedule=rounds(n,r)
            answer,path=search(p,read,schedule)
            flat=[i for batch in path for i in batch]
            assert answer==want and len(flat)==len(set(flat))<=sum(schedule)
    if n+1==1<<n.bit_length():
        code=compress(p)
        assert code<factorial(n)*(1<<(n-n.bit_length()))
        assert decode(n,code)[0]==p[0]
        mask,path=perfect_search(n,code,lambda i:(decision(rows[i],t),rows[i][1]<0))
        assert mask==want and len(set(path))==len(path)==n.bit_length()
        return code


def demo():
    assert not verify([(1,-2),(-1,2),(0,0)],((1,0,2),(False,True,False)))
    assert not verify([(1,-2)],((0,),(False,)))
    assert not verify([(1,0),(1,0)],((0,0),(False,False)))
    assert not verify([(1,0)],((1,),(False,)))
    p=build([(1,-2),(-1,2),(0,0)])
    assert p==((0,1,2),(True,False,False))
    try:
        search(p,lambda ids:[True]*len(ids),(1,))
    except ValueError:
        pass
    else:
        raise AssertionError("unresolved interval was accepted")
    grid=list(product(range(-1,2),range(-1,2)))+[(1,-2),(-1,2)]
    count=0
    for rows in product(grid,repeat=3):
        for t in (F(0),F(1,4),F(1,2),F(3,4),F(1)):
            check(rows,t,True)
            count+=1
    print("strict affine tests including zero and tied roots",count)
    for n in (1,3,7):
        packets=set()
        ranks=list(permutations(range(n))) if n<=3 else [
            tuple((a*j+b)%7 for j in range(7)) for a in range(1,7) for b in range(7)]
        for p in ranks:
            assert decode_permutation(n,encode_permutation(p))==p
            for signs in product((-1,1),repeat=n):
                rows=[(s*(-2*r-1),s*2*n) for r,s in zip(p,signs,strict=True)]
                for t in range(n+1):
                    packets.add(check(rows,F(t,n)))
        assert len(packets)==len(ranks)*(1<<(n-n.bit_length()))
        print(n,"rows",len(ranks),"orders",len(packets),"packets")
    for n in range(1,70):
        for r in range(1,8):
            caps=rounds(n,r)
            assert prod(c+1 for c in caps)>=n+1
            if n<=12 and r<=4:
                assert all(prod(c+1 for c in a)<n+1
                           for a in product(range(sum(caps)),repeat=r) if sum(a)<sum(caps))
            # n+1 common-packet instances. One gradient encodes one probe bit.
            packet=(tuple(range(n)),(False,)*n)
            transcripts=set()
            for k in range(n+1):
                rows=tuple((-F(j+1+(0 if j<k else n),2*n+1),1) for j in range(n))
                assert verify(rows,packet)
                ans,path=search(packet,lambda ids:[rows[i][0]+F(1,2)>0 for i in ids],caps)
                assert ans==(1<<k)-1 and len(path)<=r and sum(map(len,path))<=sum(caps)
                transcripts.add(tuple(tuple(rows[i][0] for i in batch) for batch in path))
            assert len(transcripts)==n+1
    print("all prefix lengths through n=69, rounds 1 through 7")
    print("n=64",[(r,sum(rounds(64,r))) for r in range(1,8)])
    print("n=63 exact bits",(factorial(63)-1).bit_length()+63-6)
    print("n=64 sorted IDs and orientations",64*(6+1))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    demo()
