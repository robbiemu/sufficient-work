"""Exact round trips on visible prefixes, tied values and unseen endings."""
from collections import Counter
from itertools import combinations_with_replacement
from math import comb
from pathlib import Path
from menu import capacity,encode,decode,width
import sys
X=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(X/'cutoff'))
from bank import banks,IDS,choices
import encoder


def rank(word):
    # In ascending reversed order, add the index to get an ordinary subset.
    return sum(comb(j+t,t+1) for t,j in enumerate(reversed(word)))


def recover(number,l):
    a=l+6
    word=[]
    for k in range(l,0,-1):
        while comb(a,k)>number:
            a-=1
        word.append(a-(k-1))
        number-=comb(a,k)
        a-=1
    assert number==0
    return tuple(word)


def check(l,d,t):
    # Compare with the independent original directed-square-root encoder.
    word=tuple(encoder.encode(x,t-x,3) for x in d)
    assert all(i>=j for i,j in zip(word,word[1:]))
    full=rank(word)
    assert 0<=full<comb(l+7,7) and word==recover(full,l)
    num=encode(d,t)
    # Only the code, public menu length and stream enter this loop.
    got=tuple(decode(l,iter(d),num))
    assert got==word
    return num,word


def small():
    total=collisions=0
    for l in (2,3,4):
        table={}
        for seq in combinations_with_replacement(range(1,14),l+1):
            num,w=check(l,seq[:-1],seq[-1])
            for i in range(l):
                key=(num,seq[:i+1])
                assert table.setdefault(key,w[i])==w[i]
            total+=1
        collisions+=len(table)
    print('integer controls, code-prefix pairs',total,collisions)
    # A valid word at or across the only rational internal boundary.
    k=1<<120
    a=check(3,[k-1,k,k+1],2*k)[1]
    assert a==(4,4,3)
    # The 192-bit enclosure is too wide here. Avoid using it as an oracle.
    k=1<<250
    d=[k-1,k,k+1]
    assert tuple(decode(3,d,encode(d,2*k)))==a
    try:
        encoder.encode(k-1,k+1,3)
    except ArithmeticError:
        pass
    else:
        raise AssertionError('expected the fixed-precision control to stop')
    for l in (6,12):
        n=comb(l+7,7)
        assert all(rank(recover(j,l))==j for j in range(n))
        print('row and 64-candidate widths, progressive',l,width(n),width(n**64),
              'current only',width(capacity(l)),width(capacity(l)**64))
    print('boundary',a)
    # A binary64 ratio just above cos^2(pi/16). Never multiply it by floats.
    f=.9619397662556435
    x,y=f.as_integer_ratio()
    t=(4*x-2*y)**2-2*y*y
    assert 2*x>y and t>0 and t*t>2*y**4
    assert encode([x],y)==0 and list(decode(1,[x],0))==[0]
    for args in [([f],1.),([x],float(y)),([0],y),([1,0],2),([True],1)]:
        try:
            encode(*args)
        except ValueError:
            continue
        raise AssertionError(args)
    print('integer ratio above first edge, label',x,y,0)
    for args in [(1,[f],0),(1,[x],0.),(True,[x],0),(6,[1],-1),(6,[1],596),(6,[0],0),(6,[1,2,1],0),(6,[1,10],0)]:
        try:
            list(decode(*args))
        except ValueError:
            continue
        raise AssertionError(args)


def archive():
    rows={}
    for group,task,name,layers,parts,g in banks():
        if name!='suffix':
            continue
        stats,words,labels=rows.setdefault((group,layers),(Counter(),set(),set()))
        stats['panels']+=1
        depths=[d for _,d,_,_ in choices(name,parts,g)]
        assert all(j is not None for j in depths)
        for i in IDS:
            d=[p[i][i] for p in parts]
            num,w=check(layers,d,g[i][i])
            words.add(w)
            labels.add(num)
            stats.update(candidates=1,fields=layers,lookups=len(depths),
                         prefix=sum(j+1 for j in depths))
            # A request can end immediately after any decoded prefix.
            j=depths[0]
            assert tuple(decode(layers,iter(d[:j+1]),num))==w[:j+1]
    print('group levels panels candidates fields lookups prefix-work distinct-words distinct-code')
    both=Counter()
    for (g,l),(s,words,labels) in sorted(rows.items()):
        print(g,l,*s.values(),len(words),len(labels))
        both.update(s)
    print('all',*both.values())


if __name__=='__main__':
    assert __debug__
    small()
    archive()
