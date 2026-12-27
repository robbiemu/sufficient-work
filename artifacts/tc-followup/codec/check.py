"""Independent order and endpoint checks at toy scale, and real-size packet round trips."""
from itertools import product
from random import Random
from hashlib import sha256
import codec as c
import small
import replay


def tiny(g):
    data = small.makesmall(g)
    pairs = list(product(range(0,33,8),repeat=2))
    model = c.Coder(data,g,pairs,bins=2)
    n = model.n
    old,_,used = small.codewords(data,g,32,pairs)
    order = []
    for s in range(4):
        for r in product(range(n),repeat=g):
            if s and max(r)<n-1:
                continue
            order.append((s,min(r) if s else 0,r))
    offset = count = 0
    for s,a,r in sorted(order):
        v = [s+x for x in r]
        _,word,b,e = model.traverse(vector=v)
        assert tuple(word) == r and b == offset
        assert (s,list(r),b,e) == model.traverse(code=b) == model.traverse(code=e-1)
        offset = e
        gains = [model.origin+32*x for x in v]
        block = old.get(tuple(gains))
        if block:
            _,j,residue,last = block
            for i in range(j,last+1):
                y = i*256+residue
                code = model.pack(y,gains)
                assert b <= code < e
                assert model.unpack(code) == (y,gains)
                count += 1
    assert count == used and offset == model.radix
    print("tiles, vectors, used aligned values and radix",g,len(order),used,offset)


def ends(model, rng):
    n,g = model.n,model.g
    m = model.laws[-1].end
    sets = [(s,[d]*g) for s,d in [(0,0),(0,n-1),(1,n-1),(m,n-1)]]
    for j in range(5):
        r = [rng.randrange(n) for _ in range(g)]
        r[-1] = n-1
        if j == 0:
            r[0] = 0
        sets.append((rng.randrange(1,m+1),r))
    checked = 0
    for s,r in sets:
        v = [s+x for x in r]
        u,y,b,e = model.traverse(vector=v)
        assert (u,y) == (s,r)
        for j in (b,e-1):
            assert model.traverse(code=j) == (s,r,b,e)
        first,last = model.first_loss(s,r)
        if last >= first:
            for loss in (first,last-(last-first)%256):
                gains = [model.origin+32*x for x in v]
                assert model.unpack(model.pack(loss,gains)) == (loss,gains)
                checked += 1
    print("full vector blocks, block ends and aligned endpoint checks",len(sets),2*len(sets),checked)


def actual(trial, task):
    g = 76
    if trial < 2:
        words = [(j*513+trial*19)%(1<<77) for j in range(g)]
        raw = replay.tensors.activation_columns(words,task,[1,2,3,4])
        if trial:
            for col,(_,bank) in zip(raw,replay.public(task,g),strict=True):
                cells = c.pk.cells(c.pk.quant(col,127)[0])
                for j in range(888):
                    col[j] = cells[bank.get(j,0)][(j+task)%2]
    else:
        words = [0,replay.EXTENDED-1]*(g//2)
        raw = replay.make(words,task,0,0,tail=(-3072 if task else 3072))
    table = replay.losses(raw,task,g)
    return sum(x for x,_ in table),replay.gains(table)


def main():
    for g in (1,2,3):
        tiny(g)
    rng = Random(241225)
    x,y = c.model(0),c.model(1)
    n = x.radix*y.radix
    assert 1 << 15927 < n < 1 << 15928
    print("combined bits, rounded up millionths",n.bit_length(),-((-n*10**6)>>15928))
    for model in (x,y):
        ends(model,rng)
    for trial in range(3):
        pair = tuple(actual(trial,t) for t in range(2))
        wire = c.encode(pair)
        assert len(wire) == 1991
        assert c.decode(wire) == pair
        print("verified fixed-size packet",trial,len(wire),sha256(wire).hexdigest())


if __name__ == "__main__":
    assert __debug__
    main()
