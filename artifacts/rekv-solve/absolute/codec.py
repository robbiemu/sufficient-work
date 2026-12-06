"""Check executable bit fields and disk sizes of the split BF16 reader."""
import numpy as np

from directed import PAGE, Split, aligned, counts, layout, seal

def mask(widths):
    return (np.arange(16)[None,:] < widths[:,None]).reshape(-1)

def pack(row,width):
    bits=np.unpackbits(row.astype('<u2').view('u1'),bitorder='little',axis=1)
    return np.packbits(bits[:,mask(width)],bitorder='little').tobytes()

def unpack(blob,width,c):
    total=int(c*width.sum())
    data=np.unpackbits(np.frombuffer(blob,'u1',count=(total+7)//8),bitorder='little',count=total)
    bits=np.zeros((c,16*128),dtype='u1')
    bits[:,mask(width)]=data.reshape(c,-1)
    return np.packbits(bits,axis=1,bitorder='little').view('<u2')

def encode(s):
    c=counts(len(s.high))
    widths=layout(s.base)
    ptr=[0]
    buf=bytearray()
    pos=0
    for j,b in enumerate(widths):
        rows=slice(j*PAGE,j*PAGE+int(c[j]))
        top=s.high[rows]
        escapes=int(((top>>(8-b))==7).sum())
        size=int(s.prefix_bytes[j])
        part=s.base[j].tobytes()+pack(top,11-b)+s.escaped[pos:pos+escapes].astype('<u2').tobytes()
        pos+=escapes
        assert aligned(len(part))==size
        buf.extend(part.ljust(size,b'\0'))
        part=pack(s.residual[rows],np.where(b>0,b+2,0))
        size=int(s.low_bytes[j])
        assert aligned(len(part))==size
        buf.extend(part.ljust(size,b'\0'))
        ptr.append(len(buf))
    assert pos==len(s.escaped)
    directory=np.asarray(ptr,dtype='<u8').tobytes()
    return directory.ljust(aligned(len(directory)),b'\0'),buf,s.residual_sum.astype('<i2').tobytes()

def decode(n,directory,backing,sums):
    c=counts(n)
    ptr=np.frombuffer(directory,'<u8',count=len(c)+1).astype(int)
    bases=np.stack([np.frombuffer(backing,'u1',128,int(i)) for i in ptr[:-1]])
    widths=layout(bases)
    tails=aligned((c*np.where(widths>0,widths+2,0).sum(1)+7)//8)
    prefixes=np.diff(ptr)-tails
    high=[];low=[];extra=[]
    for j,b in enumerate(widths):
        start,end=ptr[j:j+2]
        part=unpack(backing[start+128:start+128+128*c[j]],11-b,c[j])
        high.append(part)
        count=int(((part>>(8-b))==7).sum())
        extra.append(np.frombuffer(backing,'<u2',count,start+128+128*c[j]))
        assert aligned(128+128*c[j]+2*count)==prefixes[j]
        low.append(unpack(backing[end-tails[j]:end],np.where(b>0,b+2,0),c[j]))
    return Split(bases,np.concatenate(high),np.concatenate(extra),np.concatenate(low).astype('u1'),
                 np.frombuffer(sums,'<i2').reshape(-1,128),prefixes,tails)

def check(words):
    s=seal(words)
    directory,backing,sums=encode(s)
    t=decode(len(words),directory,backing,sums)
    assert all(np.array_equal(getattr(s,k),getattr(t,k)) for k in s.__dataclass_fields__)
    high,rlo,rhi=t.peek()
    low=t.reveal()
    assert ((rlo<=low)&(low<=rhi)).all()
    rebuilt=np.where(low==0,high,high+low)
    assert np.array_equal(rebuilt.astype('<f4').view('<u4'),words.astype('<u4')<<16)
    assert len(sums)==256*len(counts(len(words)))
    return len(directory)+len(backing),len(sums)

def fixture():
    # Identical visible prefix + low sums, distinct page gains for q=e_0.
    one=np.full((32,128),0x3f80,dtype='u2')
    one[1,0]+=17
    two=one.copy()
    two[0,0]+=1
    two[1,0]-=1
    a,b=seal(one),seal(two)
    da,ra,sa=encode(a)
    db,rb,sb=encode(b)
    assert da==db and sa==sb and ra!=rb
    assert ra[:a.prefix_bytes[0]]==rb[:b.prefix_bytes[0]]
    # Every finite BF16 bit pattern, both signs of zero, and assorted short pages.
    finite=np.arange(65536,dtype='u2')
    finite=finite[((finite>>7)&255)!=255]
    check(finite.reshape(-1,128))
    rng=np.random.default_rng(0)
    for n in (1,2,31,32,33,63,64,65):
        block=rng.choice(finite,size=(n,128))
        check(block)
        # Sealing a fresh block leaves prior completed records untouched.
        if n>32:
            _,all_records,all_sums=encode(seal(block))
            _,first,first_sum=encode(seal(block[:32]))
            assert all_records[:len(first)]==first and all_sums[:256]==first_sum

def main():
    import argparse,json
    from pathlib import Path
    from directed import heldout,panel,verified_layer
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fresh',type=Path)
    p.add_argument('--artifacts',default=Path('artifacts'),type=Path)
    p.add_argument('--heldout',type=Path)
    p.set_defaults(panel='fresh',limit_streams=None)
    args=p.parse_args()
    fixture()
    cases=list(panel(args)) if args.fresh else []
    if args.heldout:
        cases.extend(heldout(args.heldout))
    for _,_,_,folder,meta,layer,_,_,_,digest in cases:
        n=meta['prefill_length']
        name=f'layer_{layer:02d}.npz'
        with verified_layer(folder/name,meta['layer_file_sha256']) as z:
            k=z['k']
        for g in range(2):
            packed,sidecar=check(k[:n,g])
            print(json.dumps(dict(id=[meta['id'],layer,g],manifest=digest,n=n,packed=packed,low_sum=sidecar)),flush=True)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('verification requires assertions')
    main()
