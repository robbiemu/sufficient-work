"""Independently decodable residuals using shared absolute mantissa positions."""
from dataclasses import dataclass
import numpy as np

from directed import PAGE, D, aligned, counts, expand_bf16, pages
from codec import pack,unpack

def widths(base,average):
    cost=(2*base[:,:,None].astype(int)+np.arange(5)).reshape(len(base),-1)
    order=cost.argsort(1,kind='stable').argsort(1)
    return (order.reshape(-1,D,5)<D*average).sum(2).astype('i2')

def pick_base(exp):
    ep=pages(exp,len(exp),0)
    peak=ep.max(1)
    base=np.maximum(1,peak-6)
    best=np.zeros_like(peak)
    for d in range(4):
        trial=np.maximum(1,peak-6-d)
        hits=((ep>=trial[:,None,:])&(ep<=trial[:,None,:]+6)).sum(1)
        base=np.where(hits>best,trial,base)
        best=np.maximum(best,hits)
    return base.astype('u1')

def bits(e,b,T):
    start=np.clip(T-e,0,7)
    size=np.clip(T+b-e,0,7)-start
    size=np.where(e==7,0,size)
    return start,size

@dataclass
class Absolute:
    average:int
    T:int
    base:np.ndarray
    e:np.ndarray
    top:np.ndarray
    residual:np.ndarray
    residual_sum:np.ndarray
    prefix_bytes:np.ndarray
    low_bytes:np.ndarray
    plain_bytes:np.ndarray

    def peek(self):
        n=len(self.top)
        base=self.base.astype('i2').repeat(PAGE,0)[:n]
        b=widths(self.base,self.average).repeat(PAGE,0)[:n]
        start,size=bits(self.e,b,self.T)
        mant=self.top.astype('i4')&((1<<(7-size))-1)
        sign=self.top.astype('i4')>>(7-size)
        z=(mant & ((1<<start)-1)) + ((mant>>start)<<(size+start))
        half=(1<<size)//2
        token_exp=base+self.e-134
        high=np.where(sign==0,128+z+(half<<start),-(128+z+((half-(size>0))<<start)))
        hl=np.ldexp(high.astype(float),token_exp)
        esc=self.e==7
        hl[esc]=expand_bf16(self.top[esc])
        return hl,np.ldexp(-half.astype(float),token_exp+start),np.ldexp(np.maximum(half-1,0).astype(float),token_exp+start)

    def reveal(self):
        base=self.base.astype('i2').repeat(PAGE,0)[:len(self.residual)]
        return np.ldexp(self.residual.astype(float),base+self.T-134)

    def sum_delta(self):
        return np.ldexp(self.residual_sum.astype(float),self.base.astype('i2')+self.T-134)

def seal_absolute(word,average=3,T=5):
    assert len(word)>0 and word.shape==(len(word),128) and word.dtype==np.uint16
    assert 1<=average<=3 and 0<=T<=6
    n=len(word)
    exp=((word>>7)&255).astype('i2')
    assert np.all(exp<255)
    base=pick_base(exp)
    bw=widths(base,average)
    b=bw.repeat(PAGE,0)[:n]
    step=exp-base.repeat(PAGE,0)[:n].astype('i2')
    esc=(step<0)|(step>6)
    step[esc]=7
    start,size=bits(step,b,T)
    mant=(word&127).astype('i2')
    neg=word>>15 != 0
    top=(mant&((1<<start)-1))+((mant>>(start+size))<<start)
    top=(top+(neg<<(7-size))).astype('u2')
    top[esc]=word[esc]
    x=(mant>>start)&((1<<size)-1)
    H=(1<<size)//2
    residual=np.where(neg,H-(size>0)-x,x-H)<<np.maximum(step-T,0)
    hb=(1<<b)//2
    assert np.all((-hb<=residual)&(residual<=np.maximum(hb-1,0)))
    sums=pages(residual,n).sum(1)
    assert np.all(sums>=-512) and np.all(sums<512)
    c=counts(n)
    ebits=pages(esc,n).sum((1,2))*8
    missing=pages(size,n).sum((1,2))
    pre=128+aligned((c*D*11+ebits-missing+7)//8)
    plain=128+aligned((c*D*11+ebits+7)//8)
    lo=aligned(16*average*c)
    return Absolute(average,T,base,step,top,residual.astype('i1'),sums.astype('i2'),pre,lo,plain)

def varpack(top,bits):
    data=np.unpackbits(top.astype('<u2').view('u1'),bitorder='little').reshape(*top.shape,16)
    return np.packbits(data[np.arange(16)<bits[...,None]],bitorder='little').tobytes()

def varunpack(buf,bits):
    data=np.zeros((*bits.shape,16),dtype='u1')
    data[np.arange(16)<bits[...,None]]=np.unpackbits(np.frombuffer(buf,'u1'),bitorder='little',count=int(bits.sum()))
    return np.packbits(data,axis=-1,bitorder='little').view('<u2').reshape(bits.shape)

def encode(s):
    c=counts(len(s.top))
    w=widths(s.base,s.average)
    directory=[0]
    out=bytearray()
    sums=bytearray()
    for j,(n,b) in enumerate(zip(c,w)):
        rows=slice(PAGE*j,PAGE*j+n)
        e=s.e[rows]
        sw=np.where(b>0,b+5,0)
        assert sw.sum()<=1024
        half=(1<<sw)//2
        srow=pack(s.residual_sum[j:j+1]+half,sw)
        sums.extend(srow.ljust(128,b'\0'))
        exps=pack(e,np.full(D,3))
        part=s.base[j].tobytes()+exps+varpack(s.top[rows],np.where(e==7,16,8-bits(e,b,s.T)[1]))
        assert aligned(len(part))==s.prefix_bytes[j]
        out.extend(part.ljust(s.prefix_bytes[j],b'\0'))
        part=pack(s.residual[rows]+(1<<b)//2,b)
        assert aligned(len(part))==s.low_bytes[j]
        out.extend(part.ljust(s.low_bytes[j],b'\0'))
        directory.append(len(out))
    d=np.asarray(directory,dtype='<u8').tobytes()
    return d.ljust(aligned(len(d)),b'\0'),out,sums

def decode(n,average,T,directory,out,sums):
    c=counts(n)
    ptr=np.frombuffer(directory,'<u8',count=len(c)+1).astype(int)
    base=np.stack([np.frombuffer(out,'u1',D,int(i)) for i in ptr[:-1]])
    w=widths(base,average)
    low_bytes=aligned(c*16*average)
    pre_bytes=np.diff(ptr)-low_bytes
    exponent=[];top=[];residual=[];sumrows=[];plain=[]
    for j,(rows,b) in enumerate(zip(c,w)):
        i=ptr[j]+128
        e=unpack(out[i:i+48*rows],np.full(D,3),rows).astype('i2')
        end=ptr[j+1]-low_bytes[j]
        widths_top=np.where(e==7,16,8-bits(e,b,T)[1])
        exponent.append(e)
        top.append(varunpack(out[i+48*rows:end],widths_top))
        residual.append((unpack(out[end:ptr[j+1]],b,rows).astype('i2')-(1<<b)//2).astype('i1'))
        sw=np.where(b>0,b+5,0)
        sumrows.append(unpack(sums[128*j:128*(j+1)],sw,1).astype('i2')-(1<<sw)//2)
        plain.append(128+aligned(rows*176+(e==7).sum()))
    return Absolute(average,T,base,np.concatenate(exponent),np.concatenate(top),
                    np.concatenate(residual),np.concatenate(sumrows),pre_bytes,low_bytes,np.asarray(plain))

def check(s,word):
    directory,out,sums=encode(s)
    cp=decode(len(word),s.average,s.T,directory,out,sums)
    for k in cp.__dataclass_fields__:
        assert np.array_equal(getattr(s,k),getattr(cp,k)),k
    hi,rlo,rhi=cp.peek()
    lo=cp.reveal()
    assert np.all(rlo<=lo) and np.all(lo<=rhi)
    rebuilt=np.where(lo==0,hi,hi+lo)
    assert np.array_equal(rebuilt.astype('<f4').view('<u4'),word.astype('<u4')<<16)
    assert len(sums)==128*len(cp.base)
    assert np.array_equal(cp.sum_delta(),pages(lo,len(word)).sum(1))
    return len(directory)+len(out),len(sums)

def fixture():
    finite=np.arange(65536,dtype='u2')
    finite=finite[((finite>>7)&255)!=255]
    rng=np.random.default_rng(0)
    for n in (1,2,31,32,33,63,64,65,len(finite)//128):
        word=finite.reshape(-1,128) if n==len(finite)//128 else rng.choice(finite,size=(n,128))
        for b in (1,3):
            check(seal_absolute(word,b),word)
    # Same visible bytes and sum, but q=e_0 gives different exact gains.
    word=np.full((32,128),0x3f80,dtype='u2')
    word[1,0]+=17
    other=word.copy()
    other[0,0]+=1;other[1,0]-=1
    s,t=seal_absolute(word),seal_absolute(other)
    d,a,b=encode(s);e,x,y=encode(t)
    assert d==e and b==y and a!=x and a[:s.prefix_bytes[0]]==x[:t.prefix_bytes[0]]

if __name__=='__main__':
    fixture()
