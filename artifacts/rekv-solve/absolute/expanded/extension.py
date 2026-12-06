"""Frozen center-aware ranking controls and independent exact V charge."""
import hashlib
import numpy as np
import absolute
import centered
import compact
from directed import pages, aligned
FORECASTS=('center05','center125','center25','sqrt','double')
STATIC=(*centered.FIXED,*FORECASTS)
METHODS=(*centered.MODES,*FORECASTS)

class Alternatives(centered.CenterReader):
    def refresh(self):
        d,mode=self.data,self.mode
        if mode not in FORECASTS:
            return super().refresh()
        extra={'center05':.05,'center125':.125,'center25':.25}
        if mode in extra:
            return self.priority(np.hypot(d.proxy,extra[mode]),d.T,True)
        ids=np.flatnonzero(self.closed)
        eta=d.proxy
        cost=(d.b[:,ids]+eta[:,None]*d.coeff[2][:,ids])/d.T[:,None]
        weight=(self.d+self.m*eta)/d.T
        score=((weight**(.5 if mode=='sqrt' else 2))[:,None]*cost).max(0)
        self.ledger['coeff_read']+=36*len(ids)
        self.ledger['sort']+=d.p+16*len(ids)
        self.rankings+=1
        return ids[np.argsort(-score,kind='stable')]

def packed_values(cache,check=True):
    """Independent exact coding of original BF16 V using seven-bin K layout."""
    if hasattr(cache,'vbytes'):
        return cache.vbytes
    word=(cache.values[:cache.n].astype('f4').view('u4')>>16).astype('u2')
    ex=((word>>7)&255).astype('i2')
    base=absolute.pick_base(ex)
    e=ex-base.repeat(32,0)[:cache.n].astype('i2')
    e[(e<0)|(e>6)]=7
    esc=e==7
    size=128+aligned(176*cache.c+pages(esc,cache.n).sum((1,2)))
    if check:
        top=np.where(esc,word,((word>>8)&128)|(word&127)).astype('u2')
        tag=np.full(128,3)
        for j,c in enumerate(cache.c):
            rows=slice(j*32,j*32+c)
            data=base[j].tobytes()+absolute.pack(e[rows],tag)+absolute.varpack(top[rows],np.where(esc[rows],16,8))
            assert aligned(len(data))==size[j]
            bins=np.frombuffer(data,'u1',128)
            step=absolute.unpack(data[128:128+48*c],tag,c)
            raw=absolute.varunpack(data[128+48*c:],np.where(step==7,16,8))
            decoded=np.where(step==7,raw,((bins+step)<<7)|((raw&128)<<8)|(raw&127))
            assert np.array_equal(decoded,word[rows])
    cache.vbytes=size
    return size

def add_values(row,data):
    vbytes=packed_values(data.cache)
    additional=int(data.directory)
    excess=vbytes-256*data.c
    row['plain_kv']=int(row['plain']+additional+excess.sum())
    row['matched_kv']=int(row['packed']+additional+excess.sum())
    row['v_directory']=additional
    for method in row['methods'].values():
        closed=np.unpackbits(np.frombuffer(bytes.fromhex(method['mask']),dtype='u1'))[:data.p]
        method['kv_bytes']=int(method['bytes']+additional+excess[closed==0].sum())
