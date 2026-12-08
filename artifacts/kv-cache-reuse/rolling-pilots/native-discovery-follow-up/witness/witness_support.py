"""Query-independent three-witness support sets for 16 chronological rows."""
from itertools import combinations
import numpy as np


def gap_grid():
    return np.array(list(range(8))+[(4+j)*(1<<(e-2)) for e in range(3,17) for j in range(4)],dtype=np.int64)


def comb_rank(a,b,c):
    # Colexicographic rank for a < b < c. Exactly 560 possible codes.
    return a+b*(b-1)//2+c*(c-1)*(c-2)//6


def mask_grid():
    masks=np.zeros(560,dtype='<u2')
    for a,b,c in combinations(range(16),3):
        masks[comb_rank(a,b,c)]=(1<<a)|(1<<b)|(1<<c)
    assert len(np.unique(masks))==560
    return masks


GAPS=gap_grid()
MASKS=mask_grid()
assert len(GAPS)==64 and np.all(np.diff(GAPS)>0)


def pack(scores,step):
    """Round the scores outwards and encode a cap for IDs outside the top three."""
    grid=-((-scores.reshape(-1,16))//step)
    order=np.argsort(-grid,axis=1,kind='stable')
    winners=np.sort(order[:,:3],axis=1)
    top=grid[np.arange(len(grid)),order[:,0]]
    other=grid[np.arange(len(grid)),order[:,3]]
    gap=np.searchsorted(GAPS,top-other,side='right')-1
    rank=comb_rank(*winners.T)
    assert np.all((rank>=0)&(rank<len(MASKS)))
    return top,((gap<<10)|rank).astype('<u2')


def support_rows(record):
    word=record['w'].astype(np.int64)
    rank=word&1023
    if np.any(rank>=len(MASKS)):
        raise ValueError('invalid witness subset rank')
    mask=MASKS[rank].astype(np.int64)
    exception=(mask[None] >> np.arange(16)[:,None,None])&1
    # Signed int64 avoids any subtraction in the packed int16 endpoint.
    return record['t'].astype(np.int64)[None]-(1-exception)*GAPS[word>>10][None]


def cap_rows(record,coefficients,radius,center,maxd,error,iv,ph):
    table=np.ldexp(support_rows(record).astype(float),-7)
    radial=np.broadcast_to(radius[None,:,None],(16,len(radius),1))
    values=np.concatenate([table,radial],axis=2)
    c=np.where(values>=0.,coefficients[:,:,1],coefficients[:,:,0])
    terms=iv.up(values*c)
    support=iv.up(iv.up(terms[:,:,0]+terms[:,:,1])+terms[:,:,2])
    return iv.up(center[None]+ph.score_upper(iv.up(support+iv.up(error*maxd)[None]))).T


def fixture():
    scores=np.array([[40,37,14,22,0,9,0,-5,7,5,1,2,-1,9,4,5]],dtype=np.int64)
    t,w=pack(scores,1)
    d=np.dtype([('t','<i2',(4,2)),('w','<u2',(4,2))])
    rec=np.zeros(1,dtype=d)
    rec['t']=t[0];rec['w']=w[0]
    recovered=support_rows(rec[0])[:,0,0]
    assert (recovered>=scores[0]).all() and recovered[0]==40 and recovered[2]<40
    tied=np.ones((1,16),dtype=np.int64)*7
    tt,ww=pack(tied,1)
    rec['t']=tt[0];rec['w']=ww[0]
    assert (support_rows(rec[0])==7).all()
    return dict(supports=scores[0].tolist(),witness_IDs=[0,1,3],
                packed_endpoint=int(t[0]),packed_word=int(w[0]),
                decoded_upper=recovered.tolist(),tied_all_equal=True)

def ordinary(reader,keys,pivots,iv,ph):
    """Use cached cap values and purchased exact integer dots only."""
    m=keys.pool
    upper=np.empty((len(pivots),m),dtype=np.float64)
    for (start,size),bound in reader.bounds.items():
        upper[:,start:start+size]=bound[:,None]
    for block,rows in reader.witness_caps.items():
        span=slice(block*16,block*16+16)
        upper[:,span]=np.minimum(upper[:,span],rows)
    for line,rows in reader.fine_lines.items():
        span=slice(line*4,line*4+4)
        upper[:,span]=np.minimum(upper[:,span],rows)
    ids=np.array(sorted(keys.dots),dtype=np.int64)
    unopened=np.ones(m,dtype=bool)
    unopened[ids[ids<m]]=False
    assert len(ids)+int(unopened.sum())==m+len(keys.tail)
    h=np.arange(len(pivots))
    exact=np.asarray([keys.dots[i] for i in ids],dtype=object).T
    pivot_ids=np.searchsorted(ids,pivots)
    assert np.array_equal(ids[pivot_ids],pivots)
    pl=np.array([keys.lower[i][h] for h,i in enumerate(pivots)])
    known=iv.exp_bounds(*iv.shifted_dot_bounds(exact,exact[h,pivot_ids],128))[0]
    lower=iv.positive_sum_bounds(known)[0]
    upper_mass=iv.positive_sum_bounds(ph.wire.upper_weights(upper[:,unopened],pl))[1] if unopened.any() else np.zeros(len(lower))
    frac=np.minimum(1.,iv.up(upper_mass/iv.down(upper_mass+lower)))
    return dict(ordinary_upper=frac.tolist(),upper_missing=upper_mass.tolist(),lower_bought=lower.tolist(),
                unopened_keys=int(unopened.sum()),extra_persistent_bytes=0)
