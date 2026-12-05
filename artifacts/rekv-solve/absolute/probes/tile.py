"""Probe low key words before choosing exact value actions within a tile."""
from keys import *
from centered import rounded_residual
from hashlib import sha256

class Partial(midpoint.MidReader):
    def __init__(self,d):
        super().__init__(d,'fixed')
        self.kmask=np.zeros(d.p,bool)
        self.klo=np.zeros(6,object)
        self.khi=np.zeros(6,object)
        self.kb=np.zeros(6,object)
        self.ledger=dict(scan=d.scan,rank=53*d.p,full=0,probe=0,
            probe_rank=0,upgrade=0,candidate=0)
        self.reread=self.spill=self.tiles=self.probed=self.upgraded=self.max_tile=0

    def eta(self):
        d=self.data
        ol,oh=rounded(self.opened[0],down),rounded(self.opened[1],up)
        gap=up(oh-ol)
        slack,floor=d.slack
        num_error=up(up(d.vhi*up(gap+up(slack*oh)))+floor)
        observed=rounded_residual(self.num,ol,d.anchor)
        err=up(num_error+up(gap*d.cache.anchor_norm))
        closed=up(rounded(self.remaining[1]+self.khi,up)*d.cache.center_cap)
        z=rounded(self.remaining[1]+self.klo+self.opened[0],down)
        v=up(up(up(up(observed+err)+closed)/z)/d.vhi)
        return np.minimum(d.eta_cap,v)

    def bounds(self):
        low,p,delta=self.remaining
        denominator=low+self.klo+self.opened[0]
        left=up(np.array((self.remaining_d+self.kb)/denominator,dtype=float))
        right=up(np.array(delta/denominator,dtype=float))
        risk=up(left+up(self.eta()*right))
        return rounded(self.opened[0]+self.klo+p,down),rounded(self.opened[1]+self.khi+p,up),risk

    def base(self,ids):
        assert self.closed[ids].all()
        self.closed[ids]=False
        self.remaining-=exact_sum(self.data.coeff[:,:,ids])
        self.remaining_d-=exact_sum(self.data.b[:,ids])

    def K(self,ids):
        d=self.data
        self.base(ids)
        self.kmask[ids]=True
        l,h=exact_sum(d.kmass[:,:,ids])
        self.klo+=l
        self.khi+=h
        self.kb+=exact_sum(d.assoc[:,ids])
        self.ledger['probe']+=int(np.sum(d.kbytes[ids]+36+5+24+60))
        self.spill+=int(np.sum(48*d.c[ids]+96))
        self.probed+=len(ids)
        self.max_tile=max(self.max_tile,len(ids))
        self.tiles+=1
        self.batches+=1

    def V(self,ids,partial):
        d=self.data
        if partial:
            assert self.kmask[ids].all()
            self.kmask[ids]=False
            l,h=exact_sum(d.kmass[:,:,ids])
            self.klo-=l
            self.khi-=h
            self.kb-=exact_sum(d.assoc[:,ids])
            self.ledger['upgrade']+=int(np.sum(60+5+d.vbytes[ids]))
            self.reread+=int(d.kbytes[ids].sum())
            self.spill+=int(np.sum(48*d.c[ids]+96))
            self.upgraded+=len(ids)
        else:
            self.base(ids)
            self.ledger['full']+=int(np.sum(d.kbytes[ids]+d.vbytes[ids]+36+5))
        self.opened+=exact_sum(d.mass[:,:,ids])
        self.num+=d.nums[ids].sum(0)
        self.batches+=1

    def result(self):
        d=self.data
        zl,zh,risk=self.bounds()
        if not np.all(risk<=down(.045)):return
        ids=np.flatnonzero(self.closed|self.kmask)
        partial=int(self.kmask.sum())
        self.candidates+=1
        self.ledger['candidate']+=int(d.p+544*len(ids)+24*partial)
        a=(d.coeff[1][:,ids]).copy()
        # Only insert mass fields of probed pages.
        mask=self.kmask[ids]
        a[:,mask]=d.kmass[0][:,ids[mask]]
        nominal=rounded(self.opened[0]+self.remaining[1]+self.klo)
        num=self.num+a@d.cache.vcenter[ids]
        mean_error=positive_sum_bounds(up(a*d.cache.verr[ids]))[1]
        cap=up(d.vhi+d.cache.verr[ids].max(initial=0.))
        b=bound_retained(num,nominal,zl,zh,cap,*d.slack)
        y=round_bf16(b.output)
        reserve=up(up(up(b.residual_upper+mean_error)/zl)+distance_upper(b.output,y))
        bound=up(up(up(risk*d.vhi)+reserve)/d.vlo)
        actual=np.linalg.norm(y-d.dense,axis=1)/d.vlo
        assert np.all(actual<=bound)
        if d.reference is not None:
            audit=reference_error_bounds(y,d.reference)[1]
            assert np.all(audit<=bound)
        if np.any(bound>down(.05)):return
        B=sum(self.ledger.values())
        return dict(ledger=self.ledger,B=B,reread=B+self.reread,spill=B+self.spill,
            k=self.probed,v=self.upgraded,full=int(d.p-len(ids)),steps=self.batches,
            tiles=self.tiles,capacity=self.max_tile,candidates=self.candidates,
            max_bound=float(bound.max()),max_actual=float(actual.max()),
            output=sha256(y.astype('<f4').tobytes()).hexdigest(),
            mask=np.packbits(self.closed).tobytes().hex(),keymask=np.packbits(self.kmask).tobytes().hex())

    def rank_v(self,ids,mode):
        if mode=='same':return ids
        d=self.data
        pred={'high':d.high_a,'prior':d.fore_a,'actual':d.assoc,'feedback':d.assoc}
        m=mode.removesuffix('-max')
        a=pred[m][:,ids]
        # Charge local index routing and 12B associations per probe.
        self.ledger['probe_rank']+=len(ids)*(29+(128 if m=='prior' else 0))
        T=d.T
        if mode.endswith('-max'):
            pressure=np.ones(6)
        elif m=='feedback':
            pressure=self.bounds()[2]
            T=rounded(self.remaining[0]+self.klo+self.opened[0])
        else:
            # All previous tiles are fully open. The remaining set is fixed.
            pressure=(rounded(self.remaining_d)+d.proxy*self.m+a.sum(-1))/T
        score=np.max((pressure/T)[:,None]*a,axis=0)/(d.vbytes[ids]-503)
        return ids[np.argsort(-score,kind='stable')]

def run(d,plan):
    mode,N,G,start=plan.split('/')
    tile,grain=int(N),int(G)
    state=Partial(d)
    order=midpoint.MidReader(d,'fixed').initial()
    out=state.result()
    if out:return out
    # 'start' is a header-only rule deciding which tiles to probe.
    for j in range(0,len(order),tile):
        ids=order[j:j+tile]
        keyfirst=mode!='full'
        if keyfirst and start!='all':
            # Residual pressure after this tile as if it opened full KV.
            left=rounded(state.remaining_d-exact_sum(d.b[:,ids]))
            delta=rounded(state.remaining[2]-exact_sum(d.coeff[2][:,ids]))
            press=np.max((left+d.proxy*delta)/d.T)
            keyfirst=press<=.045*float(start)
        if keyfirst:
            state.K(ids)
            out=state.result()
            if out:return out
            rank=state.rank_v(ids,mode)
        else:
            rank=ids
        step=grain if keyfirst or mode=='full' else len(ids)
        for k in range(0,len(ids),step):
            state.V(rank[k:k+step],keyfirst)
            out=state.result()
            if out:return out
    raise ArithmeticError('fallback needed')

EARLY=['full/32/32/all','full/32/4/all','same/32/32/all','same/32/4/all']
EARLY += [f'{mode}/{tile}/4/1' for tile in (16,32,64) for mode in ('same','high','actual','feedback')]

def main(args):
    plans=args.plans or EARLY
    for ident,d in inputs(args):
        setup(d)
        ref=dict(plain=compact.plain_cost(d),packed=d.packed,
            methods={m:centered.run(d,m,4,drift.DriftReader) for m in ('fixed','drift-center25')})
        extension.add_values(ref,d)
        assert d.densebytes==ref['plain_kv']
        ans={q:run(d,q) for q in plans}
        print(json.dumps(dict(**ident,P=d.p,dense=d.densebytes,audit=d.reference is not None,
            ref={m:r['kv_bytes'] for m,r in ref['methods'].items()},plans=ans),allow_nan=False),flush=True)

if __name__=='__main__':main(args())
