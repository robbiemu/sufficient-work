"""Observed and forecast signed mass pressure on the midpoint certificate."""
from hashlib import sha256
import numpy as np
import centered
import compact
import extension
import midpoint
from directed import rounded, aligned
PREFIX=('drift-proxy','drift-center25','drift-sqrt','drift-dilute','drift-first','drift-center125')
FEEDBACK=('drift-both','drift-norm','drift-mass','drift-sqrt-open','drift-dilute-open')
STATIC=(*extension.STATIC,*PREFIX)
ADAPT=('observed','observed+','mass',*FEEDBACK)
METHODS=(*extension.METHODS,*PREFIX,*FEEDBACK)

class DriftReader(midpoint.MidReader):
    def initial(self):
        if self.mode=='drift-first':
            d=self.data
            return self.priority(d.proxy+.045*(1+d.gain_share),d.T,False)
        return super().initial()

    def refresh(self):
        if not self.mode.startswith('drift-'):
            return super().refresh()
        mode,d=self.mode,self.data
        ids=np.flatnonzero(self.closed)
        prior=d.gain_share
        used=rounded(d.initial[2]-self.remaining[2])
        used_center=rounded(d.initial[1]-self.remaining[1])
        suffix=rounded(d.suffix[0])
        gain,eta,T=prior,d.proxy,d.T
        if mode in FEEDBACK:
            O=rounded(self.opened[0])
            confirmed=rounded(self.opened[0]-d.suffix[0])
            actual=np.divide(confirmed-used_center,used,out=prior.copy(),where=used>0)
            if mode!='drift-norm':
                gain=np.clip(actual,-1.,1.)
                T=np.maximum(O,self.z+gain*self.m)
            if mode!='drift-mass':
                eta=np.linalg.norm(self.num/O[:,None]-d.anchor,axis=-1)/d.vhi
        else:
            O=suffix+np.maximum(0.,used_center+prior*used)
            if mode=='drift-center25':eta=np.hypot(d.proxy,.25)
            if mode=='drift-center125':eta=np.hypot(d.proxy,.125)
        if mode in ('drift-dilute','drift-dilute-open'):
            eta=eta*np.minimum(1.,O/T)
        coeff=eta+.045*(1.+gain)
        cost=(d.b[:,ids]+coeff[:,None]*d.coeff[2][:,ids])/T[:,None]
        weight=(self.d+self.m*coeff)/T
        if mode in ('drift-sqrt','drift-sqrt-open'):
            weight=np.sqrt(weight)
        priority=(cost*weight[:,None]).max(0)
        self.ledger['coeff_read']+=36*len(ids)
        self.ledger['sort']+=d.p+16*len(ids)
        self.rankings+=1
        return ids[np.argsort(-priority,kind='stable')]

    def report(self,*candidate):
        ans=super().report(*candidate)
        # Charge retention of signed forecast inputs if needed after expansion.
        if self.mode.startswith('drift-') and self.mode!='drift-first':
            state=3*6*272
            ans['totals']+=state;ans['state']+=state;ans['spill_each_batch']+=2*state*self.batches
        return ans
