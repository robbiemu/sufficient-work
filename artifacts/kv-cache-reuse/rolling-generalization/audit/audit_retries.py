"""Check complete and split fallback traffic, successful exact-score recovery and terminal rejection."""
import argparse
from decimal import Decimal, localcontext
from hashlib import sha256
import json
from pathlib import Path
import sys

from audit_native import ActualComplete, setup, words
import numpy as np


class ActualSplit(ActualComplete):
    def __init__(self, keys, tape, tailk, tailv):
        self.keys,self.tape,self.pool = keys,tape,tape.pool
        self.tailk,self.tailv = tailk,tailv
        self.vdir = len(tape.directory())

    def begin(self):
        import check_mass_formats as fmt
        self.reader = fmt.DeflateReader(self.keys)
        self.tail_read,self.key_dir_extra,self.value_read = 0,0,self.vdir
        self.before_retry = None

    def value(self, i, j):
        from rolling_replay import decode
        if i >= self.pool:
            a = self.tailv[i-self.pool:j-self.pool]
            self.value_read += a.nbytes
            return decode(a)
        t = i//128
        self.value_read += self.tape.prefix_bytes(t)+self.tape.suffix_bytes(t)
        return self.tape.decode(t,False)


def run(repo,work):
    setup(repo,work)
    sys.path.insert(0,str(repo/'artifacts/kv-cache-reuse/rolling-generalization'))
    import replay
    import coded_value_stream as stream
    import check_mass_formats as fmt
    from split_values import SplitValues
    from growing_wire import Values
    from rolling_replay import decode
    replay.modules(repo,work)
    result={}
    for name in ('all-zero','large-common-score','terminal'):
        q=np.zeros((2,128)); k=np.zeros((192,128)); v=np.zeros_like(k)
        if name=='terminal':
            q[:,0],k[0,0] = 8,-128
            v[:,0],v[0,0] = 1,2**35
        elif name=='large-common-score':
            q[:,0],k[:,0],q[:,1],k[0,1],v[0,0] = 2**60,2**60,1,128,1
        qw,kw,vw = map(words,(q,k,v))
        with np.errstate(all='ignore'):
            rows,_ = replay.group_trial(qw[None],kw,vw,np.asarray([191]),[0],list(replay.ARMS),0)
        records=rows[0]['arms']
        keys=fmt.DeflateCache(); keys.append(kw[:128])
        old=Values(.049); old.append(vw[:128])
        tape=SplitValues(.049,compress=True); tape.append(vw[:128])
        observed={}
        for mode,physical,arms in [('split',ActualSplit(keys,tape,kw[128:],vw[128:]),replay.ARMS),
                                   ('complete',ActualComplete(keys,old,kw[128:],vw[128:]),['complete'])]:
            with np.errstate(all='ignore'):
                try:
                    out,upper,exact,_ = stream.decision(decode(qw),physical,192,.049)
                    reason=None
                except ArithmeticError as exc:
                    reason=str(exc); out=upper=None; exact=physical.before_retry is not None
            traffic=physical.traffic()
            before=physical.before_retry if exact else traffic
            extra=[a-b for a,b in zip(traffic,before)]
            for arm in arms:
                a=records[arm]
                assert a['terminal_uncertified']==reason
                assert a['exact_score_retry']==exact
                assert a['fallback']==(mode=='split' or exact)
                assert a['bill']['fallback_read']==(sum(traffic) if mode=='split' else sum(extra))
                if mode=='complete':
                    assert [a['bill']['key_read'],a['bill']['value_read']]==list(before)
                if name=='terminal':
                    assert reason=='excess pressure' and exact
                    assert 'output_sha256' not in a and 'bound' not in a
                else:
                    assert reason is None and exact==(name=='large-common-score')
                    assert sha256(out.astype('<f8').tobytes()).hexdigest()==a['output_sha256']
                    assert np.all(np.isfinite(upper) & (upper<=.05))
                    if name=='all-zero':assert np.all(out==0.) and np.all(upper==0.)
                    if name=='large-common-score':
                        with localcontext() as ctx:
                            ctx.prec=70
                            mass=(Decimal(128).sqrt()).exp()
                            weight=mass/(mass+191)
                            error=abs(Decimal.from_float(float(out[0,0]))-weight)/weight.sqrt()
                        assert np.all(out[:,1:]==0.) and float(error)<=min(upper)
            observed[mode]=dict(total_key_value_B=list(traffic), first_key_value_B=list(before),
                                exact_retry_key_value_B=extra, exact_score_retry=exact,
                                terminal_uncertified=reason, checked_arms=list(arms),
                                emitted_sha256=records[arms[0]].get('output_sha256'))
            if name=='large-common-score':
                observed[mode].update(decimal_dense_weight=float(weight),decimal_observed=float(error))
        result[name]=observed
    return result


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ('repo','work','output'):ap.add_argument(key,type=Path)
    a=ap.parse_args()
    dest=a.output.resolve()
    dest.write_text(json.dumps(run(a.repo.resolve(),a.work.resolve()),sort_keys=True,indent=2,allow_nan=False)+'\n')
