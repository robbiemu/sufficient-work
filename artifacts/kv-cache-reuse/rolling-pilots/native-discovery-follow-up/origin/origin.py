"""Positive-weight sampler on a score origin funded by row zero and the suffix."""
from unittest.mock import patch

import numpy as np


def signed_dot_bounds(iv, raw, reference, width):
    """Enclose either sign of an exact BF16 integer-dot difference."""
    difference = raw - reference[:,None]
    delta = np.ldexp(difference.astype(np.float64), -266)
    inverse_lo, inverse_hi = iv._inverse_sqrt_bounds(width)
    left, right = iv.down(delta), iv.up(delta)
    low = iv.down(left*np.where(left>=0.,inverse_lo,inverse_hi))
    high = iv.up(right*np.where(right>=0.,inverse_hi,inverse_lo))
    return np.where(difference==0,0.,low), np.where(difference==0,0.,high)


class ScoreOrigin:
    def __init__(self, reader):
        self.reader = reader
        self.iv = reader.iv

    def buy(self, roots, caps, keys):
        # This is an origin for scale, selected before any row marks.
        keys.read([0])
        winners = [int(max(keys.dots,key=lambda i:(keys.dots[i][h],-i))) for h in range(len(keys.q))]
        chosen = list(enumerate(winners))
        exact = np.array([keys.dots[i][h] for h,i in chosen],dtype=object)
        low = np.array([keys.lower[i][h] for h,i in chosen])
        nominal = np.array([keys.nominal[i][h] for h,i in chosen])
        return winners, exact, low, nominal

    def paid_weights(self, keys, addresses, reference):
        dots = np.asarray([keys.dots[i] for i in addresses],dtype=object).T
        lower,upper = self.iv.exp_bounds(*signed_dot_bounds(self.iv,dots,reference,self.reader.D))
        if not np.isfinite(upper).all():
            raise self.reader.SparseUnavailable("signed weight interval is outside the finite sparse domain")
        return lower,upper

    def region_weights(self, caps, reference_lo):
        # An upper endpoint of +infinity schedules the node at level zero.
        shifted = self.iv.up(caps - reference_lo[:,None])
        return self.iv._exp_one(shifted,True)

    def serve(self, panel, writer, store, q, k, v, off, m, n):
        walker = self.reader.walker
        with patch.object(walker,"pivot",self.buy), patch.object(walker,"exact_weights",self.paid_weights), \
             patch.object(self.reader.p.wire,"upper_weights",self.region_weights):
            result, state=panel.run_paid(self.reader,writer,store,q,k,v,off,m,n)
        result["score_origin_kind"]="first sealed row plus exact suffix"
        if "pivot" in result:
            result["score_origin_rows"]=result.pop("pivot")
            result["origin_reads"]=result.pop("pivot_reads")
            result["origin_pool_rows"]=result.pop("pivot_pool_rows")
        else:
            result.pop("pivot_reads",None)
        return result,state
