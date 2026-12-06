"""Dev-only matched stop control using observed masses and visible value radii."""
import json

import numpy as np

import centered
from centered import (up,down,rounded,exact_sum,CenterReader,rounded_residual)
from metric import load

class MassOnly(CenterReader):
    """Additional radius reloads and the extra total are granted for free."""
    def __init__(self,d,mode):
        super().__init__(d,mode)
        zl,zh=rounded(d.suffix[0],down),rounded(d.suffix[1],up)
        delta=up(zh-zl)
        slack,floor=d.slack
        ne=up(up(d.vhi*up(delta+up(slack*zh)))+floor)
        err=up(ne+up(delta*d.cache.anchor_norm))
        suf=up(rounded_residual(d.suffix_num,zl,d.anchor)+err)
        self.upper=exact_sum(suf[:,None])
    def expand(self,ids):
        super().expand(ids)
        # True z is now enclosed after reading selected residuals.
        terms=up(self.data.mass[1][:,ids]*self.data.cache.max_dev[ids])
        self.upper+=exact_sum(terms)
    def eta(self):
        d=self.data
        closed=up(rounded(self.remaining[1],up)*d.cache.center_cap)
        z=rounded(self.remaining[0]+self.opened[0],down)
        val=up(up(up(rounded(self.upper,up)+closed)/z)/d.vhi)
        return np.minimum(d.eta_cap,val)

def run():
    centered.CenterReader=MassOnly
    for ident,d,_ in load('full'):
        centered.compact(d); centered.prepare(d)
        rec=centered.run(d,'fixed',4)
        print(json.dumps(dict(**ident,mode=rec),allow_nan=False),flush=True)

if __name__=='__main__':
    run()
