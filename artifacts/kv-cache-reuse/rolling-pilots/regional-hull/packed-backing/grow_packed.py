"""Replay the same packed native reader and append history under a scaled grid."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import random
import sys

import numpy as np

import paid_hull as hull
from packed_backing import Backing, encode_bank
from replay_backing import publication


class Access:
    def __init__(self, writer, q):
        self.sunk={}
        self.reason=None
        try:
            self.reader=hull.Reader(writer,q,0,"conditional",self.sunk)
            self.roots=self.reader.frontier_keys
            self.upper_touched=self.reader.coarse_sets
            self.blocks=self.reader.fine_indices
        except hull.ph.ReaderDomainError as exc:
            self.reader=None
            self.reason=str(exc)

    def price(self):
        return self.sunk if self.reader is None else self.reader.ledger()

    def get(self,node):
        return self.reader.get(node)

    def unseen_frontier(self):
        return len(self.roots)-len({self.reader.owner(16*i) for i in self.blocks})


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","cfg","prior_growth","out"):
        ap.add_argument(name,type=Path)
    ap.add_argument("--sizes",nargs="+",type=int,default=[4096,16384,32768,65536])
    a=ap.parse_args()
    assert __debug__
    sys.path.insert(0,str(a.prior_growth))
    from paid_exact_growth import audit,grow,words
    from hull_hybrid import pack_ball

    hull.configure(a.repo,a.cfg)
    q,k,v,center,books,basis,widths=words(hull,a.sizes[-1])
    # The 16-valued sink fits the int16 conditional supports.
    k[0,:8]=0x4180
    training=np.tile(np.arange(256,dtype="<u2")<<7,64).reshape(128,128)
    store=Backing(encode_bank(training))
    index=hull.Writer(books,hull.ph.Records(basis,widths),(0,1))
    results=[]
    radius=0.
    for m in a.sizes:
        assert m>index.raw_m and m&(m-1)==0
        n=m+64
        old=index.raw_m
        radius=max(radius,float(hull.iv.distance_upper(hull.p.prior.decode(v[old:m]),center[None]).max()))
        tail=float(hull.iv.distance_upper(hull.p.prior.decode(v[m:n]),center[None]).max())
        published=publication(index,store,k,v,m)
        assert "disabled" not in published
        ball=pack_ball(hull.p,center,max(radius,tail))
        scale=(m.bit_length()-1)//2
        budget=(1<<18)+1024*math.isqrt(math.isqrt(m**3))
        row,info=grow(hull,Access(index,q),q,k[:n],v[:n],m,n,scale,ball,budget,random.Random(9621451+17*m),store)
        assert row["fallback"] is None and row["pivot"]==[0]*4
        audit(hull,q,k[:n],v[:n],info,row)
        row.update(sealed_growth=m-old,grid_scale=scale,word_ball_write_B=len(ball),sealed_value_radius=radius,
                   suffix_value_radius=tail,sparse_budget_B=budget,publication=published)
        if not results:
            failed,_=grow(hull,Access(index,q),q,k[:n],v[:n],m,n,scale,ball,180000,random.Random(1234),store)
            assert failed["fallback"]=="paid sparse budget exhausted"
            assert sum(failed["dense_K_ledger"].values())==store.resident_bytes()+64*256
            assert max(failed["output_word_bound"])<=.05
            row["scaled_grid_dense_regression"]=failed
        results.append(row)
        print(m,row["paid_K_B"],row["paid_V_B"],row["fine_codes"],row["unopened_frontier"],row["hit_counts"],flush=True)
    body=dict(results=results,scope="One native BF16 reader and append history on a public length-scaled grid.",
              source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
              reader_sha256=sha256(Path(hull.__file__).read_bytes()).hexdigest())
    a.out.write_text(json.dumps(body,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()
