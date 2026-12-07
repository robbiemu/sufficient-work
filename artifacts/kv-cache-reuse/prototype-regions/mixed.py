"""Development and frozen transfer replay for sparse, value-homogeneous regions."""
import argparse
import gzip
import json
import math
from pathlib import Path
import sys

import numpy as np

import packed
import replay as rg


class Grid:
    def __init__(self, lo, hi, levels):
        self.levels=levels
        minimum=lo.min(0)
        origin=rg.lower32(minimum)
        extent=hi.max(0)-origin.astype(float)
        step=np.exp2(np.ceil(np.log2(np.maximum(extent,np.finfo("f4").tiny)/levels))).astype("<f4")
        self.params=np.stack((origin,step))
        origin,step=self.params.astype(float)
        # The input is an outward enclosure of a point. The codes use bins
        # closed at both ends. An exact boundary may choose the adjacent bin.
        mid=lo*.5+hi*.5
        self.code=np.clip(np.floor((mid-origin)/step),0,levels-1).astype("u1")
        low,high=self.decode(self.code)
        # Preserve rounded pair sums/differences at grid boundaries with a
        # global, serialized per-coordinate pad, always charged at query.
        assert np.all(low<=lo) and np.all(high>=hi)

    def decode(self,codes):
        origin,step=self.params.astype(float)
        pad=rg.ci.up(np.maximum(1.,np.abs(origin)+self.levels*step)*2.**-40)
        return (rg.ci.down(rg.ci.down(origin+codes.astype(float)*step)-pad),
                rg.ci.up(rg.ci.up(origin+(codes.astype(float)+1)*step)+pad))

    def bill(self):
        return rg.align(self.params.nbytes)


class Keys:
    def __init__(self, all_words, eligible):
        self.eligible=eligible.copy()
        self.bulk=packed.Packed(all_words[~eligible])
        self.raw=all_words[eligible].tobytes()
        self.lookup=np.empty(len(eligible),"i4")
        self.lookup[eligible]=np.arange(eligible.sum())
        self.lookup[~eligible]=np.arange((~eligible).sum())
        self.bulk_cache=None

    def load(self):
        self.bulk_cache=self.bulk.decode()

    def take_rows(self, ids):
        assert self.bulk_cache is not None
        yes=self.eligible[ids]
        replacements=np.empty((len(ids),rg.D),dtype="<u2")
        raw=np.frombuffer(self.raw,"<u2").reshape(-1,rg.D)
        replacements[yes]=raw[self.lookup[ids[yes]]]
        replacements[~yes]=self.bulk_cache[self.lookup[ids[~yes]]]
        return replacements

    def raw_count(self, touched):
        return sum(bool(self.eligible[i]) for i in touched)


class Mixed:
    def __init__(self, prior, keys_native, key_words, vpacket, pairs, group, span, pair_groups):
        for name in ("kind","starts","counts","representatives","postings","pool","classes",
                     "regions","order_for_audit","radius","energy","directory_bytes"):
            setattr(self,name,getattr(prior,name))
        counts=np.bincount(self.representatives,weights=self.counts,minlength=self.classes).astype(int)
        self.single=counts[self.representatives]==1
        self.pair=np.zeros(self.regions,dtype=bool)
        if pairs and group in pair_groups:
            possible=np.flatnonzero(counts[self.representatives]==2)
            spans=self.postings[self.starts[possible]+1].astype(int)-self.postings[self.starts[possible]].astype(int)
            self.pair[possible[spans<=span]]=True
        eligible=np.zeros(self.classes,dtype=bool)
        eligible[self.representatives[self.single|self.pair]]=True
        self.ksource=Keys(key_words,eligible)
        self.vpacket=vpacket
        self.eligibility_bytes=rg.align((self.regions+7)//8) if pairs and group in pair_groups else 0
        first=self.starts[self.single]
        S=rg.decode(keys_native[self.postings[first]])
        self.singleton_grid=Grid(S,S,256)
        self.single_packet=packed.Packed(self.singleton_grid.code)
        self.pair_grids=[]
        self.pair_packet=None
        if self.pair.any():
            a=self.starts[self.pair]
            ka=rg.decode(keys_native[self.postings[a]])
            kb=rg.decode(keys_native[self.postings[a+1]])
            for combined in (ka+kb,ka-kb):
                # Half of the outward endpoints encloses the true midpoint
                # or half-difference of the two exactly represented inputs.
                l=rg.ci.down(.5*rg.ci.down(combined))
                u=rg.ci.up(.5*rg.ci.up(combined))
                self.pair_grids.append(Grid(l,u,16))
            c,d=self.pair_grids
            self.pair_packet=packed.Packed((c.code | (d.code<<4)))
        self.shared_metadata_bytes=self.directory_bytes

    def synopsis(self):
        return self.single_packet.bill()+(self.pair_packet.bill() if self.pair_packet else 0)

    def grids(self):
        return self.singleton_grid.bill()+sum(g.bill() for g in self.pair_grids)

    def regional_mass(self,q,shift):
        ci=rg.ci
        lo=np.zeros((len(q),self.regions))
        hi=np.full_like(lo,np.inf)
        a,b=self.singleton_grid.decode(self.single_packet.decode())
        left,right=ci.box_scores(q,a,b)
        lo[:,self.single],hi[:,self.single]=ci.exp_bounds(ci.down(left[0]-shift[:,None]),ci.up(right[1]-shift[:,None]))
        if self.pair_packet is not None:
            data=self.pair_packet.decode()
            c,d=self.pair_grids
            cmin,cmax=ci.box_scores(q,*c.decode(data&15))
            dmin,dmax=ci.box_scores(q,*d.decode(data>>4))
            cl,ch=ci.down(cmin[0]-shift[:,None]),ci.up(cmax[1]-shift[:,None])
            # 2 exp(c) cosh(d) is nondecreasing in |d|. Evaluate it as
            # exp(c+d)+exp(c-d), which also avoids an intermediate cosh.
            small=np.maximum(0.,np.maximum(dmin[0],-dmax[1]))
            large=np.maximum(np.abs(dmin[0]),np.abs(dmax[1]))
            z1lo,z1hi=ci.exp_bounds(ci.down(cl+small),ci.up(ch+large))
            z2lo,z2hi=ci.exp_bounds(ci.down(cl-small),ci.up(ch-large))
            lo[:,self.pair]=np.maximum(0.,ci.down(z1lo+z2lo))
            hi[:,self.pair]=ci.up(z1hi+z2hi)
        return lo,hi

    def price(self,refine,n):
        return dict(header=rg.LINE,region_directory=self.directory_bytes,
            value_fields=0,grid=self.grids(),codes=self.synopsis(),eligibility=self.eligibility_bytes,
            all_value_prototypes=self.vpacket.bill(),bulk_key_prototypes=self.ksource.bulk.bill(),
            refined_key_prototypes=256*self.ksource.raw_count(refine.used_classes),
            position_lines=refine.posting_charge(),exact_tail=512*(n-self.pool),fallback=0)

    def fields(self):
        out=dict(singletons=int(self.single.sum()),near_pairs=int(self.pair.sum()),grid=self.grids(),
          code_bytes=self.synopsis(),directory_bytes=self.directory_bytes,flags_bytes=self.eligibility_bytes,
          position_storage=rg.align(2*self.pool),bulk_keys=self.ksource.bulk.bill(),
          fallback_eligible_keys=len(self.ksource.raw),all_values=self.vpacket.bill(),
          singleton_packet_sha256=self.single_packet.fingerprint(),bulk_key_sha256=self.ksource.bulk.fingerprint(),
          eligible_key_sha256=rg.hashlib.sha256(self.ksource.raw).hexdigest(),value_sha256=self.vpacket.fingerprint())
        out["pair_packet_sha256"]=self.pair_packet.fingerprint() if self.pair_packet else None
        out["flag_sha256"]=rg.digest(np.packbits(self.pair,bitorder="little"))
        return out


def run(args):
    base=args.repo.resolve()
    sys.path[:0]=[str(base/"scripts"),str(base/"artifacts/kv-cache-reuse/layer0")]
    import kv_cert_intervals as ci
    import physical
    from replay_kv_decoder_certificates import rounded_residual
    rg.ci=ci;rg.physical=physical;rg.rounded_residual=rounded_residual
    manifest=json.loads(args.manifest.read_bytes())
    paid=json.loads(args.baseline.read_bytes())
    assert paid["manifest_sha256"]==rg.sha(args.manifest)
    report=dict(source_sha256=rg.sha(__file__),replay_sha256=rg.sha(rg.__file__),packed_sha256=rg.sha(packed.__file__),
        manifest_sha256=rg.sha(args.manifest),baseline_sha256=rg.sha(args.baseline),numpy=np.__version__,
        python=sys.version.split()[0],zlib=packed.zlib.ZLIB_RUNTIME_VERSION,
        pair_span=args.pair_span,pair_groups=args.pair_groups,
        interval_sha256=rg.sha(ci.__file__),rotation_sha256=rg.sha(physical.__file__),
        residual_sha256=rg.sha(rounded_residual.__code__.co_filename),histories=[])
    for row in manifest["prompts"]:
        if args.prompt and row["id"] not in args.prompt:continue
        p=row["id"]
        m,ids,bank,tail,qw,kw,vw,hashes=rg.load_inputs(base,row,args.captures,args.stores)
        baseline={e["offset"]:e for e in paid["traces"][p]["calls"]}
        qids=(args.offset or manifest["primary_offsets"])
        packed_ids=packed.Packed(ids[:,None])
        packed_keys=[packed.Packed(bank[:,0,g]) for g in range(2)]
        packed_values=[packed.Packed(bank[:,1,g]) for g in range(2)]
        both_key=sum(p.bill() for p in packed_keys)
        both_value=sum(p.bill() for p in packed_values)
        fields={};out={}
        for group in range(2):
            kg=rg.decode(kw[:,group]);vg=rg.decode(vw[:,group])
            prior=rg.Layout("prototype",ids,kw[:m,group],bank[:,1,group],rg.D)
            methods={name:Mixed(prior,kw[:m,group],bank[:,0,group],packed_values[group],multi,group,args.pair_span,args.pair_groups)
                     for name,multi in (("singletons",False),("near_pairs",True))}
            fields[str(group)]={k:v.fields() for k,v in methods.items()}
            for off in qids:
                n=row["query_positions"][off]+1
                q=rg.decode(qw[off,group*rg.H:(group+1)*rg.H])
                truth,rms,prob=rg.truth(q,kg[:n],vg[:n])
                for name,ly in methods.items():
                    ly.ksource.load()
                    vp=rg.decode(ly.vpacket.decode())
                    rec,x,closed,lines=rg.run_reader(name,ly,q,rg.decode(tail[:n-m,0,group]),
                                      rg.decode(tail[:n-m,1,group]),ly.ksource,vp,group,None,baseline[off],batch=8)
                    if name=="singletons": assert not np.any(closed & (ly.counts>1))
                    assert np.all(~closed | ly.single | ly.pair)
                    err=np.linalg.norm(x-truth,axis=1)/rms
                    assert (err<=np.asarray(rec["bound"])+1e-13).all()
                    rec["observed_later"]=err.tolist()
                    mask=np.zeros(m,dtype=bool)
                    mask[ly.order_for_audit]=np.repeat(closed,ly.counts)
                    rec["ordinary_unread_mass"]=prob[:,:m][:,mask].sum(1).tolist()
                    mask[ly.order_for_audit]=np.repeat(closed & ly.pair,ly.counts)
                    rec["ordinary_unread_pair_mass"]=prob[:,:m][:,mask].sum(1).tolist()
                    rec["line_ids"]=sorted(lines)
                    out[off,name,group]=rec
            print(p,group,flush=True)
        calls=[]
        for off in qids:
            c=baseline[off];n=c["n"]
            full=128+packed_ids.bill()+both_key+both_value+1024*(n-m)
            rec=dict(offset=off,n=n,dense_bf16_bytes=c["dense_bf16_bytes"],cold_joint_bytes=c["cold_joint_exact_bytes"],
                     complete_compressed_bytes=full,complete_ids=packed_ids.bill(),complete_keys=both_key,
                     complete_values=both_value,tail=1024*(n-m),methods={})
            for name in ("singletons","near_pairs"):
                arms=[out[off,name,i] for i in range(2)]
                bill=rg.combine(arms)
                lines=len(set(arms[0]["line_ids"])|set(arms[1]["line_ids"]))
                for z in arms:del z["line_ids"]
                rec["methods"][name]=dict(layer_bytes=bill,headroom_vs_complete=full-bill,
                  shared_position_lines=lines,groups=arms)
            calls.append(rec)
        report["histories"].append(dict(id=p,context=row.get("nominal_context",manifest.get("nominal_context")),workload=row["workload"],
          pool=m,classes=len(bank),npz_sha256=row["layer_file_sha256"]["layer_00.npz"],
          store_sha256=hashes,operand_sha256=row["operand_sha256_le_u16"]["0"],layouts=fields,
          complete_streams=dict(ids=packed_ids.fingerprint(),keys=[x.fingerprint() for x in packed_keys],
                                values=[x.fingerprint() for x in packed_values]),calls=calls))
        rg.write(args.output,report)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("repo","captures","stores","manifest","baseline","output"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--prompt",nargs="+")
    parser.add_argument("--offset",nargs="+",type=int)
    parser.add_argument("--pair-span",type=int,default=128)
    parser.add_argument("--pair-groups",nargs="+",type=int,default=[1])
    run(parser.parse_args())

