"""Independent real 64K finite audit of the packed hull, addresses, exact dots and marks."""
import argparse
from collections import defaultdict
from fractions import Fraction
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import struct
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def exact_hull_fuzz(model):
    # For every possible nonnegative coefficient ratio the true and packed
    # supports are piecewise linear. Check all upper-break candidates for
    # the packed lines: support_in - affine_out is convex between them.
    rng = np.random.default_rng(4082)
    examples = 1000
    compared = 0
    compressed = 0
    for case in range(examples):
        n = int(rng.integers(1, 65))
        radius = rng.integers(0, 600, size=n)
        stat = rng.integers(-500, 500, size=n)
        if case % 5 == 0:
            radius = np.arange(n) * 7
            stat = 1720 - radius**2 // 40
        packed, count = model.hull(stat, radius)
        packed = [tuple(map(int,p)) for p in packed]
        original = [(int(r),int(s)) for r,s in zip(radius, stat, strict=True)]
        slopes = {Fraction(0)}
        for i, (r1,s1) in enumerate(packed):
            for r2,s2 in packed[:i]:
                if r2 != r1 and (c := Fraction(s1-s2, r2-r1)) >= 0:
                    slopes.add(c)
        assert max(r for r, _ in packed) == max(r for r, _ in original)
        for c in slopes:
            top = lambda points: max(s * c.denominator + r * c.numerator for r,s in points)
            expected = top(original)
            got = top(packed)
            assert got >= expected
            if count <= model.TERMS:
                assert got == expected
            compared += 1
        compressed += count > model.TERMS
    return dict(inputs=examples, breakpoint_checks=compared, compressed=compressed)


def decode(words):
    return (np.asarray(words).astype("<u4") << 16).view("<f4").astype("f8")


class NativeView:
    """Only materialization through .astype counts a BF16 operand read, including sliced tails."""
    def __init__(self, data, ids, log):
        self.data, self.ids, self.log = data, ids, log

    def __len__(self):
        return len(self.ids)

    def __getitem__(self, key):
        if isinstance(key, slice):
            ids = self.ids[key]
        else:
            ids = [self.ids[int(i)] for i in key]
        return NativeView(self.data, ids, self.log)

    def astype(self, dtype):
        ids = list(self.ids)
        for i in ids:
            assert i not in self.log, ("raw row was fetched twice", i)
        self.log.update(ids)
        return self.data[ids].astype(dtype)


def checked_scores(q, keys):
    qf = np.ldexp(q, 28)
    assert np.equal(qf, np.trunc(qf)).all()
    qi = qf.astype("int64").astype(object)
    raw = []
    for a in range(0, len(keys), 1024):
        kf = np.ldexp(decode(keys[a:a+1024]), 23)
        assert np.equal(kf, np.trunc(kf)).all()
        raw.append(qi @ kf.astype("int64").astype(object).T)
    return np.concatenate(raw, axis=1)


def upper_contains(dot, cap):
    # dot has quantum 2^-51 and the common attention scaling is sqrt(128).
    d = int(dot)
    c, den = float(cap).as_integer_ratio()
    if d >= 0:
        return c >= 0 and d*d*den*den <= 128*c*c*(1 << 102)
    if c >= 0:
        return True
    return d*d*den*den >= 128*c*c*(1 << 102)


def exact_record_projection_check(model, wr, phase, words):
    # Independently rebuild S (ceiling of template dot) and R (ceiling of
    # exact sqrt), also verifying corners on actual noncompressed and
    # compressed chains. The archive may conservatively round R one extra
    # quantum at an exact integer length. Recompute using serialized M,a.
    total = 0
    comparisons = 0
    places = [0, 7, 113, len(words)//128 - 1]
    b = np.frombuffer(wr.books[phase], dtype=model.POLY)[0]
    for width in (128,256):
        requests={0 if t<0 else min(t,len(words)//width-1) for t in places}
        requests.update(r['region'] for r in wr.review_compressed if r['phase']==phase and r['width']==width)
        for j in sorted(requests):
            rec = np.frombuffer(wr.records[(width,phase)],dtype=model.REGION,count=1,offset=j*384)[0]
            ks = np.ldexp(decode(words[j*width:(j+1)*width]),23).astype("int64")
            c = np.ldexp(rec["center"].astype("f8"),23).astype("int64")
            delta = (ks-c).astype(object)
            assert Fraction(float(rec["max_delta"])) == Fraction(int(np.max(np.abs(delta))), 1<<23)
            for h in range(4):
                numer = delta @ b["a"][h].astype(object)
                mat = b["M"][h].astype("int64")
                budget = int(np.max(np.abs(delta))) * max(sum(abs(int(x)) for x in col) for col in mat.T)
                assert budget < 1 << 63
                coords = delta.astype("int64") @ mat
                raw = []
                for si, row in zip(numer, coords, strict=True):
                    # projection and residual norm on the 2^-35 dot lattice,
                    # outward to the stored 2^-8 lattice.
                    s = -((-int(si)) // (1 << 27))
                    mass = sum(int(z)**2 for z in row)
                    r = (math.isqrt(mass) + (math.isqrt(mass)**2 < mass) + (1<<27)-1) >> 27
                    raw.append((r,s))
                cnt = int(rec["count"][h])
                packed = [(int(r),int(s)) for r,s in zip(rec["r"][h,:cnt],rec["s"][h,:cnt],strict=True)]
                slopes = {Fraction(0)}
                for i,(x,y) in enumerate(packed):
                    for x2,y2 in packed[:i]:
                        if x != x2 and (v := Fraction(y-y2, x2-x)) >= 0:
                            slopes.add(v)
                assert max(r for r,s in packed) >= max(r for r,s in raw)
                for v in slopes:
                    score = lambda p: p[0]*v.numerator + p[1]*v.denominator
                    assert max(map(score,raw)) <= max(map(score,packed))
                    comparisons += 1
                total += len(raw)
    return dict(reconstructed_row_head_pairs=total, exact_breakpoint_comparisons=comparisons,
                packed_compressions=[r for r in wr.review_compressed if r['phase']==phase])


def audit(model, wr, phase, off, q, keys, value, ref, target):
    orig = np.frombuffer
    rail_lines, code_lines, bank, region_lines = set(), set(), set(), defaultdict(set)
    page_ctx = [None]
    addr = lambda obj: orig(obj, dtype="u1", count=1).__array_interface__["data"][0]
    code_addr = addr(wr.fine.codes)
    stream_ids = {id(buf): name for name,buf in wr.records.items()}
    header_ids = set()
    def buffer_reads(buffer, *args, **kwargs):
        arr = orig(buffer, *args, **kwargs)
        identity = id(buffer)
        if identity in stream_ids:
            assert arr.dtype == model.REGION
            at = arr.__array_interface__["data"][0] - addr(buffer)
            assert at%128 == 0 and arr.nbytes%128 == 0
            region_lines[stream_ids[identity]].update(range(at//128, (at+arr.nbytes)//128))
        elif buffer is wr.books[phase]:
            bank.add("coarse")
        elif buffer is wr.fine.basis_B or buffer is wr.fine.widths_B:
            bank.add("fine")
        elif isinstance(buffer, memoryview) and buffer.obj is wr.fine.codes:
            at = arr.__array_interface__["data"][0] - code_addr
            assert at%128 == 0 and arr.nbytes%128 == 0
            code_lines.update(range(at//128, (at+arr.nbytes)//128))
        elif arr.dtype == model.ph.PAGE_TYPE:
            page = page_ctx[0]
            assert page is not None and isinstance(buffer, bytes) and len(buffer) == 514
            start = page*514
            assert buffer == memoryview(wr.fine.rails)[start:start+514]
            rail_lines.update(range(start//128, (start+513)//128+1))
        return arr
    original_page = model.Reader.page
    def tracked_page(self, page):
        page_ctx[0] = page
        try:
            return original_page(self, page)
        finally:
            page_ctx[0] = None
    orig_unpack=struct.unpack_from
    def track_header(fmt, data, *args):
        if data is wr.header:
            header_ids.add(id(data))
        return orig_unpack(fmt, data, *args)
    m, n = ref["pool"],ref["visible"]
    kread, vread = set(),set()
    kvals = NativeView(keys, range(n), kread)
    vvals = NativeView(value, range(n), vread)
    seed = model.p.ref.seed_for(("smollm3","pg19",65536,17,0,n-1),0)
    vmax,= struct.unpack("<d",wr.norm)
    with patch.object(np, "frombuffer", buffer_reads), patch.object(model.Reader, "page", tracked_page), \
         patch.object(struct, "unpack_from", track_header):
        reader = model.Reader(wr,q,phase,"frontier",{})
        pivot=model.walker.pivot
        canonical=(lambda roots,caps,keys: model.canonical_pivot(pivot,roots,caps,keys)) if hasattr(model,"canonical_pivot") else pivot
        with patch.object(model.walker,"Caps",lambda *args:reader),patch.object(model.walker,"pivot",canonical):
            issuer=SimpleNamespace(glo=model.issuer.glo, ghi=model.issuer.ghi, ValueStore=model.issuer.ValueStore,
                                   TapeOracle=model.issuer.TapeOracle, mark=model.issuer.mark,
                                   emitted=model.issuer.emitted, entry_bounds=model.coarse_entry_gate)
            stages, proof = model.walker.serve(q,kvals,vvals,m,n,vmax,seed,b"",np.array([],dtype="u1"),
                                               issuer,model.PaidGate())
    assert bank == {"coarse","fine"} and len(header_ids)==1
    physical=dict(directory=128,coarse_bank=len(wr.books[phase]),
                  fine_bank=len(wr.fine.basis_B)+len(wr.fine.widths_B)+len(wr.fine.global_grid()),
                  fine_codes=len(code_lines)*128,old_rail_lines=len(rail_lines)*128,
                  frontier=sum(map(len,region_lines.values()))*128,lower_regions=0)
    assert physical == target["ledger"]
    assert len(kread)*256 == target["raw_reveal_and_suffix_B"]
    assert sum(physical.values())+len(kread)*256 == target["paid_K_B"]
    assert len(vread)*256 == target["V_B"] and all(i in kread and i in vread for i in range(m,n))
    assert set(proof[-1]) == kread
    for key in ("stops","upper_RMS","pivot","output_sha256","cap_and_mark_tests","frontier_peak"):
        assert stages[key] == target[key]
    dots = checked_scores(q,keys[:n])
    assert np.array_equal(dots.argmax(axis=1),stages["pivot"])
    frontcount=0
    finecount=0
    for (start,size), caps in reader.bounds.items():
        for h,r in enumerate(dots[:,start:start+size]):
            assert upper_contains(r.max(),caps[h])
            frontcount += len(r)
    for page, obj in reader.pages.items():
        for idx, (cap,_) in obj.fine.items():
            start=page*128+idx*16
            for h in range(4):
                for d, c in zip(dots[h,start:start+16],cap[h],strict=True):
                    assert upper_contains(d,c)
                    finecount += 1
    # The following completed field and all raw dots only enter this verifier.
    full = model.p.ref.ClockForest(model.p.ref.dyadic_roots(m), seed).complete(m)
    assert sha(full.astype("<f8").tobytes()) == ref["shared_mark_sha256"]
    scaled = np.ldexp((dots-dots.max(axis=1,keepdims=True)).astype("f8"),-51) / math.sqrt(128)
    w = np.exp(scaled)
    for h,stage,ids,heavy in proof[1]:
        tau = 2**(-stage/4)
        assert np.array_equal(ids,np.flatnonzero(w[h,:m]/full >= tau))
        assert np.array_equal(heavy,np.flatnonzero(w[h,:m] >= tau))
    word = proof[2]
    v = decode(value[:n])
    den = w.sum(axis=1)
    out = (w@v) / den[:,None]
    rms = np.sqrt((w@np.einsum("ij,ij->i",v,v))/den)
    err = np.linalg.norm(word-out,axis=1) / rms
    assert np.allclose(err,target["observed_RMS"],rtol=5e-11,atol=1e-15)
    assert np.all(np.array(target["upper_RMS"]) >= err)
    digest = lambda ids: sha(np.asarray(sorted(ids),dtype="<u8").tobytes())
    return dict(offset=off,paid_K=sum(physical.values())+256*len(kread),V=256*len(vread),
                actual_address_K_sha256=digest(kread),actual_address_V_sha256=digest(vread),
                actual_rail_lines_sha256=digest(rail_lines),actual_code_lines_sha256=digest(code_lines),
                actual_ledger=physical,raw_K_rows=len(kread),raw_V_rows=len(vread),exact_frontier_row_head_checks=frontcount,
                exact_materialized_fine_row_head_checks=finecount,execution_head_levels=len(proof[1]),
                exact_pivots=stages["pivot"],output_sha256=stages["output_sha256"],RMS_errors=err.tolist(),
                directed_RMS_bounds=stages["upper_RMS"],
                sampled_stored_pair_check=exact_record_projection_check(model,wr,phase,keys[:m]))


def main(source, repo, config, raw, frozen, output):
    spec=importlib.util.spec_from_file_location("hull_under_review",source)
    model=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(model)
    packet=model.configure(repo,config)
    r=json.loads(frozen.read_text())
    assert r["source_sha256"]==sha(source.read_bytes())
    rows={row["offset"]:row for row in r["cases"][0]["rows"] if row["mode"]=="frontier"}
    cases=json.loads((packet/"bound-slack/ladder/ladder-pg19-v2.json").read_bytes())
    case=next(c for c in cases["cases"] if c["nominal"]==65536)
    phases=tuple(r["cases"][0]["two_prospective_phases"])
    model.cells.PHASES["target"]=phases
    basis,widths=model.ph.train(raw,"external-target",256)
    books=model.learn(raw,phases,model.ph.CAL)
    wr=model.Writer(books,model.ph.Records(basis,widths),phases)
    original_make=model.make_records
    original_hull=model.hull
    past_by_width=defaultdict(int)
    wr.review_compressed=[]
    def capture_compressed(native,width,books):
        count=len(native)//width
        idx=0
        def checked(s,r):
            nonlocal idx
            pts,num=original_hull(s,r)
            if num>model.TERMS:
                book_head,region=divmod(idx,count)
                phase,head=divmod(book_head,4)
                wr.review_compressed.append(dict(width=width,phase=phase,head=head,region=past_by_width[width]+region,
                                                 exact_chain=num,retained=len(pts)))
            idx+=1
            return pts,num
        with patch.object(model,'hull',checked):
            res=original_make(native,width,books)
        assert idx==len(books)*4*count
        past_by_width[width]+=count
        return res
    model.make_records=capture_compressed
    with np.load(raw/"pg19-65536/layer_17.npz",allow_pickle=False) as f:
        words=f["k"][:,0]
        v=f["v"][:,0]
        qq=decode(f["q"][:,:4])
    ans=dict(source_sha256=sha(source.read_bytes()),frozen_sha256=sha(frozen.read_bytes()),
             hull=exact_hull_fuzz(model),actual=[])
    for phase,row in enumerate(case["rows"]):
        off=row["offset"]
        for pub in case["publication"]:
            if wr.raw_m<pub["pool"]<=row["pool"]:
                wr.write(words,pub["pool"],v)
        ans["actual"].append(audit(model,wr,phase,off,qq[off],words,v,row,rows[off]))
        output.write_text(json.dumps(ans,indent=2,sort_keys=True)+"\n")
        print(off,ans["actual"][-1],flush=True)
    print(ans["hull"])


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    for key in ("source","repo","config","raw","frozen","output"):
        parser.add_argument(key,type=Path)
    main(**vars(parser.parse_args()))
