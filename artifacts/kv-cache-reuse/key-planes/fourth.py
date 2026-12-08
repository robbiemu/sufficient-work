#!/usr/bin/env python3
"""Blind fourth-panel replay of the frozen group-1-only staged key policy."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

import key_planes as kp


METHOD = "drop4-keep24-budget0.005"
MANIFEST_SHA256 = "179d3a343e9f87df880fc42d6b4def6e76204daee4578a58174f7d0a3f6c8694"
PLAN_SHA256 = "92a99b7ce6e2cb0ba992ccd43ce1bfeeeb56722ad97d990c8822cdec48cf1018"
WIRE_SHA256 = "2cddf312b06161786b0cfdd439645b73a339c9b99fe88ac943dbb66c1439d4fe"


class ValueReads:
    """Track every selected raw access and complete packed access, including retries."""

    def __init__(self, raw, packet):
        self.raw = raw
        self.packet = packet
        self.raw_bytes = 0
        self.packed_bytes = 0

    def __len__(self):
        return len(self.raw)

    def __getitem__(self, indices):
        out = self.raw[indices]
        self.raw_bytes += out.nbytes
        return out

    def decode(self):
        out = self.packet.decode()
        self.packed_bytes += self.packet.bill()
        return out

    def bill(self):
        return self.packet.bill()

    @property
    def total(self):
        return self.raw_bytes + self.packed_bytes


class PageReads:
    """Read each exact residual page once and retain the read words for retry."""

    def __init__(self, layout):
        self.layout = layout
        self.cache = {}
        self.bytes = 0

    def __getattr__(self, name):
        return getattr(self.layout, name)

    def open_page(self, coarse, page):
        if page not in self.cache:
            self.cache[page] = self.layout.open_page(coarse, page)
            self.bytes += self.layout.page_price(page)
        return self.cache[page]

    def complete(self, coarse):
        return np.concatenate([self.open_page(coarse, page)[1] for page in range(self.pages)])


def pre_key_ranking(words):
    pairs = kp.rg.decode(words).reshape(len(words), 2, 64)
    return np.argsort(-np.max(np.linalg.norm(pairs, axis=1), axis=0), kind="stable")


def exact_wire(words, ranked):
    packed = kp.packed.Packed(words)
    staged = {drop:kp.SplitKeys(words, drop, ranked, 0) for drop in range(1,5)}
    choices = [(packed.bill(),0)] + [(layout.coarse_bytes+len(layout.residual),b)
                                  for b,layout in staged.items()]
    size, mode = min(choices)
    if mode == 0:
        inspected = packed.decode()
    else:
        codec = staged[mode]
        inspected = PageReads(codec).complete(codec.decode_coarse())
    assert np.array_equal(inspected, words)
    return inspected, size, mode, {str(proposal): cost for cost,proposal in choices}


def build_query(pos, q, tk, tv):
    ci = kp.ci
    low, high = ci.scores(q, tk)
    shift = high.max(1)
    tw = ci.exp_bounds(ci.down(low-shift[:,None]),ci.up(high-shift[:,None]))
    return shift, tw, ci.norm_bounds(tv)


def score_exact(q, keys, shift, pos):
    return kp.sparse.mass_per_class(*kp.rg.score_weights(q, keys, shift), pos.ids)


def apply_value(q, tw, tv, mass, norms, values, pos, tk, exact_keys, exact_mass,
                initial_is_exact=False, forced=False):
    rg = kp.rg
    initial_raw = initial_packed = 0
    failure = None
    dense = used_integer = False
    try:
        x, info = kp.sparse.output(q, tw, tv, *mass, norms, values, values, False)
        assert info["read_value_bytes"] == values.total
        if forced:
            raise ArithmeticError("forced staged retry after the first selected value read")
    except (ArithmeticError, ValueError) as error:
        failure = str(error)
        initial_raw, initial_packed = values.raw_bytes, values.packed_bytes
        if not initial_is_exact:
            try:
                x, info = kp.sparse.output(q, tw, tv, *exact_mass(), norms, values, values, False)
            except (ArithmeticError, ValueError):
                dense = True
        else:
            dense = True
        if dense:
            k = np.concatenate((exact_keys(), tk))
            v = np.concatenate((rg.decode(values.decode()[pos.ids]), tv))
            x, bound, used_integer = rg.dense_retry(q, k, v)
            info = dict(bound=bound.tolist(),value_policy="complete_packed_dense_retry",
                        read_value_bytes=values.bill(),used_value_classes=len(values),
                        value_mask=rg.mask_hex(np.ones(len(values), dtype=bool)))
    if failure is None:
        initial_raw, initial_packed = values.raw_bytes, values.packed_bytes
    assert max(info["bound"]) <= kp.ci.down(.05)
    info.update(retry_reason=failure, dense_retry=dense, integer_shift=used_integer,
        initial_raw_value_bytes=initial_raw, initial_packed_value_bytes=initial_packed,
        retry_raw_value_bytes=values.raw_bytes-initial_raw,
        retry_packed_value_bytes=values.packed_bytes-initial_packed,
        total_value_bytes=values.total, output_sha256=rg.digest(x.astype("<f8")))
    return x, info


def check_result(x, info, truth, rms):
    observed = np.linalg.norm(x-truth, axis=1)/rms
    assert np.all(observed <= np.asarray(info["bound"])+1e-13)
    info["observed"] = observed.tolist()


def replay_group(g, args, row, offsets, m, ids_wire, bank, tail, qword, kword, vword, force):
    rg = kp.rg
    words, valwords = bank[:,0,g], bank[:,1,g]
    rank = pre_key_ranking(words)
    pre, full_cost, mode, exact_costs = exact_wire(words, rank)
    pos = kp.Positions(ids_wire.decode()[:,0])
    full_native = rg.decode(kp.physical.rotate(pre[pos.ids,None,:], np.arange(m))[:,0])
    native_k, native_v = rg.decode(kword[:,g]), rg.decode(vword[:,g])
    assert np.array_equal(full_native,native_k[:m])
    norm_wire = np.asarray(kp.ci.norm_bounds(rg.decode(valwords)), dtype="<f8").tobytes()
    norms = np.frombuffer(norm_wire, dtype="<f8").reshape(2,-1)
    norm_cost = 2*rg.align(8*len(words))
    value_packet = kp.packed.Packed(valwords)
    full_fields = dict(mode=mode,bytes=full_cost,complete_layout_bytes=exact_costs)
    staged_fields = None
    if g == 1:
        stage = kp.SplitKeys(words,4,rank,24)
        coarse = stage.decode_coarse()
        box = pos.bounds(coarse,stage.mask)
        assert np.all(box[0] <= full_native) and np.all(full_native <= box[1])
        assert stage.page_classes == 3 and stage.page_bytes == 128
        staged_fields = dict(coarse_bytes=stage.coarse_bytes,complete_residual_bytes=len(stage.residual),
            mode=stage.mode,protected_planes=np.flatnonzero(stage.known[:64]).tolist(),
            page_bytes=128,page_classes=stage.page_classes,classes=len(words),
            coarse_sha256=stage.coarse_digest,residual_sha256=hashlib.sha256(stage.residual).hexdigest(),
            stage_descriptor_hex=stage.stage_header.hex())
    saved_masses = {}
    receipts = {}
    for off in offsets:
        n = row["query_positions"][off]+1
        q = rg.decode(qword[off,g*6:(g+1)*6])
        tk,tv = rg.decode(tail[:n-m,0,g]),rg.decode(tail[:n-m,1,g])
        shift,tw,tn = build_query(pos,q,tk,tv)
        exact_mass = score_exact(q,full_native,shift,pos)
        truth,rms,_ = rg.truth(q,native_k[:n],native_v[:n])
        stable = dict(header=128,ids=ids_wire.bill(),value_norms=norm_cost,exact_tail=512*(n-m))
        x,full = apply_value(q,tw,tv,exact_mass,norms,ValueReads(valwords,value_packet),
                            pos,tk,lambda:full_native,lambda:exact_mass,initial_is_exact=True)
        check_result(x,full,truth,rms)
        full["components"] = dict(stable,keys=full_cost,values=full["initial_raw_value_bytes"]
            +full["initial_packed_value_bytes"], retry_keys=0,
            retry_values=full["retry_raw_value_bytes"]+full["retry_packed_value_bytes"])
        receipts[off] = {"full":full}
        if args.mass_out:
            saved_masses[f"full/{off}/lower"],saved_masses[f"full/{off}/upper"] = exact_mass
        if g == 0:
            continue
        pages = PageReads(stage)
        lo,hi = pos.weights(q,box,shift)
        with np.errstate(over="ignore"):
            lo,hi = kp.sparse.mass_per_class(lo,hi,pos.ids)
        _,l0,u0,spent,initial_pages,pressure,start_pressure = next(kp.refine_frontier(
            pages,coarse,pos,q,shift,lo,hi,tw,tn,norms,[.005],8))
        assert spent == pages.bytes
        assert len(initial_pages) == len(pages.cache)
        if args.mass_out:
            saved_masses[f"{METHOD}/{off}/lower"],saved_masses[f"{METHOD}/{off}/upper"] = l0.copy(),u0.copy()
        reconstructed = None

        def regenerate_exact():
            nonlocal reconstructed
            if reconstructed is None:
                pre = pages.complete(coarse)
                reconstructed = rg.decode(kp.physical.rotate(pre[pos.ids,None,:],np.arange(m))[:,0])
            return reconstructed

        def regenerate_mass():
            return score_exact(q,regenerate_exact(),shift,pos)

        y,stage_detail = apply_value(q,tw,tv,(l0,u0),norms,ValueReads(valwords,value_packet),
            pos,tk,regenerate_exact,regenerate_mass,forced=force)
        check_result(y,stage_detail,truth,rms)
        paid = np.array(sorted(pages.cache),dtype=int)
        untouched = ~np.isin(np.arange(len(words))//stage.page_classes,paid)
        stage_detail.update(components=dict(stable,coarse_keys=stage.coarse_bytes,residual_keys=spent,
                values=stage_detail["initial_raw_value_bytes"]+stage_detail["initial_packed_value_bytes"],
                retry_keys=pages.bytes-spent,
                retry_values=stage_detail["retry_raw_value_bytes"]+stage_detail["retry_packed_value_bytes"]),
            initial_page_mask=rg.mask_hex(np.isin(np.arange(stage.pages),initial_pages)),
            paid_page_mask=rg.mask_hex(np.isin(np.arange(stage.pages),paid)),
            initial_pages=len(initial_pages),paid_pages=len(paid),all_pages=stage.pages,
            unopened_classes=int(untouched.sum()),
            unopened_repeating_classes=int(np.count_nonzero((np.diff(pos.cut)>1)&untouched)),
            initial_key_pressure=[float(x) if np.isfinite(x) else None for x in start_pressure],
            final_key_pressure=pressure.tolist(),free_exact_mass_key_headroom=full_cost-stage.coarse_bytes)
        receipts[off][METHOD] = stage_detail
    if args.mass_out:
        args.mass_out.mkdir(exist_ok=True,parents=True)
        np.savez_compressed(args.mass_out/f"{row['id']}-g{g}.npz",**saved_masses)
    writer = dict(value_norms=norm_cost,value_raw=valwords.nbytes,value_packed=value_packet.bill(),
                  value_norms_sha256=hashlib.sha256(norm_wire).hexdigest(),
                  full=full_fields,stage=staged_fields)
    return receipts,writer


def whole_layer(groups, id_bill):
    costs = [g["components"] for g in groups]
    bytes = sum(sum(c.values()) for c in costs)-128-id_bill
    retries = sum(c["retry_keys"]+c["retry_values"] for c in costs)
    key_bytes = sum(c.get("keys",0)+c.get("coarse_keys",0)+c.get("residual_keys",0)+c["retry_keys"]
                    for c in costs)
    values = sum(c["values"]+c["retry_values"] for c in costs)
    return dict(layer_bytes=bytes, key_bytes=key_bytes, value_bytes=values,
                retry_bytes=retries, groups=groups)


def publication(writer, ids_bytes, full):
    common = dict(header=128,ids=ids_bytes,value_norms=sum(g["value_norms"] for g in writer),
        raw_values=sum(g["value_raw"] for g in writer),packed_values=sum(g["value_packed"] for g in writer))
    if full:
        return dict(common,exact_group0_keys=writer[0]["full"]["bytes"],
                    exact_group1_keys=writer[1]["full"]["bytes"])
    stage = writer[1]["stage"]
    return dict(common,exact_group0_keys=writer[0]["full"]["bytes"],
                stage_coarse_group1_keys=stage["coarse_bytes"],
                stage_residual_group1_keys=stage["complete_residual_bytes"])


def run(args):
    kp.load_modules(args.repo)
    rg = kp.rg
    plan = Path(__file__).with_name("freeze-fourth.md")
    assert rg.sha(plan)==PLAN_SHA256 and rg.sha(kp.__file__)==WIRE_SHA256
    manifest_path = args.repo/("artifacts/kv-cache-reuse/greedy-manifest.json" if args.development_fixture
        else "artifacts/rekv-solve/directional/resident/fourth/pins/manifest.json")
    if not args.development_fixture:
        assert rg.sha(manifest_path)==MANIFEST_SHA256
        store_receipt = json.loads(args.store_receipt.read_bytes())
        assert store_receipt["manifest_sha256"]==MANIFEST_SHA256
        assert not args.force_retry
    else:
        store_receipt = None
        assert args.prompt and args.offset
    manifest = json.loads(manifest_path.read_bytes())
    report = dict(plan_sha256=rg.sha(plan),source_sha256=rg.sha(__file__),key_reader_sha256=rg.sha(kp.__file__),
        manifest_sha256=rg.sha(manifest_path),native_store_receipt_sha256=rg.sha(args.store_receipt)
            if store_receipt is not None else None,
        fixture=args.development_fixture,forced_retry=args.force_retry,policy=METHOD,
        python=sys.version.split()[0],numpy=np.__version__,zlib=kp.packed.zlib.ZLIB_RUNTIME_VERSION,
        replay_sha256=rg.sha(rg.__file__),sparse_values_sha256=rg.sha(kp.sparse.__file__),
        rotation_sha256=rg.sha(kp.physical.__file__),intervals_sha256=rg.sha(kp.ci.__file__),
        offsets=args.offset or manifest["primary_offsets"],histories=[])
    for row in manifest["prompts"]:
        if args.prompt and row["id"] not in args.prompt:
            continue
        m,ids,bank,tail,qw,kw,vw,hashes = rg.load_inputs(args.repo,row,args.captures,args.stores)
        if store_receipt is not None:
            published = store_receipt["prompts"][row["id"]]
            assert all(published["store_sha256"][name]==sha for name,sha in hashes.items())
            assert published["post_rope_sha256"]==row["operand_sha256_le_u16"]["0"]["k"]
            assert published["native_capture_sha256"]==row["layer_file_sha256"]["layer_00.npz"]
        idx = kp.packed.Packed(ids[:,None])
        offsets = report["offsets"]
        group0, f0 = replay_group(0,args,row,offsets,m,idx,bank,tail,qw,kw,vw,False)
        group1, f1 = replay_group(1,args,row,offsets,m,idx,bank,tail,qw,kw,vw,args.force_retry)
        writes = dict(full=publication([f0,f1],idx.bill(),True), staged=publication([f0,f1],idx.bill(),False))
        source_read = {name:(args.stores/row["id"]/name).stat().st_size
                       for name in ("header.bin","indices.bin","prototypes.bin")}
        calls = []
        for off in offsets:
            n = row["query_positions"][off]+1
            full = whole_layer([group0[off]["full"],group1[off]["full"]],idx.bill())
            hybrid = whole_layer([group0[off]["full"],group1[off][METHOD]],idx.bill())
            calls.append(dict(offset=off,n=n,dense_bytes=1024*n,full=full,staged=hybrid))
        aggregates = {}
        for name in ("full","staged"):
            transcode = sum(source_read.values())+sum(writes[name].values())
            aggregates[name] = dict(publication_bytes=sum(writes[name].values()),transcode_bytes=transcode,
                cold_first_call_bytes=transcode+calls[0][name]["layer_bytes"],
                transcode_and_warm_queries_bytes=transcode+sum(c[name]["layer_bytes"] for c in calls))
        report["histories"].append(dict(id=row["id"],workload=row["workload"],pool=m,
            store_sha256=hashes,operand_sha256=row["operand_sha256_le_u16"]["0"],
            key_and_value_formats=[f0,f1],source_read=source_read,publication_writes=writes,
            aggregates=aggregates,calls=calls))
        rg.write(args.output,report)
        print(row["id"],"wins",sum(c["staged"]["layer_bytes"]<c["full"]["layer_bytes"] for c in calls),
            "mean diff",sum(c["staged"]["layer_bytes"]-c["full"]["layer_bytes"] for c in calls)//len(calls),
            "retry calls",sum(bool(c["staged"]["retry_bytes"]) for c in calls),flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repo","captures","stores","store_receipt","output"):
        p.add_argument(name,type=Path)
    p.add_argument("--mass-out",type=Path)
    p.add_argument("--development-fixture",action="store_true")
    p.add_argument("--force-retry",action="store_true")
    p.add_argument("--prompt",nargs="+")
    p.add_argument("--offset",nargs="+",type=int)
    args=p.parse_args()
    assert args.development_fixture or not (args.offset or args.prompt)
    run(args)
