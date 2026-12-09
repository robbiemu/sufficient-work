#!/usr/bin/env python3
"""Pay a full-dimensional page polytope and packed signed row projection cells."""
import argparse
import json
import os
from pathlib import Path
import time

from polytope import *

BITS_PER_ROW = (128, 192, 256, 320, 384, 448, 512)
FIT_COLD_ROWS = 65024
CONFIG = Path(os.environ.get("K_SMOLLM3_CONFIG",
    "/private/tmp/k-pr16-s7.CvgzRsFC/capture/models/smollm3/config.json"))
PHASES = {"cold":(65088,),"seal":(65471,),"ends":(65088,65471)}


def rotate(value, positions, frequency):
    angles = np.asarray(positions)[...,None]*frequency
    c,s = np.cos(angles),np.sin(angles)
    a,b = np.split(value,2,axis=-1)
    return np.concatenate([c*a-s*b,s*a+c*b],axis=-1)


def training_queries(root, paths, phases=()):
    if phases:
        config = json.loads(CONFIG.read_bytes())
        manifest = json.loads((root/"pg19-65536"/"manifest.json").read_bytes())
        assert prior.digest(CONFIG) == manifest["checkpoint_sha256"]["config.json"]
        assert config["no_rope_layers"][17] and config["rope_scaling"] is None
        frequency = (np.float32(1.0) / np.float32(config["rope_theta"])**
                     (np.arange(0,D,2,dtype=np.float32) / D)).astype(np.float64)
    by_capture = []
    for name in paths:
        with np.load(root/name/"layer_17.npz",allow_pickle=False) as f:
            q = prior.decode(f["q"][:,:4])
            if phases:
                q = rotate(q,-f["query_positions"][:,None],frequency)
            by_capture.append(q.reshape(-1,D))
    all_q = np.concatenate(by_capture)
    return np.concatenate([rotate(all_q,p,frequency) for p in phases]) if phases else all_q


def fitted_basis(root, option):
    if option == "joint-query":
        return calibrate(root, D, 0)[0]
    fit, names = option.split("-", 1)
    paths = CAL[-1:] if names == "long" else CAL
    all_q = training_queries(root,paths,PHASES.get(names,()))
    if fit == "query":
        preconditioner = np.eye(D)
        inverse = preconditioner
    else:
        fit_archive = "pg19-65536" if fit == "native" else "ruler-65536"
        with np.load(root/fit_archive/"layer_17.npz",allow_pickle=False) as f:
            word = prior.decode(f["k"][:FIT_COLD_ROWS,0]).reshape(-1,wire.PAGE,D)
        centered = (word - word.mean(axis=1,keepdims=True)).reshape(-1,D)
        variance, orientation = np.linalg.eigh((centered.T @ centered) / len(centered))
        assert variance.min() > 0
        power = .25 if fit == "partial" else .5
        scaling = variance**power
        preconditioner = (orientation/scaling) @ orientation.T
        inverse = (orientation*scaling) @ orientation.T
    _,_,principal = np.linalg.svd(all_q @ inverse, full_matrices=False)
    basis = principal @ preconditioner
    p = np.abs(basis).argmax(axis=1)
    basis *= np.sign(basis[np.arange(D),p])[:,None]
    return np.rint(np.ldexp(basis,B_SHIFT)).astype(np.int64)


def allocated(widths, scale, total):
    signed = widths * scale
    bits = np.zeros(len(signed), dtype=np.int64)
    for _ in range(total):
        axis = int(signed.argmax())
        bits[axis] += 1
        signed[axis] *= .5
        if bits[axis] == 7:
            signed[axis] = -np.inf
    assert bits.sum() == total
    return bits


def signed_cell_support(coeff, radius, lows, highs, bits, max_bits):
    half_width = ((highs.astype(np.int64) - lows) << (max_bits-bits))
    w_integer = np.abs(coeff[:,None,:])*half_width[None]
    w = np.ldexp(w_integer.astype(np.float64), -(COEF_SHIFT+RAIL_SHIFT+max_bits+1))
    assert np.abs(w_integer).max() < 2**53
    r2 = prior.up(radius.astype(np.float64)**2)
    # Bisection only chooses a dual scalar. The checked upper is the
    # support of the intersection of a cube and a Euclidean ball.
    low = np.zeros_like(w[:,:,0])
    hi = np.maximum(.5*w.max(axis=2),1.)
    for _ in range(30):
        middle = .5*(low+hi)
        tall = np.minimum(1.,w/(2.*middle[:,:,None]))
        over = (tall*tall).sum(axis=2) > r2[None]
        low,hi = np.where(over,middle,low),np.where(over,hi,middle)
    eta = hi[:,:,None]
    individual = np.where(w >= 2*eta, prior.up(w-eta), prior.up(prior.up(w*w)/(4*eta)))
    support = prior.up(prior.up(hi*r2[None]) + prior.pos_sum(individual)[1])
    return np.minimum(prior.pos_sum(w)[1],support)


def project_cells(x, lows, highs, bits, coeff, tiny, with_joint_error):
    max_bits = int(bits.max())
    vertices = 1 << bits
    l = np.repeat(lows.astype(np.int64), wire.PAGE, axis=0)
    width = np.repeat((highs.astype(np.int64) - lows), wire.PAGE, axis=0)
    # Encode each row independently of any live query. These are packable
    # mixed-width cells. The inclusive last upper endpoint handles exact hits.
    k_scale = 1 << (K_SHIFT+B_SHIFT-RAIL_SHIFT)
    assert np.all(x >= l*k_scale) and np.all(x <= (l+width)*k_scale)
    where = ((x-l*k_scale) * vertices[None]) // np.maximum(width*k_scale, 1)
    where = np.minimum(where, vertices[None]-1)
    assert where.min() >= 0
    assert np.all(where < vertices[None])

    # Decode both exact endpoints as integers at a common dyadic scale.
    offset = max_bits-bits
    left = (l << max_bits) + ((where*width) << offset)
    right = left + (width << offset)
    assert np.all(x >= (left << (K_SHIFT+B_SHIFT-RAIL_SHIFT-max_bits)))
    assert np.all(x <= (right << (K_SHIFT+B_SHIFT-RAIL_SHIFT-max_bits)))
    n = (np.maximum(coeff,0) @ right.T) + (np.minimum(coeff,0) @ left.T)
    assert np.abs(n).max() < 2**53
    upper = score_upper(prior.up(np.ldexp(n.astype(np.float64), -(COEF_SHIFT+RAIL_SHIFT+max_bits)) + tiny[:,None]))
    if not with_joint_error:
        return upper
    # Publish a normalized error norm for all cells in a chronological page.
    # Work with exact lattice numerator and denominator before division.
    shift = K_SHIFT+B_SHIFT-RAIL_SHIFT-max_bits
    top = np.abs((2*x)-((left+right)<<shift))
    bot = (right-left)<<shift
    assert np.all(top <= bot)
    assert int(max(top.max(),bot.max())) < 2**53
    u = np.where(bot != 0, prior.up(top.astype(np.float64) / np.maximum(bot,1)),0.)
    u2 = prior.pos_sum(prior.up(u*u))[1]
    r_outer = prior.up(np.sqrt(u2.reshape(-1,wire.PAGE).max(axis=1)))
    radius = prior.outward_half(r_outer,True).astype(np.float64)
    assert np.all(radius >= r_outer)
    box_ball = signed_cell_support(coeff,radius,lows,highs,bits,max_bits)
    mid_num = coeff @ (left+right).T
    assert np.abs(mid_num).max() < 2**53
    mid = np.ldexp(mid_num.astype(np.float64), -(COEF_SHIFT+RAIL_SHIFT+max_bits+1))
    cap = prior.up(prior.up(mid + np.repeat(box_ball,wire.PAGE,axis=1)) + tiny[:,None])
    return np.minimum(upper,score_upper(cap))


def pack_angles_ends(source, decoded_basis, rays):
    # All archived RULER query offsets (and endpoints) are fixed before
    # publication. A balanced stride through this independent trace supplies
    # four distinct groups of directions in a single shared stream.
    if rays % 4:
        raise ValueError("balanced calibration expects a multiple of four")
    with np.load(source, allow_pickle=False) as f:
        caller = prior.decode(f["q"][np.linspace(0,len(f["q"])-1,rays//4,dtype=int),:4])
    normals = np.linalg.solve(decoded_basis.T, caller.reshape(-1,D).T).T
    normals /= np.linalg.norm(normals,axis=1)[:,None]
    return np.rint(np.ldexp(normals,A_SHIFT)).astype(np.int64)


def actual_row_replay(writer, q, k, v, source, native, split, directed, coarse, individual, record_bits, table_b, exact_reference):
    import heapq
    m, n = source["m"], source["n"]
    class RowCaps:
        def __init__(self):
            self.pages = coarse.copy()
            self.fine = {}

        def block(self, idx):
            if idx not in self.fine:
                first = idx*wire.LEAF
                caps = individual[:, first:first+wire.LEAF]
                combined = np.minimum(caps, self.pages[:,idx//(wire.PAGE//wire.LEAF),None])
                self.fine[idx] = combined, tuple(int(i) for i in wire.BITS)
            return self.fine[idx]

    bounds = RowCaps()
    operands = wire.RawKeys(q, k, m)
    winners = []
    for h, caps in enumerate(bounds.pages):
        todo = [(-float(cap), 0, j) for j,cap in enumerate(caps)]
        heapq.heapify(todo)
        while todo and -todo[0][0] >= operands.best[h]:
            _, tier, j = heapq.heappop(todo)
            if tier == 0:
                for i in range(j*(wire.PAGE//wire.LEAF),(j+1)*(wire.PAGE//wire.LEAF)):
                    row_caps, _ = bounds.block(i)
                    for j0, cap in enumerate(row_caps[h]):
                        if cap >= operands.best[h]:
                            heapq.heappush(todo, (-float(cap), 1, i*wire.LEAF+j0))
            else:
                operands.fetch(np.array([j],dtype=int))
        options = np.flatnonzero(operands.paid & (operands.hi[h] >= operands.best[h]))
        assert len(options)
        if len(options) > 1:
            operands.tie_rows += len(options)
            scores = np.concatenate([i[0] for _,i in prior.exact_dots(q[h:h+1], prior.decode(k[options]))])
            options = options[[np.argmax(scores)]]
        winners.append(int(options[0]))
    indexes = np.arange(len(q))
    shifts, shift_lo = operands.nominal[indexes,winners], operands.lo[indexes,winners]
    pivots = int(operands.paid[:m].sum())
    seed = ref.seed_for(tuple(source[f] for f in IDENTITY), 0)
    holds, entries, heavy, out, checks, marks, values, work = wire.sample_adaptively(
        operands,bounds,v,m,shifts,shift_lo,seed,writer.vmax)
    assert holds.tolist() == directed["stops"]
    transcript = prior.transcript(entries,heavy)
    assert transcript == directed["transcript"] == split["transcript"]
    word_sha = prior.sha(out.astype("<f4").tobytes())
    assert word_sha == directed["output_sha256"]
    assert pivots == exact_reference["pivot_rows"]
    assert len(bounds.fine) == exact_reference["reached_blocks"]
    assert np.count_nonzero(marks) == exact_reference["proposed_rows"]
    mask = operands.paid[:m]
    assert prior.sha(mask.tobytes()) == exact_reference["bought_mask_sha256"]
    # Pad actual record streams; each block is an aligned fixed-width run,
    # never loaded more than once per call and never charged just by hits.
    suffix = n-m
    code_bytes = paid_lines(np.array(sorted(bounds.fine),dtype=np.int64), record_bits*wire.LEAF//8)
    paid = table_b+code_bytes
    signed_layout = prior.SignedPlan.encode(k[:m])
    tie = operands.tie_rows*wire.ROW
    raw = wire.ROW*(int(mask.sum())+suffix) + paid + tie
    signed = coded_payment(signed_layout,mask,suffix) + paid + tie
    dense = q @ prior.decode(k).T / np.sqrt(D)
    assert winners == dense.argmax(axis=1).tolist()
    assert np.array_equal(shifts,dense.max(axis=1))
    return dict(winners=winners, stops=holds.tolist(), transcript=transcript,
                output_sha256=word_sha, common_V_B=(len(values)+suffix)*wire.ROW, tie_B=tie,
                exact_query_K_B=dict(raw=raw,signed_address=signed), work=work)


def run(root, out, rays, skip_lp, do_replay, option, joint_error):
    clock = time.monotonic()
    basis = fitted_basis(root,option)
    decoded_basis = np.ldexp(basis.astype(np.float64), -B_SHIFT)
    path = root / "ruler-65536" / "layer_17.npz"
    normals = np.concatenate([np.eye(D,dtype=np.int64)<<A_SHIFT, pack_angles_ends(path,decoded_basis,rays)])
    phases = PHASES.get(option.rsplit("-",1)[-1],())
    calibration = training_queries(root,CAL if phases else CAL[-1:],phases)
    s = np.quantile(np.abs(np.linalg.solve(decoded_basis.T,calibration.T)),.85,axis=1)
    output = dict(source_sha256=prior.digest(Path(__file__)), dependency_sha256=prior.digest(Path(__file__).with_name("polytope.py")),
                  num_py=np.__version__, calibration={name:prior.digest(root/name/"layer_17.npz") for name in CAL},
                  basis_sha256=prior.sha(basis.tobytes()), angles_sha256=prior.sha(normals.tobytes()),
                  eval_raw_sha256=prior.TEST_SHA, shape_rays=normals.shape, basis_method=option,
                  fitted_phases=phases, positional_config_sha256=prior.digest(CONFIG) if phases else None,
                  joint_normalized_cell_error_cap=joint_error,endpoints=[])
    allocations = None
    for writer,q,k,v,source,native,split,directed,_ in prepared(root/"pg19-65536"/"layer_17.npz"):
        m,n = source["m"],source["n"]
        decoded = prior.decode(k)
        ik = grid(decoded[:m], K_SHIFT)
        coeff = np.rint(np.ldexp(np.linalg.solve(decoded_basis.T,q.T).T,COEF_SHIFT)).astype(np.int64)
        err = grid(q,Q_SHIFT) - coeff @ basis
        assert np.array_equal(q,np.ldexp((coeff @ basis + err).astype(np.float64), -Q_SHIFT))
        tiny = tiny_global_residual(err,ik)
        x = exact_matmul(ik,basis.T)
        masks = np.frombuffer(bytes(writer.buckets),dtype=wire.RECORD)["members"]
        member = ((masks[:,None] & wire.BITS) != 0).reshape(-1,2,wire.LEAF)
        x_shift = K_SHIFT+B_SHIFT
        axis = published(x,member,x_shift)[0]
        if allocations is None:
            assert m == FIT_COLD_ROWS
            width = (axis[1].astype(np.int64) - axis[0]).mean(axis=0)
            allocations = {bits:allocated(width,s,bits) for bits in BITS_PER_ROW}
            output["allocation_cold_prefill_FPs"] = {bits:list(map(int,v)) for bits,v in allocations.items()}
        raw_p = np.ldexp(choice_caps(*axis, coeff).astype(np.float64),-(COEF_SHIFT+RAIL_SHIFT))
        axis_caps = score_upper(prior.up(raw_p+tiny[:,None]))
        tablebytes = basis.size*2 + 512 + 128
        lop = dict()
        if not skip_lp:
            xp = exact_matmul(x,normals[D:].T)
            rays_u = published(xp,member,x_shift+A_SHIFT)[0]
            table = tuple(np.concatenate([i,j],axis=1) for i,j in zip(axis,rays_u))
            opt, model = solve(table,normals,coeff)
            full = score_upper(prior.up(opt+tiny[:,None]))
            lop["exact_lp_certificate"] = model

        lo,hi = prior.scores(q,decoded)
        live = wire.live_caps(writer,hi[:,:m])
        seed = ref.seed_for(tuple(source[k] for k in IDENTITY),0)
        tape = ref.ClockForest(ref.dyadic_roots(m),seed).complete(m)
        assert prior.sha(tape.astype("<f8").tobytes()) == source["replicas"][0]["shared_mark_sha256"]
        stages = np.asarray(directed["stops"])
        plan = prior.SignedPlan.encode(k[:m])
        error_bytes = 2 if joint_error else 0
        boards = {
            "live_coarse_grant": (live[0],0,tablebytes+align(m//wire.PAGE*(4*D+error_bytes))),
            "paid_signed_axis_coarse": (axis_caps,4*D+error_bytes,tablebytes),
        }
        if not skip_lp:
            boards["paid_joint_lp_coarse"] = (full,4*len(normals)+error_bytes,tablebytes+normals[D:].size*2)
        cell_cache = {}
        result = dict(offset=source["offset"], pos=source["position"], split_K_B=split["paid_K_B"], modes=lop)
        for name,(coarse,stride,bank) in boards.items():
            assert np.min(coarse-live[0]) >= -6e-9
            arm = dict()
            lop[name] = arm
            for bits,(allocation) in allocations.items():
                if bits not in cell_cache:
                    cell_cache[bits] = project_cells(x,*axis,allocation,coeff,tiny,joint_error)
                individual = cell_cache[bits]
                assert np.min(individual-hi[:,:m]) >= -6e-9
                fine = region_minmax(individual.T,member)[1][1].T
                record = metrics((coarse,fine),live,tape,stages,lo,member,plan,split,
                                 (stride,0,wire.LEAF*bits//8),bank,individual,False)
                record["row_cap_gap_by_head"] = [np.quantile(r,[.5,.95,.99,1.]).tolist() for r in (individual - hi[:,:m])]
                arm[bits] = record
                if do_replay and name.startswith("paid_") and record["key_B"]["raw_with_sidecar"] < split["paid_K_B"]:
                    record["chronological_replay"] = actual_row_replay(
                        writer,q,k,v,source,native,split,directed,coarse,individual,bits,
                        record["sidecar_B"]["bank"]+record["sidecar_B"]["pages"],record)
                print(source["offset"],name,bits, record["key_B"]["raw_with_sidecar"],
                      record["key_B"]["signed_with_sidecar"], record["sidecar_B"]["total"],record["paid_rows"],
                      record["reached_blocks"], round(time.monotonic()-clock,2), flush=True)
        output["endpoints"].append(result)
        prior.save_json(out,output)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--rays",default=64,type=int)
    p.add_argument("--no-lp",action="store_true")
    p.add_argument("--replay",action="store_true")
    p.add_argument("--joint-error",action="store_true")
    p.add_argument("--basis",default="joint-query",choices=(
        "joint-query","query-long","native-long","native-all","external-long","external-all","partial-long",
        "native-cold","native-seal","native-ends","external-cold","external-seal","external-ends"))
    o=p.parse_args()
    run(o.root,o.out,o.rays,o.no_lp,o.replay,o.basis,o.joint_error)
