"""Sample demand and the priced 16-row chronological box-tree diagnostic.

Run from the repository root at the revision recorded in protocol.md. All dense
fields here are replay witnesses. The query ledger follows only tree addresses
and row IDs authorized by the paid prefix, paid window, or prior exact reveals.
"""
import argparse
import gzip
import hashlib
import heapq
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path.cwd().resolve()
for sub in ("scripts", "artifacts/kv-summary-sprint", "artifacts/kv-lazy-tree",
            "artifacts/kv-bridge", "artifacts/kv-key-discovery", "artifacts/kv-cache-reuse"):
    sys.path.insert(0, str(ROOT / sub))

from kv_cert_intervals import box_scores, exp_bounds, iter_bf16_dots, norm_bounds, scores, up
from live_clock import ClockForest
from replay_li_levels import decode
from replay_signed_prefix import SignedPlan, MANTISSA_BYTES
from replay_split_prefix import directory_bytes
from replay_stop import GRID, EPS, li_test, bennett_test, level_spend

B, PAGE, D, LINE, ROW, HEADER = 16, 128, 128, 128, 256, 512
CURVE = (0, 8, 16, 24, 32, 40, 48, 64, 96, 128, 160)
MODELS = {"qwen2": (28, 12, 2), "smollm3": (36, 16, 4), "qwen3": (28, 16, 8)}
METHODS = ("li", "entry")
SHA = lambda b: hashlib.sha256(b).hexdigest()


def digest_file(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def seed_for(identity, replica):
    packed = json.dumps([*identity, replica], separators=(",", ":")).encode()
    return [0x4B3307, *np.frombuffer(hashlib.sha256(packed).digest()[:16], dtype="<u4").tolist()]


def dyadic_roots(m):
    starts, a = [], 0
    for s in reversed(range(m.bit_length())):
        w = 1 << s
        if m & w:
            starts.append((a, w))
            a += w
    assert a == m and all(w >= B for _, w in starts)
    return starts


def as_bf16(x):
    a = np.ascontiguousarray(x).astype("<f4").view("<u4")
    assert not np.any(a & 65535)
    return (a >> 16).astype("<u2")


def build_boxes(keys):
    """Physically serialize complete leaves and immutable 2:1 carries."""
    lo, hi = keys.reshape(-1, B, D).min(1), keys.reshape(-1, B, D).max(1)
    blocks = []
    while len(lo):
        node = np.stack((as_bf16(lo), as_bf16(hi)), axis=1)
        assert node.nbytes == HEADER * len(lo)
        blocks.append(node)
        count = len(lo) // 2
        lo = np.minimum(lo[:2*count:2], lo[1:2*count:2])
        hi = np.maximum(hi[:2*count:2], hi[1:2*count:2])
    return blocks


def all_caps(q, blocks, exact_upper):
    actual, oracle = [], []
    for j, block in enumerate(blocks):
        size = B << j
        box = decode(block)
        h = box_scores(q, box[:, 0], box[:, 1])[1][1]
        # Direct bounds for every real row are an independent replay check.
        real = exact_upper[:, :len(block)*size].reshape(len(q), len(block), size).max(2)
        if not np.all(h >= real):
            # Both are upper enclosures and their radii need not be ordered.
            # The underlying exact dot is enclosed by the box; here only a
            # gross discrepancy between native enclosures should be rejected.
            assert np.all(h + 1e-9 >= real)
        actual.append(h)
        oracle.append(real)
    for caps in (actual, oracle):
        for j in reversed(range(1, len(caps))):
            n = 2 * caps[j].shape[1]
            caps[j-1][:, :n] = np.minimum(caps[j-1][:, :n], np.repeat(caps[j], 2, axis=1))
    return actual, oracle


def stop_one(w, v, v2, m, marks, vmax):
    """Increment original Li and first-entry Bennett moments on one common grid."""
    heavy = np.argsort(-w[:m], kind="stable")
    arrival = np.argsort(-w[:m] / marks, kind="stable")
    hoff = np.searchsorted(-w[heavy], -GRID, side="right")
    aoff = np.searchsorted(-w[arrival] / marks[arrival], -GRID, side="right")
    tail = w[m:]
    den, num, q2 = tail.sum(), tail @ v[m:], tail @ v2[m:]
    summed = np.zeros(D)
    lower_vec = np.zeros(D)
    sum2 = lower = lower2 = 0.
    first_weight = np.zeros(m)
    hprev = aprev = 0
    found = {}
    anchor = None
    for j, t in enumerate(GRID):
        h, a = int(hoff[j]), int(aoff[j])
        ih, ia = heavy[hprev:h], arrival[aprev:a]
        vh, va = v[ih], v[ia]
        nh, na = v2[ih], v2[ia]
        wh = w[ih]
        den += wh.sum()
        num += wh @ vh
        q2 += wh @ nh
        first_weight[ia] = t * marks[ia]
        lh, la = first_weight[ih], first_weight[ia]
        summed += va.sum(axis=0) - vh.sum(axis=0)
        sum2 += na.sum() - nh.sum()
        lower += la.sum() - lh.sum()
        lower_vec += la @ va - lh @ vh
        lower2 += la @ na - lh @ nh
        k = a-h
        if den:
            c = num / den
            out = (num + t*summed) / (den + t*k)
            if anchor is None and den / t >= 1/EPS:
                anchor = j
            if "li" not in found and li_test(den,c,out,q2,summed,sum2,k,t,vmax,len(GRID)):
                found["li"] = j
            if "entry" not in found and bennett_test(den,c,out,q2,summed,sum2,lower,
                    lower_vec,lower2,k,t,vmax,level_spend(anchor,j)):
                found["entry"] = j
        if len(found) == len(METHODS):
            break
        aprev, hprev = a, h
    return {method: found.get(method) for method in METHODS}


def stop_stats(w, v, v2, m, marks, levels):
    """Pay whole-group dense fallback if at least one head reaches end of grid."""
    fallback = any(x is None for x in levels)
    js = np.array([len(GRID)-1 if x is None else x for x in levels])
    t = GRID[js, None]
    p = np.minimum(1., w[:, :m] / t)
    mask = w[:, :m] >= t * marks
    hits = mask.any(0)
    dense = w @ v / w.sum(1)[:, None]
    rms = np.sqrt(w @ v2 / w.sum(1))
    est_weight = np.concatenate((np.where(mask, np.maximum(w[:, :m], t), 0), w[:,m:]), axis=1)
    est = est_weight @ v / est_weight.sum(1)[:, None]
    err = np.linalg.norm(est - dense, axis=1)
    scaled = np.divide(err, rms, out=np.zeros_like(err), where=rms != 0)
    assert np.all(err[rms == 0] == 0)
    return dict(levels=levels, fallback=fallback, hits_before_fallback=int(hits.sum()),
                rows=m if fallback else int(hits.sum()),
                fixed_level_redraw_expected_before_fallback=float(p.max(0).sum()),
                max_rms_error=0. if fallback else float(max(scaled)),
                union_sha256=SHA(hits.tobytes())), hits


def exact_pivot(caps, klo, khi, nominal, q, keys, m, partition):
    """Best-first searches using charged bounds; each raw leaf benefits all heads."""
    H = len(q)
    best = klo[:,m:].max(1)
    rows = np.zeros(m, dtype=bool)
    headers = [np.zeros(layer.shape[1], dtype=bool) for layer in caps]
    touched = []
    for h in range(H):
        todo = []
        def push(j, idx):
            headers[j][idx] = True
            # A tighter paid descendant is preferred on an exact tie.
            heapq.heappush(todo, (-float(caps[j][h,idx]), j, idx))
        for start, width in partition:
            push((width//B).bit_length()-1, start//width)
        while todo and -todo[0][0] > best[h]:
            _, j, idx = heapq.heappop(todo)
            if j:
                push(j-1, 2*idx)
                push(j-1, 2*idx+1)
            elif not rows[idx*B]:
                area = slice(idx*B, (idx+1)*B)
                rows[area] = True
                touched.append(idx)
                best = np.maximum(best, klo[:,area].max(1))
    paid = np.r_[np.flatnonzero(rows), np.arange(m, len(keys))]
    winners = []
    resolved = 0
    for h in range(H):
        possible = paid[khi[h,paid] >= best[h]]
        assert len(possible)
        if len(possible) == 1:
            winner = int(possible[0])
        else:
            dots = np.concatenate([x[0] for _, x in iter_bf16_dots(q[h:h+1], keys[possible])])
            winner = int(possible[np.argmax(dots)])
            resolved += len(possible)
        winners.append(winner)
        assert abs(nominal[h,winner] - nominal[h].max()) <= 1e-10
    return rows, headers, winners, resolved


def sample_footprint(caps, levels, marks, winner_lo, m, pool_w, hits):
    """Sets of paid headers and candidate rows after all adaptive grid requests.

    Each node bound and threshold is immutable or monotone, so every address
    fetched earlier belongs to this union. For an actual addressed ClockForest,
    the test on the minimum of a subtree agrees with testing its completed marks.
    """
    stages = [len(GRID)-1 if j is None else j for j in levels]
    ts = GRID[stages, None]
    reached = [np.zeros(c.shape[1], dtype=bool) for c in caps]
    active = [np.zeros_like(a) for a in reached]
    envelope = []
    for j, upper in enumerate(caps):
        shifted = np.minimum(0., up(upper - winner_lo[:,None]))
        p = np.minimum(1., up(exp_bounds(shifted, shifted)[1] / ts)).max(0)
        envelope.append(p)
    for a, width in dyadic_roots(m):
        reached[(width//B).bit_length()-1][a//width] = True
    for j in reversed(range(len(caps))):
        size = B << j
        count = len(reached[j])
        min_u = marks[:count*size].reshape(count, size).min(1)
        active[j] = reached[j] & (min_u <= envelope[j])
        if j:
            reached[j-1][:2*count] |= np.repeat(active[j], 2)
    proposed = (marks <= np.repeat(envelope[0],B)) & np.repeat(active[0],B)
    assert np.all(~hits | proposed)
    assert np.array_equal((pool_w[:,proposed] >= ts*marks[proposed]).any(0), hits[proposed])
    return proposed, reached, active, envelope


def lazy_check(envelope, expected_rows, expected_headers, seed, marks, w, levels):
    """Expose only addressed shared clocks; recover per-head first and heavy events."""
    m = len(marks)
    roots = dyadic_roots(m)
    forest = ClockForest(roots,seed)
    todo = roots.copy()
    rows = np.zeros(m,dtype=bool)
    headers = [np.zeros_like(h) for h in expected_headers]
    reads, tests = 0, 0
    while todo:
        node = todo.pop()
        start,width = node
        u = -math.expm1(-forest.clock[node])
        if width >= B:
            layer = (width//B).bit_length()-1
            i = start//width
            headers[layer][i] = True
            cutoff = envelope[layer][i]
            reads += 1
        else:
            cutoff = envelope[0][start//B]
        tests += 1
        if u > cutoff:
            continue
        if width == 1:
            assert u == marks[start]
            rows[start] = True
        else:
            todo.extend(forest.children(node))
    assert np.array_equal(rows,expected_rows)
    assert all(np.array_equal(x,y) for x,y in zip(headers,expected_headers))
    assert reads == count_true(headers) and tests == len(forest.clock)
    js = np.array([len(GRID)-1 if j is None else j for j in levels])
    raw = np.searchsorted(-GRID,-w/marks,side="left")
    direct = np.where(raw <= js[:,None],raw,len(GRID))
    heavy = w >= GRID[js,None]
    recovered = np.full_like(direct,len(GRID))
    exact = np.searchsorted(-GRID,-w[:,rows]/marks[rows],side="left")
    recovered[:,rows] = np.where(exact <= js[:,None],exact,len(GRID))
    hrec = np.zeros_like(heavy)
    hrec[:,rows] = w[:,rows] >= GRID[js,None]
    assert np.array_equal(recovered,direct) and np.array_equal(hrec,heavy)
    return dict(states=len(forest.clock), potential_tests=tests, root_hash_draws=len(roots),
                split_hash_draws=len(forest.clock)-len(roots),
                first_entry_sha256=SHA(direct.astype("<u2").tobytes()),
                exact_heavy_sha256=SHA(heavy.tobytes()),
                all_first_entries_and_heavy_recovered=True)


def signed_model(words):
    """Use the repository's actual exponent/sign coder; its mantissa size is fixed."""
    plan = SignedPlan.encode(words)
    return dict(head=plan.bytes_by_page, raw=plan.raw_pages, stream_B=plan.full_bytes)


def key_bill(mask, tail, signed):
    """Deduplicate actual 128-B directory, exponent/sign and mantissa lines."""
    by_page = mask.reshape(-1,PAGE)
    touched = by_page.any(1)
    packed = touched & ~signed["raw"]
    raw = touched & signed["raw"]
    pages = np.flatnonzero(touched)
    # Header (n, layout), plus the entries for both endpoints of every page.
    directory = set([0]) if len(pages) else set()
    for bias in (16, 24):
        directory.update(((bias+8*pages)//LINE).tolist())
    directory_B = len(directory)*LINE
    raw_B = int(by_page[raw].sum())*ROW
    prefix_B = int(signed["head"][packed].sum())
    tile_payload = by_page[packed]
    near = int(tile_payload.reshape(-1,8).any(1).sum())
    final = int(tile_payload.reshape(-1,2).any(1).sum())
    suffix_B = (3*near + final)*LINE
    gran = dict(directory_B=directory_B, prefix_B=prefix_B, raw_B=raw_B,
                mantissa_B=suffix_B, tail_B=tail*ROW, pages=int(touched.sum()),
                rows=int(mask.sum()))
    gran["signed_lines_B"] = directory_B + prefix_B + raw_B + suffix_B + tail*ROW
    gran["signed_pages_B"] = (directory_B + prefix_B + MANTISSA_BYTES*int(packed.sum())
                              + PAGE*ROW*int(raw.sum()) + tail*ROW)
    gran["raw_rows_B"] = (int(mask.sum())+tail)*ROW
    return gran


def count_true(items):
    return sum(int(x.sum()) for x in items)


def storage(blocks, m):
    node_count = sum(len(b) for b in blocks)
    leaves = len(blocks[0])
    internal = node_count-leaves
    return dict(leaf_records=leaves, internal_records=internal, header_B=HEADER,
                resident_box_B=node_count*HEADER, box_write_B=node_count*HEADER,
                cold_leaf_input_B=m*ROW, cold_merge_read_B=2*internal*HEADER,
                raw_key_append_B=m*ROW, norm_prefix_fields=m//PAGE,
                norm_prefix_write_payload_B=(m//PAGE)*8,
                worst_per_leaf_seal_writes_B=len(blocks)*HEADER)


def tree_arm(caps, winner_lo, winner_ids, q, keys, m, marks, levels, wpool, hits,
             tail, sign, lower, upper, nominal, do_pivot, lazy_seed=None):
    if do_pivot:
        piv, ph, paid_winners, n_exact = exact_pivot(caps,lower,upper,nominal,q,keys,m,dyadic_roots(m))
        # Different exact tied maxima may be exposed. All shifts must agree.
        assert np.allclose(nominal[np.arange(len(q)),paid_winners],
                           nominal[np.arange(len(q)),winner_ids],rtol=0,atol=1e-10)
        winner_lo = lower[np.arange(len(q)),paid_winners]
    else:
        piv = np.zeros_like(hits)
        ph = [np.zeros(layer.shape[1], dtype=bool) for layer in caps]
        paid_winners, n_exact = [], 0
    proposed, read, active, env = sample_footprint(caps,levels,marks,winner_lo,m,wpool,hits)
    # Full fallback would read every remaining K, retaining earlier data.
    need = piv | proposed
    if any(j is None for j in levels):
        need[:] = True
    headers = [a|b for a,b in zip(read,ph)]
    h = count_true(headers)
    billed = key_bill(need,tail,sign)
    out = dict(proposed=int(proposed.sum()), pivot_rows=int(piv.sum()),
                proposed_and_pivot=int((proposed&piv).sum()), new_false=int((proposed&~hits&~piv).sum()),
                pivot_headers=count_true(ph), sampling_headers=count_true(read), unique_headers=h,
                header_B=h*HEADER, sampling_triggered_nodes=count_true(active),
                row_cutoff_one=int((env[0] >= 1).sum()*B), exact_tie_work_rows=n_exact,
                pivot_winner_ids=paid_winners, implicit_member_B=0, payload=billed,
                signed_lines_with_headers_B=billed["signed_lines_B"]+h*HEADER,
                signed_pages_with_headers_B=billed["signed_pages_B"]+h*HEADER,
                raw_row_with_headers_B=billed["raw_rows_B"]+h*HEADER,
                raw_only_grant_headers_B=billed["raw_rows_B"],
                fixed_level_expected_proposals=float(env[0].sum()*B),
                sample_rows_verified=int(hits.sum()))
    if lazy_seed is not None:
        out["addressed_clock"] = lazy_check(env,proposed,read,lazy_seed,marks,wpool,levels)
    return out


def bands_grant(anchor, current, pivot, levels, marks, packed_full_B, tail):
    """Old head-specific half-logit diagnostic; grants construction, inverse and pivot."""
    from bucket_frontier import evaluate
    levels = [len(GRID)-1 if j is None else j for j in levels]
    log_cut = pivot + np.log(GRID[levels])
    out = {}
    for tag, basis in (("current",current), ("first_query",anchor)):
        fields, union = [], np.zeros(current.shape[1])
        for h, s in enumerate(current):
            _, group = np.unique(np.floor(basis[h]/.5).astype(np.int32), return_inverse=True)
            count = np.bincount(group)
            upper = np.full(len(count), -np.inf)
            np.maximum.at(upper,group,s)
            p = np.exp(np.minimum(0., upper-log_cut[h]))
            fields.append((p,group,count,16))
            union = np.maximum(union, np.where(p >= .5, 1., p)[group])
        priced = evaluate(fields,tail,packed_full_B)
        priced["realized_candidates"] = int((marks <= union).sum())
        priced["realized_raw_with_expected_list_B"] = ((priced["realized_candidates"]+tail)*ROW
                                                     + priced["headers_B"]+priced["index_B"])
        out[tag] = priced
    return out


def prep(path, model, layer, group=0):
    with np.load(path,allow_pickle=False) as f:
        pos = f["query_positions"].tolist()
        qw, kw, vw = (f[a] for a in ("q","k","v"))
    assert qw.dtype == kw.dtype == vw.dtype == np.uint16
    assert kw.shape == vw.shape and kw.shape[-1] == qw.shape[-1] == D
    H, G = qw.shape[1], kw.shape[1]
    if model in MODELS:
        assert (H,G) == MODELS[model][1:], (path,H,G)
    assert H % G == 0 and 0 <= group < G
    hs = H//G
    assert len(pos) == len(qw) and max(pos) < len(kw)
    q = decode(qw[:,group*hs:(group+1)*hs])
    words = kw[:,group].copy()
    keys, vals = decode(words), decode(vw[:,group])
    v2 = np.einsum("ij,ij->i",vals,vals)
    assert np.isfinite(keys).all() and np.isfinite(vals).all() and np.isfinite(q).all()
    return pos, q, words, keys, vals, v2


def run_archive(path, model, workload, nominal_n, layer, groups=(0,), old_id=None):
    out = []
    psha = digest_file(path)
    capture = None
    if old_id is None:
        manifest = path.with_name("manifest.json")
        capture = json.loads(manifest.read_bytes())
        assert capture["model_key"] == model and capture["workload"] == workload
        assert capture["nominal_context"] == nominal_n
        assert capture["layer_file_sha256"][path.name] == psha
    for group in groups:
        positions, queries, words, K, V, v2 = prep(path,model,layer,group)
        if capture is not None:
            assert positions == capture["query_positions"]
        ix = (0,len(positions)-1)
        anchor = queries[0] @ K.T / math.sqrt(D)
        max_pool = (max(positions)+1-64)//PAGE*PAGE
        all_signed = signed_model(words[:max_pool])
        all_boxes = build_boxes(K[:max_pool])
        norm_max = np.maximum.accumulate(norm_bounds(V[:max_pool])[1].reshape(-1,PAGE).max(1))
        for offset in sorted(set(ix)):
            position = positions[offset]
            n = position+1
            m = (n-64)//PAGE*PAGE
            assert m > 0
            q, keys, vals = queries[offset], K[:n], V[:n]
            sign = {k: s[:m//PAGE] for k,s in all_signed.items() if k in ("raw","head")}
            sign["stream_B"] = int(np.where(sign["raw"],PAGE*ROW,sign["head"]+MANTISSA_BYTES).sum())
            boxes = [a[:m//(B<<j)] for j,a in enumerate(all_boxes) if m >= (B<<j)]
            model_storage = storage(boxes,m)
            full = key_bill(np.ones(m,dtype=bool),n-m,sign)
            assert full["signed_lines_B"] == full["signed_pages_B"] == (
                directory_bytes(m,"signed") + sign["stream_B"] + (n-m)*ROW)
            raw_lo,raw_hi = scores(q,keys)
            nominal = q @ keys.T / math.sqrt(D)
            pivot = nominal.max(1)
            winners = nominal.argmax(1)
            winner_lo = raw_lo[np.arange(len(q)),winners]
            w = np.exp(nominal - pivot[:,None])
            caps = all_caps(q,boxes,raw_hi[:,:m])
            full_B = full["signed_lines_B"]
            roots = dyadic_roots(m)
            vmax = norm_max[m//PAGE-1]
            record = dict(model=model,workload=workload,nominal=nominal_n,layer=layer,group=group,
                offset=offset,position=position,n=n,m=m,head_count=len(q),roots=len(roots),
                input_sha256=psha,compressed_exact_K=full,index=model_storage,replicas=[],
                fixed_level_expectation={str(j): float(np.minimum(1.,w[:,:m].max(0)/GRID[j]).sum())
                                         for j in CURVE})
            if capture is not None:
                record.update(capture_manifest_sha256=digest_file(manifest),
                              first_eos_offset=capture["first_eos_offset"],
                              extrapolates_configured_max=capture["extrapolates_configured_max"])
            for replica in (range(3) if old_id is None else [0]):
                identity = model,workload,nominal_n,layer,group,position
                if old_id is None:
                    forest = ClockForest(roots,seed_for(identity,replica))
                    marks = forest.complete(m)
                    del forest
                else:
                    stream = np.random.Generator(np.random.PCG64(
                        np.random.SeedSequence([7,old_id,layer,group,position])))
                    marks = 1.-stream.random(m)
                states = [stop_one(one,vals,v2[:n],m,marks,vmax) for one in w]
                stops, masks = {}, {}
                for method in METHODS:
                    levels = [s[method] for s in states]
                    stops[method],masks[method] = stop_stats(w,vals,v2[:n],m,marks,levels)
                snapshot = dict(replica=replica, shared_mark_sha256=SHA(marks.astype("<f8").tobytes()),
                                stops=stops)
                record["replicas"].append(snapshot)
                if replica:
                    continue
                js, union = stops["entry"]["levels"], masks["entry"]
                sampling_mask = union.copy()
                if stops["entry"]["fallback"]:
                    sampling_mask[:] = True
                record["same_value_reads_B"] = (int(sampling_mask.sum())+n-m)*ROW + LINE
                record["norm_prefix_read_B"] = LINE
                record["ideal_row_reveals"] = key_bill(sampling_mask,n-m,sign)
                record["bands_granted"] = bands_grant(anchor[:,:m],nominal[:,:m],pivot,js,marks,full_B,n-m)
                record["tree"] = {}
                for tag,cap,paid in (("box_paid_pivot",caps[0],True),
                                     ("box_free_pivot",caps[0],False),
                                     ("live_leaf_max_free_pivot",caps[1],False)):
                    arm = tree_arm(cap,winner_lo,winners,q,keys,m,marks,js,w[:,:m],union,
                                   n-m,sign,raw_lo,raw_hi,nominal,paid,
                                   seed_for(identity,replica) if paid and old_id is None else None)
                    record["tree"][tag] = arm
                real = record["tree"]["box_paid_pivot"]
                assert real["signed_lines_with_headers_B"] >= (
                    record["tree"]["box_free_pivot"]["signed_lines_with_headers_B"])
            out.append(record)
            print(f"{model} {workload}-{nominal_n} L{layer} G{group} o{offset} "
                  f"sample {record['replicas'][0]['stops']['entry']['rows']}/{m}, "
                  f"box+packed {real['signed_lines_with_headers_B']/full_B:.3f}",flush=True)
    return out


def write(path, value):
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.with_suffix(".tmp").open("wb") as f:
        data = (json.dumps(value,separators=(",",":"),allow_nan=False)+"\n").encode()
        f.write(gzip.compress(data,mtime=0) if path.suffix == ".gz" else data)
    path.with_suffix(".tmp").replace(path)


def historical_check(args):
    metadata = json.loads((ROOT/"artifacts/rekv-engineering/panel/pins/manifest.json").read_bytes())
    with gzip.open(ROOT/"artifacts/kv-bridge/stops_first_entry.json.gz","rt") as f:
        stops = json.load(f)
    with gzip.open(ROOT/"artifacts/kv-key-discovery/signed-panel.json.gz","rt") as f:
        signed = json.load(f)
    reference = {(r["prompt"],r["layer"],r["group"],r["position"]):r for r in stops["rows"]}
    formats = {(r["prompt"],r["layer"],r["group"],r["position"]):r for r in signed["rows"]}
    out = []
    for pi,p in enumerate(metadata["prompts"]):
        if pi not in (0,4):
            continue
        layer = 0 if pi == 0 else 27
        name = f"layer_{layer:02d}.npz"
        path = args.old / p["id"] / name
        assert digest_file(path) == p["layer_file_sha256"][name]
        calls = run_archive(path,"qwen2",p["workload"],32768,layer,old_id=pi)
        for r in calls:
            ident = p["id"],layer,r["group"],r["position"]
            ref, fmt = reference[ident], formats[ident]
            # Archived evidence contains eight original offsets, including 0 and 63.
            for method,target in (("li","li"),("entry","first_entry")):
                ours = r["replicas"][0]["stops"][method]
                prior = ref["methods"][target]
                assert ours["levels"] == prior["levels"]
                assert ours["rows"] == prior["sampled_rows"]
            expected = fmt["methods"]["row/signed/0-1-2-3-7"]
            assert r["compressed_exact_K"]["signed_lines_B"] == expected["exact_packed_key_bytes"]
            r["historical_paid_signed_reader_B"] = expected["paid_key_bytes"]
            r["historical_lookup"] = list(ident)
            out.append(r)
    write(args.output,dict(old_manifest_hash=digest_file(ROOT/"artifacts/rekv-engineering/panel/pins/manifest.json"),
                           source_sha256=digest_file(Path(__file__)),rows=out))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    parser.add_argument("--old",type=Path,help="cross-check two archived seventh-panel prompt/layers")
    parser.add_argument("--input",type=Path)
    parser.add_argument("--model",choices=MODELS)
    parser.add_argument("--workload",choices=("pg19","ruler"))
    parser.add_argument("--nominal",choices=(16384,32768,65536),type=int)
    parser.add_argument("--layer",type=int)
    args=parser.parse_args()
    if args.old:
        historical_check(args)
    else:
        assert None not in (args.input,args.model,args.workload,args.nominal,args.layer)
        allowed = MODELS[args.model][0]
        assert args.layer in (0,(allowed-1)//2,allowed-1)
        rows = run_archive(args.input,args.model,args.workload,args.nominal,args.layer)
        write(args.output,dict(source_sha256=digest_file(Path(__file__)),
                               protocol_sha256=digest_file(Path(__file__).with_name("protocol.md")),
                               numpy=np.__version__,rows=rows))


if __name__ == "__main__":
    sys.path.insert(0,str(ROOT/"artifacts/kv-lazy-tree/head-specific/native-frontier"))
    main()
