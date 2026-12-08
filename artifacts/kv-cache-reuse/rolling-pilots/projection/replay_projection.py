"""Rebuild the append-only forest, buy actual header/row addresses, and check both native tapes."""
import argparse
import base64
import gzip
import hashlib
import heapq
import json
import math
import os
from pathlib import Path
import sys

from freeze_projection import D, LEAF, LINE, R, REVISION, SEAL, TEST_SHA, decode, digest, save_json
import numpy as np

ROW = 2 * D
LAYOUT = (0, 1, 2, 3, 7)
INDEX = Path("artifacts/kv-cache-reuse/rolling-generalization/index")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read_json_gz(path):
    with gzip.open(path) as f:
        return json.load(f)


def mask_text(mask):
    return base64.b64encode(np.packbits(mask, bitorder="little").tobytes()).decode("ascii")


def imports(repo):
    # replay_index also sets the repo-local dependency paths from its cwd.
    os.chdir(repo)
    sys.path.insert(0, str(repo / INDEX))
    global ref, up, down, sum_bounds, pos_sum, norm_bounds, inv_sqrt, exp_bounds, scores, exact_dots
    global SignedPlan, SignedCache, Paid, exact_widths
    import replay_index as ref
    from kv_cert_intervals import (up, down, sum_bounds, positive_sum_bounds as pos_sum,
        norm_bounds, _inverse_sqrt_bounds as inv_sqrt, exp_bounds, scores, iter_bf16_dots as exact_dots)
    from audit_paid_signed import Paid
    from replay_signed_prefix import SignedCache, SignedPlan
    from replay_split_prefix import exact_widths


def linear_ball(x, err, matrix):
    """Enclose the exact product when every component of row x has uncertainty err."""
    assert np.isfinite(x).all() and np.isfinite(matrix).all()
    y = x @ matrix
    d = x.shape[1]
    peak = float(np.max(np.abs(matrix)))
    magnitude = up(d * up(np.max(np.abs(x), axis=1) * peak))
    # The signed dot's reduction error is <= gamma_(2d) times the absolute
    # product sum plus a subnormal term. For d<=128, 16(d+1)u dominates it.
    unit = 2.0 ** -53
    under = (16 * d + 32) * float.fromhex("0x0.0000000000001p-1022")
    reduction = up(up(magnitude * (16 * (d + 1) * unit)) + under)
    inherited = up(up(d * peak) * err)
    yerr = up(reduction + inherited)
    assert np.isfinite(y).all() and np.isfinite(yerr).all()
    return y, yerr


def projection(x, basis):
    coordinates, err = linear_ball(x, np.zeros(len(x)), basis)
    back, berr = linear_ball(coordinates, err, basis.T)
    abs_residual = up(up(np.abs(x - back)) + berr[:, None])
    return coordinates, err, norm_bounds(abs_residual)[1]


def outward_half(x, upper):
    """Nearest conversion followed by a one-step correction on the wrong side."""
    y = np.asarray(x).astype("<f2")
    inward = y.astype("f8") < x if upper else y.astype("f8") > x
    direction = np.float16(np.inf if upper else -np.inf)
    y = np.where(inward, np.nextafter(y, direction), y).astype("<f2")
    assert np.isfinite(y).all() and np.all(y >= x if upper else y <= x)
    return y


def leaves(words, basis):
    x, e, r = projection(decode(words), basis)
    low = down(x - e[:, None]).reshape(-1, LEAF, R).min(1)
    high = up(x + e[:, None]).reshape(-1, LEAF, R).max(1)
    records = np.zeros((len(low), LINE // 2), dtype="<f2")
    records[:, :R] = outward_half(low, False)
    records[:, R:2*R] = outward_half(high, True)
    records[:, 2*R] = outward_half(r.reshape(-1, LEAF).max(1), True)
    return records


class Writer:
    """Publish records by implicit (level, index); pending left children remain in carry slots."""
    def __init__(self, basis):
        self.basis = basis
        self.streams, self.carry = [], []
        self.norm_prefix = []
        self.max_carry = 0

    def add(self, row):
        j = 0
        while True:
            if j == len(self.streams):
                self.streams.append(bytearray())
                self.carry.append(None)
            self.streams[j].extend(row.tobytes())
            left = self.carry[j]
            if left is None:
                self.carry[j] = row.copy()
                self.max_carry = max(self.max_carry, sum(v is not None for v in self.carry))
                return
            self.carry[j] = None
            merged = np.zeros(LINE // 2, dtype="<f2")
            merged[:R] = np.minimum(left[:R], row[:R])
            merged[R:2*R+1] = np.maximum(left[R:2*R+1], row[R:2*R+1])
            row, j = merged, j + 1

    def advance(self, k, v, start, end, initial):
        before = [len(s) // LINE for s in self.streams]
        for a in range(start, end, SEAL):
            for row in leaves(k[a:a+SEAL], self.basis):
                self.add(row)
            val = float(norm_bounds(decode(v[a:a+SEAL]))[1].max())
            self.norm_prefix.append(max(self.norm_prefix[-1] if self.norm_prefix else 0., val))
        after = [len(s) // LINE for s in self.streams]
        assert after == [end // (LEAF << j) for j in range(len(after))]
        diff = [v - (before[j] if j < len(before) else 0) for j, v in enumerate(after)]
        took = (end - start) * ROW
        written = sum(diff) * LINE
        internal = sum(diff[1:])
        basis_B = self.basis.size * 2
        return dict(pool=end, new_rows=end-start, new_leaves=diff[0], new_internal=internal,
            new_records_by_level=diff, resident_records_by_level=after, node_writes_B=written,
            first_leaf_record_hex=bytes(self.streams[0][:LINE]).hex(),
            last_leaf_record_hex=bytes(self.streams[0][-LINE:]).hex(),
            basis_publication_B=basis_B if initial else 0, node_plus_basis_resident_B=sum(after)*LINE+basis_B,
            standalone_input_key_read_B=took, uncached_two_child_reads_B=2*internal*LINE,
            basis_load_B_if_not_resident=basis_B, resident_basis_fused_extra_key_and_child_reads_B=0,
            fused_node_plus_new_basis_writes_B=written+(basis_B if initial else 0),
            unfused_B_with_fresh_basis_load=written+took+2*internal*LINE+basis_B+(basis_B if initial else 0),
            common_norm_f64_new_payload_B=(end-start)//SEAL*8,
            common_norm_unbuffered_write_B=(end-start)//SEAL*LINE,
            common_norm_packed_resident_B=math.ceil(len(self.norm_prefix)*8/LINE)*LINE,
            common_extra_V_read_B_if_computed_off_append=took,
            carry_cached_records=sum(v is not None for v in self.carry),
            peak_cached_carry_records=self.max_carry)


class Headers:
    """Each cache miss copies exactly one 128-B physical record; phase masks record logical requests."""
    def __init__(self, streams, blob, q):
        self.streams = streams
        bint = np.frombuffer(blob, dtype="<i2").reshape(D, R).astype("i8")
        self.basis = bint.astype("f8") * 2.0**-14
        gram_num = bint.T @ bint
        assert np.max(np.abs(gram_num)) < 2**52
        # int64 dot products and the scaled binary64 coefficients below are exact.
        c = 2*np.eye(R) - gram_num.astype("f8") * 2.0**-28
        aq, eq, self.qres = projection(q, self.basis)
        self.coeff, self.err = linear_ball(aq, eq, c)
        self.cache = [np.full((len(q), len(s)//LINE), np.nan) for s in streams]
        self.read = [np.zeros(len(s)//LINE, dtype=bool) for s in streams]
        self.phase = {p:[np.zeros_like(m) for m in self.read] for p in ("pivot","sample","audit")}

    def direct(self, h):
        low, high, rho = h[:, :R], h[:, R:2*R], h[:, 2*R]
        c = self.coeff[:, None, :]
        corner = up(np.maximum(c * low[None], c * high[None]))
        cap = sum_bounds(corner)[1]
        absc = pos_sum(np.maximum(np.abs(low), np.abs(high)))[1]
        cap = up(cap + up(self.err[:, None] * absc[None]))
        residual = up(self.qres[:, None] * rho[None])
        cap = up(cap + residual)
        scale_lo, scale_hi = inv_sqrt(D)
        return up(cap * np.where(cap >= 0, scale_hi, scale_lo))

    def fetch(self, level, ids, phase):
        self.phase[phase][level][ids] = True
        fresh = ids[~self.read[level][ids]]
        if len(fresh):
            records = np.frombuffer(self.streams[level], dtype="<f2").reshape(-1, LINE//2)
            copy = records[fresh].astype("f8")
            assert copy.shape[0] * LINE == len(fresh) * records.strides[0]
            cap = self.direct(copy)
            if level+1 < len(self.cache):
                parent = fresh // 2
                inherited = parent < self.cache[level+1].shape[1]
                parents = parent[inherited]
                assert np.all(self.read[level+1][parents])
                cap[:, inherited] = np.minimum(cap[:, inherited], self.cache[level+1][:, parents])
            self.cache[level][:, fresh] = cap
            self.read[level][fresh] = True
        return self.cache[level][:, ids]


class Keys:
    def __init__(self, words, q, m):
        self.words, self.q = words, q
        self.paid = np.zeros(len(words), dtype=bool)
        self.k = np.empty((len(words), D), dtype="f8")
        self.lo, self.hi, self.s = [np.full((len(q), len(words)), np.nan) for _ in range(3)]
        self.best = np.full(len(q), -np.inf)
        self.fetch(np.arange(m, len(words)))

    def fetch(self, ids):
        fresh = ids[~self.paid[ids]]
        if len(fresh):
            k = self.k[fresh] = decode(self.words[fresh])
            self.lo[:, fresh], self.hi[:, fresh] = scores(self.q, k)
            self.s[:, fresh] = self.q @ k.T / math.sqrt(D)
            self.best = np.maximum(self.best, self.lo[:, fresh].max(1))
            self.paid[fresh] = True


def pivot(keys, tree, roots, m):
    for head in range(len(keys.q)):
        queue = []
        def push(level, ids):
            values = tree.fetch(level, np.asarray(ids, dtype=int), "pivot")[head]
            for i, u in zip(ids, values):
                heapq.heappush(queue, (-float(u), level, i))
        for start, width in roots:
            push((width//LEAF).bit_length()-1, [start//width])
        while queue and -queue[0][0] > keys.best[head]:
            _, level, i = heapq.heappop(queue)
            if level:
                push(level-1, [2*i, 2*i+1])
            else:
                keys.fetch(np.arange(i*LEAF, (i+1)*LEAF))
    winners, tied = [], 0
    for h in range(len(keys.q)):
        candidates = np.flatnonzero(keys.paid & (keys.hi[h] >= keys.best[h]))
        assert len(candidates)
        if len(candidates) == 1:
            winner = int(candidates[0])
        else:
            dots = np.concatenate([b[0] for _, b in exact_dots(keys.q[h:h+1], keys.k[candidates])])
            winner = int(candidates[np.argmax(dots)])
            tied += len(candidates)
        winners.append(winner)
    return winners, keys.paid[:m].copy(), tied


def sample(tree, roots, seed, m, stages, pivot_lo):
    clock = ref.ClockForest(roots, seed)
    todo = {}
    for start, size in roots:
        todo.setdefault(size, []).append((start, size))
    leaves_p = np.full(m//LEAF, np.nan)
    proposed = np.zeros(m, dtype=bool)
    u = np.ones(m)
    width = max(todo)
    while width:
        nodes = todo.pop(width, [])
        if nodes:
            starts = np.fromiter((n[0] for n in nodes), dtype="i8", count=len(nodes))
            mark = np.fromiter((-math.expm1(-clock.clock[n]) for n in nodes), dtype="f8", count=len(nodes))
            if width >= LEAF:
                ids = starts // width
                cap = tree.fetch((width//LEAF).bit_length()-1, ids, "sample")
                shifted = np.minimum(0., up(cap - pivot_lo[:, None]))
                prob = np.minimum(1., up(exp_bounds(shifted, shifted)[1] / ref.GRID[stages, None])).max(0)
                if width == LEAF:
                    leaves_p[ids] = prob
            else:
                prob = leaves_p[starts // LEAF]
            assert np.isfinite(prob).all()
            accepted = mark <= prob
            if width == 1:
                u[starts[accepted]] = mark[accepted]
                proposed[starts[accepted]] = True
            else:
                child = todo.setdefault(width//2, [])
                for ii in np.flatnonzero(accepted):
                    child.extend(clock.children(nodes[ii]))
        width //= 2
    return proposed, u, len(clock.clock), leaves_p


def physical_signed(words, q, m, marks, stages, expected):
    plan = SignedPlan.encode(words[:m])
    ex = ((words[:m] >> 7) & 255).astype("u1")
    cache = SignedCache.encode(words[:m], exact_widths(ex, LAYOUT, "row"), plan, LAYOUT, "row")
    reader = Paid(cache, LAYOUT, q, decode(words[m:]))
    shift = reader.pivot()
    after_pivot = reader.bytes
    events, heavy = reader.entry_and_heavy(marks, stages, shift)
    hashes = transcript(events, heavy)
    assert hashes == expected
    assert np.array_equal(reader.prefix[reader.level == 7], words[:m][reader.level == 7])
    full = len(cache.stream) + len(cache.metadata) + (len(words)-m)*ROW
    return (dict(total_K_B=reader.bytes, full_K_B=full, after_pivot_B=after_pivot, fixed_K_B=reader.fixed,
        directory_B=len(cache.metadata), tail_B=(len(words)-m)*ROW, transcript=hashes,
        line_counts_by_next_stage={str(a):int(b.loaded.sum()) for a,b in reader.bands.items()}),
        {str(a):mask_text(b.loaded) for a,b in reader.bands.items()},
        dict(raw=plan.raw_pages, head=plan.bytes_by_page))


def transcript(events, heavy):
    return dict(first_entry_sha256=sha(events.astype("<u2").tobytes()),
        heavy_sha256=sha(heavy.tobytes()), union_sha256=sha((events < len(ref.GRID)).any(0).tobytes()))


def stats(x):
    return dict(zip(("min","median","p95","max"), map(float, np.quantile(x, [0., .5, .95, 1.]))))


def run_query(writer, basis_blob, q, words, value_words, row):
    m, n = row["m"], row["n"]
    words = words[:n]
    roots = ref.dyadic_roots(m)
    ident = tuple(row[k] for k in ("model","workload","nominal","layer","group","position"))
    seed = ref.seed_for(ident, 0)
    tree = Headers(writer.streams, basis_blob, q)
    keys = Keys(words, q, m)
    winners, piv, ties = pivot(keys, tree, roots, m)
    win = (np.arange(len(q)), winners)
    funded = keys.s[win]
    primary = row["replicas"][0]
    assert not primary["stops"]["entry"]["fallback"]
    stages = np.array(primary["stops"]["entry"]["levels"])
    proposed, acquired_u, generated, leaf_p = sample(tree, roots, seed, m, stages, keys.lo[win])
    keys.fetch(np.flatnonzero(proposed))
    # Make all scoring decisions and seal the address receipt before looking at dense controls.
    pool_paid = keys.paid[:m].copy()
    count = lambda mask: int(np.count_nonzero(mask))
    counts = {p:sum(map(count,tree.phase[p])) for p in ("pivot","sample")}
    hB = sum(map(count,tree.read)) * LINE
    weights = np.zeros((len(q), n))
    weights[:,m:] = np.exp(keys.s[:,m:] - funded[:, None])
    ids = np.flatnonzero(proposed)
    weights[:,ids] = np.exp(keys.s[:,ids] - funded[:, None])
    events = np.full((len(q), m), len(ref.GRID), dtype="<u2")
    first = np.searchsorted(-ref.GRID, -weights[:,ids] / acquired_u[ids], side="left")
    events[:,ids] = np.where(first <= stages[:,None], first, len(ref.GRID))
    heavy = weights[:,:m] >= ref.GRID[stages,None]
    hits = (events < len(ref.GRID)).any(0)
    hashes = transcript(events, heavy)
    checked = row["tree"]["box_paid_pivot"]["addressed_clock"]
    expected = dict(first_entry_sha256=checked["first_entry_sha256"],heavy_sha256=checked["exact_heavy_sha256"],
                    union_sha256=primary["stops"]["entry"]["union_sha256"])
    assert hashes == expected
    marks = ref.ClockForest(roots, seed).complete(m)
    assert sha(marks.astype("<f8").tobytes()) == primary["shared_mark_sha256"]
    assert np.array_equal(acquired_u[ids], marks[ids])
    # Only hit or tail values can contribute at or before the attained entry stop.
    val_ids = np.r_[np.flatnonzero(hits), np.arange(m,n)]
    vals = np.zeros((n,D))
    vals[val_ids] = decode(value_words[val_ids])
    v2 = np.einsum("ij,ij->i",vals,vals)
    reproduced = [ref.stop_one(w,vals,v2,m,acquired_u,writer.norm_prefix[-1])["entry"] for w in weights]
    assert reproduced == stages.tolist()
    dense = q @ decode(words).T / math.sqrt(D)
    assert np.array_equal(funded, dense.max(1))
    assert np.allclose(keys.s[:,keys.paid], dense[:,keys.paid], rtol=0., atol=1e-12)
    paid, paid_line_mask, signed = physical_signed(words, q, m, marks, stages, hashes)
    assert paid["full_K_B"] == row["compressed_exact_K"]["signed_lines_B"]
    assert count(hits) == primary["stops"]["entry"]["rows"]
    basis_B, tail_B = len(basis_blob), (n-m)*ROW
    raw = int(count(pool_paid)*ROW + tail_B + basis_B + hB)
    signed_reveal = ref.key_bill(pool_paid,n-m,signed)
    granted_headers_B = counts["sample"]*LINE
    grant_budget = (paid["total_K_B"]-1-basis_B-granted_headers_B-tail_B)//ROW-count(hits)
    trace = dict(pool=m, pivot_rows=mask_text(piv), proposed_rows=mask_text(proposed),
        true_rows=mask_text(hits), header_level_lengths=[len(a) for a in tree.read],
        pivot_header_masks=[mask_text(a) for a in tree.phase["pivot"]],
        sample_header_masks=[mask_text(a) for a in tree.phase["sample"]], paid_signed_masks=paid_line_mask)
    # These full-forest reads are separate audit witnesses and never enter the query path.
    true_upper = scores(q, decode(words[:m]))[1]
    actual = None
    for level in reversed(range(len(tree.cache))):
        num = tree.cache[level].shape[1]
        allcaps = tree.fetch(level, np.arange(num), "audit")
        width = LEAF << level
        top = true_upper[:,:num*width].reshape(len(q),num,width).max(2)
        assert np.all(allcaps >= top)
        if level == 0:
            actual = allcaps
    truth = dense[:,:m].reshape(len(q),-1,LEAF).max(2)
    slack = actual - truth
    all_shifted = np.minimum(0.,up(actual-keys.lo[win][:,None]))
    p = np.minimum(1.,up(exp_bounds(all_shifted,all_shifted)[1]/ref.GRID[stages,None])).max(0)
    assert np.array_equal(proposed, marks <= np.repeat(p, LEAF))
    assert np.array_equal(leaf_p[np.isfinite(leaf_p)], p[np.isfinite(leaf_p)])
    oracle = row["tree"]["live_leaf_max_free_pivot"]
    return dict(identity=ident, offset=row["offset"], position=row["position"], pool=m, tail=n-m,
        shared_mark_sha256=primary["shared_mark_sha256"], stops=reproduced,
        thresholds=ref.GRID[stages].tolist(), funded_nominal_shift=funded.tolist(),
        funded_shift_lower=keys.lo[win].tolist(), common_published_V_norm=writer.norm_prefix[-1], transcript=hashes,
        exact_funded_pivot_binary64_equal=True, funded_pivot_winner_ids=winners, exact_tie_work_rows=ties,
        all_nodes_bound_exact_score_upper=True, exact_rows=count(hits), dense_fallback=False,
        sample_rows=count(proposed), false_proposals=count(proposed & ~hits),
        pivot_rows=count(piv), pivot_and_sample_rows=count(piv & proposed), union_pool_rows=count(pool_paid),
        addressed_clock_states=generated, pivot_headers=counts["pivot"], sample_headers=counts["sample"],
        distinct_headers=hB//LINE, distinct_header_B=hB, basis_read_B=basis_B,
        raw_pool_reveal_B=count(pool_paid)*ROW, tail_B=tail_B, charged_raw_K_B=raw,
        full_signed_random_reveal_breakdown=signed_reveal,
        charged_signed_random_reveal_K_B=hB+basis_B+signed_reveal["signed_lines_B"],
        paid_signed=paid, charged_raw_minus_paid_B=raw-paid["total_K_B"],
        strict_primary_pass=raw<paid["total_K_B"], common_hit_and_tail_values_B=len(val_ids)*ROW,
        common_norm_query_B=LINE, implicit_ID_B=0, grants=dict(
            pivot_supplied_sample_header_B=granted_headers_B,
            pivot_supplied_raw_including_basis_headers_tail_B=basis_B+granted_headers_B+count(proposed)*ROW+tail_B,
            extra_false_rows_for_strict_win_given_pivot_and_pilot_headers=grant_budget,
            raw_reveals_and_tail_alone_B=count(proposed)*ROW+tail_B,
            true_live_leaf_max_and_free_pivot_proposed_rows=oracle["proposed"]),
        effective_leaf_slack_logits=stats(slack.ravel()),
        per_head_median_slack_logits=np.median(slack,axis=1).tolist(),
        query_residual_norm_fraction=(tree.qres / np.linalg.norm(q,axis=1)).tolist(),
        cutoff_one_pool_rows=int(LEAF*np.sum(p==1.)), fixed_level_redraw_expected_proposed=float(LEAF*p.sum()),
        leaf_zero_example=dict(actual_logit_cap_head0=float(actual[0,0]), true_leaf_max_head0=float(truth[0,0]),
            radius_from_header=float(np.frombuffer(writer.streams[0],dtype="<f2",count=LINE//2)[2*R]),
            group_cutoff=float(p[0]), proposed=count(proposed[:LEAF]), hits=count(hits[:LEAF]))), trace


def run(repo, raw, freeze_dir, output):
    imports(repo)
    frozen = json.loads((freeze_dir / "freeze.json").read_bytes())
    assert frozen["revision"] == REVISION and frozen["test_raw_sha256"] == digest(raw) == TEST_SHA
    assert digest(freeze_dir/"protocol.md")==frozen["protocol_sha256"] and digest(freeze_dir/"basis.i16")==frozen["basis_sha256"]
    assert digest(Path(__file__).with_name("freeze_projection.py")) == frozen["fit_source_sha256"]
    basis_blob = (freeze_dir / "basis.i16").read_bytes()
    assert len(basis_blob) == frozen["basis_B"]
    b = np.frombuffer(basis_blob, dtype="<i2").reshape(D,R).astype("f8") * 2.0**-14
    manifest = json.loads(raw.with_name("manifest.json").read_bytes())
    assert manifest["source_utf8_sha256"] == "30bd8b5ca13be6439e231389f94f4d2d7fdf3b15cf0b0202842cee38c5f17260"
    ledger = repo / INDEX / "rows/smollm3/pg19-65536/layer_17.json.gz"
    paid_last = repo / INDEX / "paid_signed/smollm3-pg19-65536.json.gz"
    margin = repo / INDEX / "margin/smollm3-pg19-65536.json.gz"
    rows = read_json_gz(ledger)["rows"]
    assert all(r["input_sha256"] == TEST_SHA for r in rows)
    with np.load(raw,allow_pickle=False) as z:
        positions = z["query_positions"]
        q = decode(z["q"][[0,-1],:4])
        k = z["k"][:,0].copy()
        v = z["v"][:,0].copy()
    assert len(positions)==384 and [rows[0]["position"],rows[1]["position"]]==positions[[0,-1]].tolist()
    pools = ((positions+1-64)//SEAL)*SEAL
    steps = np.unique(pools).tolist()
    assert len(steps)==4 and steps==list(range(rows[0]["m"],rows[1]["m"]+1,SEAL))
    writer = Writer(b)
    receipts, queries, traces = [], [], {}
    left = 0
    for step, target in enumerate(steps):
        fact = writer.advance(k,v,left,target,step==0)
        fact["offset"] = int(np.flatnonzero(pools==target)[0])
        fact["position"] = int(positions[fact["offset"]])
        fact["phase"] = "cold" if step==0 else f"seal {step}"
        receipts.append(fact)
        left = target
        if step in (0,3):
            j = int(step==3)
            print("Replaying",fact["phase"],target,flush=True)
            query, tr = run_query(writer,basis_blob,q[j],k,v,rows[j])
            queries.append(query)
            traces[str(rows[j]["offset"])] = tr
            print("Replayed",fact["phase"],query["sample_rows"],query["charged_raw_K_B"],query["paid_signed"]["total_K_B"],flush=True)
    prior = read_json_gz(paid_last)
    assert prior["source_receipt_sha256"]==digest(ledger)
    assert queries[-1]["paid_signed"]["total_K_B"]==prior["paid_signed_K_B"]==4534272
    old = read_json_gz(margin)["cases"]["paid/actual_chronological_headers"]
    assert old["extra_candidate_rows_available"]==996
    output.mkdir(parents=True,exist_ok=True)
    trace_file = output / "address-masks.json.gz"
    trace_file.write_bytes(gzip.compress((json.dumps(traces,separators=(",",":"),sort_keys=True)+"\n").encode(),mtime=0))
    result = dict(freeze_sha256=digest(freeze_dir/"freeze.json"), protocol_sha256=frozen["protocol_sha256"],
        basis_sha256=frozen["basis_sha256"], source_sha256=digest(Path(__file__)), revision=REVISION,
        raw_sha256=TEST_SHA,native_tape_receipt_sha256=digest(ledger),physical_last_receipt_sha256=digest(paid_last),
        old_margin_receipt_sha256=digest(margin), prior_four_line_header_granted_pivot_margin=old,
        aggregate_gate_pass=all(r["strict_primary_pass"] for r in queries), final_level_stream_sha256=[sha(s) for s in writer.streams],
        common_norm_prefix_sha256=sha(np.asarray(writer.norm_prefix,dtype="<f8").tobytes()),
        address_masks_sha256=digest(trace_file), address_bit_order="little-endian bit within byte; base64 packed Boolean masks",
        writer=receipts, queries=queries)
    save_json(output/"projection-receipt.json",result)


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("repo","raw","freeze_dir","output"):
        parser.add_argument(arg,type=Path)
    args=parser.parse_args()
    run(*(p.resolve() for p in (args.repo,args.raw,args.freeze_dir,args.output)))
