"""Check post-issuance K3 reads, caps and native masses. Run at repo root."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from contextlib import contextmanager
from copy import deepcopy
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from unittest.mock import patch
import gzip
import json
import math
import sys

import numpy as np

T = 1 << 40
CASE = "pg19-65536"
SOURCE = "539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495"
BANK = "faffe6d44870f29ae52a3e50f2e0f6afd1d80d7b5ae8911a44e8b3e4b855588f"
REVISION = "b0a0630c49056842e753ee05392e8d223f44408c384d04b73088d37a7683aa6a"
PREVIOUS = "41a412702874a85784f5238ea1ed7aaacf837f197acf40e9b8fa41b1bfb21add"
WALK = "630461ec1deb3984bf37a70e7e16577a2baa07135ef394c986946431d0317146"


def digest(data):
    return sha256(data).hexdigest()


def line(n):
    return 128*((int(n)+127)//128)


def up(x):
    a = float(x)
    return math.nextafter(a, math.inf) if F(a) < x else a


def integers(words):
    # Direct BF16 field decoding. Each panel matrix has one exact binary scale.
    u = words.astype("i8")
    e = (u >> 7) & 255
    assert e.max() < 255
    mant = (u & 127) + 128*(e != 0)
    power = np.maximum(e, 1) - 134
    s = int(power[mant != 0].min())
    bits = np.where(mant == 0, 0, power-s)
    assert 0 <= bits.min() <= bits.max() <= 54
    return np.where(u >> 15, -mant, mant) << bits, s


def native(qw, kw, m):
    """Compute exact integer dots, then enclose exp independently of MPFR."""
    q, sq = integers(qw)
    k, sk = integers(kw)
    peak = abs(k).max(axis=0)
    assert all(sum(abs(int(a))*int(b) for a, b in zip(h, peak)) < 2**62 for h in q)
    # The absolute-sum check also protects any partial sum and the shifted dot.
    dot = q @ k.T
    top = np.maximum(dot[:, 0], dot[:, m:].max(axis=1))
    scale = sk+sq
    assert scale >= -200
    root = math.isqrt(128 << 400)
    den = Decimal(root), Decimal(root+1)
    dn = Context(prec=46, rounding=ROUND_FLOOR)
    ux = Context(prec=46, rounding=ROUND_CEILING)
    near = Context(prec=46)
    low, high = np.empty(dot.shape), np.empty(dot.shape)
    for i, d in enumerate((dot-top[:, None]).flat):
        if not d:
            low.flat[i] = high.flat[i] = 1.
            continue
        numerator = Decimal(int(d) << (scale+200))
        # Directed arguments. Decimal exp rounds to nearest, widened both ways.
        a = near.next_minus(near.exp(dn.divide(numerator, den[int(d > 0)])))
        b = near.next_plus(near.exp(ux.divide(numerator, den[int(d < 0)])))
        lo, hi = float(a), float(b)
        if Decimal.from_float(lo) > a:
            lo = math.nextafter(lo, -math.inf)
        if Decimal.from_float(hi) < b:
            hi = math.nextafter(hi, math.inf)
        assert lo > 0 and math.nextafter(lo, math.inf) == hi
        low.flat[i], high.flat[i] = lo, hi
    return low, high, dot.astype(object) << (266+scale), top.astype(object) << (266+scale)


@contextmanager
def trace():
    """Observe every source gather inside the live line buffers."""
    import bounds
    take, codes = bounds.LineBuffer.take, bounds.Access.codes
    source_metadata = bounds.Access.metadata
    fetched, requests, decoded, metadata = defaultdict(list), Counter(), [[], []], Counter()

    def record(access, phase):
        result = source_metadata(access, phase)
        metadata[access] += 1
        base, template, rails, balls, nodes = result[:5]
        m, w = access.m, access.width
        assert (base.nbytes, template.nbytes) == (33024, 2688)
        assert (rails.nbytes, balls.nbytes, nodes.nbytes) == (4*m, m//32, 16*m//w)
        return result

    class Probe(np.ndarray):
        def __getitem__(self, index):
            assert isinstance(index, np.ndarray) and index.ndim == 1
            fetched[self.buffer].extend(map(int, index))
            return np.asarray(super().__getitem__(index))

    def observe(buf, source, ids):
        a = source.view(Probe)
        a.buffer = buf
        requests[buf] += len(ids)
        result = take(buf, a, ids)
        assert np.array_equal(result, source[ids])
        return result

    def rows(access, stage, ids):
        decoded[stage].extend(map(int, ids))
        return codes(access, stage, ids)

    def check(run, t):
        a = run.access
        assert metadata[a] == 1
        k, v, p, r = a.key_buffer, a.value_buffer, *a.prefix_buffers
        for buf in (k, v, p, r):
            assert len(set(fetched[buf])) == len(fetched[buf])
        for j, buf in enumerate((p, r)):
            assert set(fetched[buf]) == {i//4 for i in decoded[j]}
        assert t["key_requests"] == requests[k] and t["value_requests"] == requests[v]
        assert t["code_requests"] == list(map(len, decoded)) == [requests[p], requests[r]]
        assert t["code_rows"] == [len(set(x)) for x in decoded]
        groups = (fetched[k], fetched[v], *decoded, fetched[p], fetched[r])
        names = "K_rows V_rows code_1_rows code_2_rows code_1_lines code_2_lines".split()
        assert t["address_sha256"] == {name: digest(np.array(sorted(set(ids)), "<u8").tobytes())
                                        for name, ids in zip(names, groups)}
        assert t["key_rows"] == len(fetched[k]) and t["value_rows"] == len(fetched[v])
        m, w = run.m, run.width
        terms = dict(descriptor=128, shared_bank=33024, phase=2688, rails=4*m,
                     balls=line(m//32), nodes=line(16*m//w), raw_keys=256*len(fetched[k]),
                     prefix_1=128*len(fetched[p]), prefix_2=128*len(fetched[r]))
        assert t["K_terms_B"] == terms and t["K_B"] == sum(terms.values())
        assert t["V_B"] == 256*len(fetched[v]) and t["norm_B"] == 128
        assert t["joint_B"] == t["K_B"] + t["V_B"]
        touched = {i//w for i in fetched[k] if i < m} | {i*4//w for i in fetched[p]+fetched[r]}
        return set(fetched[k]), [set(d) for d in decoded], m//w-len(touched)

    with (patch.object(bounds.LineBuffer, "take", observe),
          patch.object(bounds.Access, "codes", rows),
          patch.object(bounds.Access, "metadata", record)):
        yield check


def charge(cap, price):
    # Scalar reconstruction with a separate exact-product inequality.
    p = math.nextafter(float(cap)*price, math.inf)
    t = T+1 if p > T else math.ceil(p)
    if t <= T:
        a, b = float(cap).as_integer_ratio()
        c, d = price.as_integer_ratio()
        assert t*b*d >= a*c
    return t


def oracle(lo, hi, known, pool, prefix, offset):
    """Give the diagnostic the entire population for free. Optimize extra raw reads."""
    def units(x):
        a, d = float(x).as_integer_ratio()
        return a << (1075-d.bit_length())

    def required(gains, debt):
        left = debt
        if left <= 0:
            return 0
        for i, x in enumerate(sorted(gains, reverse=True), 1):
            left -= x
            if left <= 0:
                return i
        raise AssertionError("all rows must suffice")

    dual, primal = ((16, 1), (4, 1)) if offset == 127 else ((1, 0), (1, 0))
    gains, debt, prices = [], [], []
    for a, b in zip(lo, hi):
        x = [39*units(z) for z in a[pool]]
        y = [units(z) for z in b[pool]]
        gains.append([i+j for i, j in zip(x, y)])
        debt.append(sum(x) - sum(units(z) for z in b[sorted(known)]))
        prices.append(y)

    single = [required(g, d) for g, d in zip(gains, debt)]
    combined = [dual[0]*a+dual[1]*b for a, b in zip(*gains[:2])]
    demand = dual[0]*debt[0]+dual[1]*debt[1]
    k = required(combined, demand)
    assert k >= max(single) > 0
    gap = demand - sum(sorted(combined, reverse=True)[:k-1])
    assert gap > 0

    available = set.intersection(*({i//4 for i in mask} for mask in prefix))
    eligible = [j for j, i in enumerate(pool) if i//4 in available]
    order = sorted(eligible, key=lambda j: (-(primal[0]*prices[0][j]+primal[1]*prices[1][j]), pool[j]))
    chosen = sorted(pool[j] for j in order[:k])
    assert len(chosen) == k
    added = set(chosen)
    closed = sorted(set(pool)-added)
    opened = sorted(known | added)
    caps = []
    for a, b in zip(lo, hi):
        u = sum(units(z) for z in b[closed])
        x = sum(units(z) for z in a[opened])
        assert 39*u <= x
        caps.append(up(F(u, u+x)))
    return dict(per_head_lower_bounds=single, dual=[*dual, 0, 0], primal=[*primal, 0, 0],
                dual_deficit_at_one_less=str(F(gap, 1 << 1074)),
                eligible=len(eligible), extra_K_rows=k, extra_K_B=256*k,
                rows_sha256=digest(np.asarray(chosen, "<u8").tobytes()), upper=caps)


def payload(n, m, r):
    """Raw K plus at least one line at each depth per four sealed nonsink rows."""
    a = n-m+1
    assert a <= r <= n
    return 256*r + 256*((r-a+3)//4)


def replay(run, before, after, bought, note, row, truth):
    import inputs
    old, prefix, initial_skips = before
    final, codes, skipped = after
    assert old <= final and skipped == row["whole_skips"]
    assert {0, *range(run.m, run.n)} <= old and len(final) == row["original_rows"]
    lo, hi, dot, origin = truth
    assert np.array_equal(run.origins, origin)
    lower, _ = inputs.prior.enclose_weights(dot, origin)
    assert np.all(lower <= lo)
    n, w = run.n, run.width
    pool = sorted(set(range(n))-old)
    assert np.all(hi[:, pool] <= run.b.hi[:, np.asarray(pool)//w])
    price = [float.fromhex(a) for a in note["price_hex"]]
    paid = [sum(map(F, x[sorted(old)])) for x in lower]
    assert price == [up(39*T/x) for x in paid]
    counts = np.bincount(np.asarray(pool)//w, minlength=run.m//w)
    observed = []
    for h in range(4):
        u = sum(F(float(x))*int(k) for k, x in zip(counts, run.b.hi[h], strict=True))
        assert up(u/(u+paid[h])) == run.log["k3"]["upper"][h]
        original = sum(map(F, hi[h, pool]))
        retained = sum(map(F, lo[h, sorted(old)]))
        assert original <= u and retained >= paid[h]
        observed.append(up(original/(original+retained)))
    free_control = oracle(lo, hi, old, pool, prefix, row["offset"])
    assert 0 < free_control["extra_K_rows"] <= len(final-old)
    assert free_control["extra_K_B"] <= row["extra_K_B"]
    assert initial_skips == run.log["regions_without_prefix"]
    budget = [T-1]*4
    share = (T-1)//len(pool)
    costs = {i: [charge(run.b.hi[h, i//w], price[h]) for h in range(4)] for i in pool}
    stages, absent = [], set()

    def accept(i):
        absent.add(i)
        for h, x in enumerate(costs[i]):
            budget[h] -= x
            assert budget[h] >= 0

    for j in range(2):
        cheap = [i for i in pool if max(costs[i]) <= share]
        for i in cheap:
            accept(i)
        stages.append(len(cheap))
        pool = [i for i in pool if i not in absent]
        t, ids, caps = bought[j]
        assert t == j and pool == ids.tolist() and prefix[j] | set(pool) == codes[j]
        assert np.all(hi[:, ids] <= caps)
        for i, vec in zip(pool, caps.T, strict=True):
            costs[i] = [min(c, charge(u, p)) for c, u, p in zip(costs[i], vec, price)]

    selected = 0
    for i in sorted(pool, key=lambda i: (max(costs[i]), i)):
        if any(x > y for x, y in zip(costs[i], budget)):
            break
        accept(i)
        selected += 1
    stages.append(selected)
    assert stages == row["stage_skips"] and absent == set(range(n))-final
    assert len(absent) == row["unopened"] and len(final-old) == row["extra_rows"]
    ticks = [T-1-b for b in budget]
    assert ticks == row["ticks"]
    for h, (x, t) in enumerate(zip(paid, ticks)):
        unseen = x*t/(39*T)
        gain = sum(map(F, lower[h, sorted(final-old)]))
        assert up(unseen/(x+gain+unseen)) == row["upper"][h]
        u = sum(map(F, hi[h, sorted(absent)]))
        a = sum(map(F, lo[h, sorted(final)]))
        assert u <= unseen and x+gain <= a
        assert up(u/(a+u)) == row["observed"][h]
        assert F(row["observed"][h]) <= F(row["upper"][h]) <= F(1, 40)
    return dict(before_rows=len(old), before_whole_skips=initial_skips,
                before_observed=observed, free_oracle=free_control,
                prefix_only=len(absent & codes[0]),
                unopened=len(absent), whole_skips=skipped, ticks=ticks,
                K_B=row["K_B"], extra_K_B=row["extra_K_B"], upper=row["upper"],
                observed=row["observed"], original_K_hash=row["raw_digest"],
                output_sha256=row["output_sha256"])


def pilots(args):
    import dyadic_index
    import issue
    import mass_walk
    source = args.raw/CASE/"layer_17.npz"
    assert digest(source.read_bytes()) == SOURCE
    with np.load(source, allow_pickle=False) as f:
        q, k, v = f["q"][:, :4], f["k"][:, 0], f["v"][:, 0]
        assert np.array_equal(f["query_positions"], np.arange(65088, 65472))
    phases = (65088, 65215, 65343, 65471)
    store = dyadic_index.Writer(len(k), (args.pack/"prefill-bank.bin").read_bytes(), phases)
    result = {}
    for j in (127, 255):
        n = 65089+j
        if not store.n:
            store.append(k[:65089], v[:65089])
        while store.n < n:
            i = store.n
            store.append(k[i:i+1], v[i:i+1])
        assert (store.m, store.width, store.page) == (n-64, 8, 128)
        truth = native(q[j], k[:n], store.m)
        with trace() as check:
            query = (q[j].astype("<u4") << 16).view("<f4").astype(float)
            run = issue.Run(store, query, n-1, 2026121117+n-65216)
            log = deepcopy(run.log)
            assert log["issued"] and not log["k3"]["passed"]
            assert log == json.loads((args.pack/"evidence"/f"{CASE}-{j}.json").read_bytes())["reader"]
            first = check(run, log["traffic"])
            refine, bought = run.b.refine, []

            def watch(ids, stage, previous=None):
                wire, a, b = refine(ids, stage, previous)
                bought.append((stage, ids.copy(), b.copy()))
                return wire, a, b

            with patch.object(run.b, "refine", watch):
                row, note = mass_walk.entry(run, store, args.mpfr, 65536, j)
            second = check(run, note["traffic"])
            assert log == run.log and digest(run.output.tobytes()) == log["output_sha256"]
            assert log["random"] == run.tape.receipt()
            for key in ("value_requests", "value_rows", "V_B", "norm_B"):
                assert note["traffic"][key] == log["traffic"][key]
        expected = args.mass/f"{CASE}-65536-{j}-mass.json"
        assert json.loads(expected.read_bytes()) == dict(row=row, detail=note, bank=BANK, source=SOURCE)
        assert len(bought) == 2 and row["reason"] == "refined"
        result[str(j)] = replay(run, first, second, bought, note, row, truth)
    return result


def fixtures(pack):
    import dyadic_index
    import issue
    import ordinary
    assert ordinary.TICKS == T and ordinary.MAX_POOL == 2**20
    # Include the exact rounding boundary, tiny products and overflow.
    tiny = math.ulp(0.)
    cap = np.tile([0., tiny, .5, 1., T-1., float(T), 1e308, math.inf], (4, 1))
    prices = np.array([1., 2., tiny, 1e308])
    res = ordinary.ticks(cap, prices)
    for a, p, v in zip(cap, prices, res):
        assert [charge(x, float(p)) for x in a] == v.tolist()
    assert res[0, -4:].tolist() == [T, T+1, T+1, T+1]
    assert F(.025) > F(1, 40) > F(up(F(T-1, 40*T-1)))
    costs = np.array([[3, 3, 3], [2, 2, 2], [1, 3, 3], [3, 1, 1]], "i8")
    assert ordinary.ranked(costs, np.array([6, 4, 4, 4])).tolist() == [True, True, False]
    saturated = np.full((4, 2**20), T+1, "i8")
    assert (T+1)*2**20 < 2**61 and not ordinary.ranked(saturated, np.full(4, T-1)).any()

    def make(n, q0):
        phase = 65471
        w = dyadic_index.Writer(n, (pack/"prefill-bank.bin").read_bytes(), (phase,))
        q = np.zeros((4, 128))
        q[:, 0] = q0
        k = np.zeros((n, 128), "<u2")
        v = np.full_like(k, 0x3f80)
        if n >= 192:
            k[1:n-64, 0] = 0xbf80
            v[1:n-64, 0] = 0
        w.append(k, v)
        return issue.Run(w, q, phase, 10)

    short = []
    for n in (1, 191, 192):
        run = make(n, 0.)
        note = ordinary.certify(run)
        assert note["whole_skips"] == note["unopened"] == 0
        assert note["reason"] == ("primary dense" if n < 192 else "initial")
        if n < 192:
            assert run.width == run.m == run.log["regions"] == 0
        else:
            assert run.width == 4 and run.m == 128 and run.log["regions"] == 32
        assert note["traffic"]["K_B"] >= n*256 and note["extra_K_B"] == 0
        short.append([n, run.width, note["reason"]])

    initial = make(192, 128.)
    assert initial.log["issued"]
    note = ordinary.certify(initial)
    assert note["reason"] == "initial" and note["unopened"] > 0 and note["whole_skips"] == 31
    assert note["extra_K_B"] == 0

    with trace() as check:
        run = make(1088, 0.)
        assert run.log["issued"] and not run.log["k3"]["passed"]
        old, _, _ = check(run, run.log["traffic"])
        note = ordinary.certify(run)
        keys, prefixes, skips = check(run, note["traffic"])
        assert note["reason"] == "refined" and note["whole_skips"] == skips == 0
        assert note["unopened"] == 26 and set(range(run.n))-keys <= prefixes[1]
        assert all(F(26, run.n) <= F(x) <= F(1, 40) for x in note["upper"])
        bill = note["traffic"]
        lower = payload(run.n, run.m, len(keys))
        assert 40*len(keys) >= 39*run.n
        assert bill["K_B"] >= lower >= 248*run.n + 64*(run.m-1) > 256*run.n
        flat = dict(initial_missing=run.n-len(old), final_missing=26, whole_skips=skips,
                    payload_floor_B=lower,
                    upper=note["upper"][0], K_B=note["traffic"]["K_B"], dense_K_B=run.n*256)

    # A late arithmetic failure after both fine reads and additional K purchases.
    with trace() as check:
        run = make(192, 32.)
        start = deepcopy(run.log)
        first, _, _ = check(run, start["traffic"])
        base = ordinary.raw_lower

        def fail(r, ids):
            values = base(r, ids)
            if len(r.access.key_rows) > len(first):
                raise ArithmeticError("forced after gains")
            return values

        with patch.object(ordinary, "raw_lower", fail):
            note = ordinary.certify(run)
        final, codes, whole = check(run, note["traffic"])
        assert note["reason"] == "mass scan" and note["why"] == "forced after gains"
        assert run.log == start and note["upper"] == [0.]*4 and note["unopened"] == whole == 0
        assert set(range(run.n)) == final and note["extra_K_rows"] == run.n-len(first)
        assert note["traffic"]["V_B"] == start["traffic"]["V_B"]
        assert all(codes) and note["traffic"]["K_B"] > run.n*256
        scan = dict(start_K_B=start["traffic"]["K_B"], final_K_B=note["traffic"]["K_B"],
                    dense_K_B=run.n*256, extra_K_rows=note["extra_K_rows"])

    run = make(192, 32.)
    with patch.object(ordinary, "MAX_POOL", 127):
        note = ordinary.certify(run)
    assert note["reason"] == "mass scan" and note["why"] == "ordinary-mass array range"
    assert note["extra_K_B"] == note["extra_K_rows"]*256
    return dict(short=short, flat=flat, forced_late_scan=scan, max_tick_sum=(T+1)*2**20,
                high_water=up(F(T-1, 40*T-1)), saturating_products=res.tolist())


def publication(meta, first, last):
    """A closed-form reconstruction for the seven measured append geometries."""
    a = meta["dyadic"]
    k, m, n = first["pool"], last["pool"], last["visible"]
    phases = 12 if meta["case"] == "nested" else 4
    bank = 33024 + phases*2688
    count = 1+(m-k)//128
    assert a["seals"] == count and not a["reindexed_at"]
    w = 4 if m < 16384 else 8
    nodes = phases*(16*m//w)
    merge = phases*(16*16256//4) if k < 16384 <= m else 0
    assert a["old_node_merge_B"] == merge and a["merged_at"] == ([16384] if merge else [])
    # Each seal after the first writes one ball line. Continuation lines need a read.
    dirty = sum(i%32 != 0 for i in range(k//128, m//128))
    reads = count*bank + (count-1+dirty)*128 + merge
    writes = bank + count*128 + 68*m + line(k//32) + (count-1)*128 + nodes + merge
    resident = bank + 128 + 68*m + line(m//32) + nodes
    assert a["index_read_B"] == reads and a["index_write_B"] == writes
    assert a["raw_K_append_B"] == a["raw_V_append_B"] == n*256
    assert a["common_norm_B"] == 128*(2*count-1)
    assert a["fused_B"] == n*512 + reads + writes + 128*(2*count-1)
    assert a["unfused_B"] == a["fused_B"] + 512*m
    return dict(seals=count, index_final_B=resident, index_read_B=reads, index_write_B=writes,
                raw_K_append_B=n*256, merge_read_B=merge, common_norm_update_B=128*(2*count-1))


def percentile(rows, summary):
    def high(field):
        # Nearest-rank 95th is the (floor(N/20) + 1)-st largest.
        return sorted(field(r) for r in rows)[-1-len(rows)//20]

    times = Counter(r["reason"] for r in rows)
    counted = sum(bool(r["whole_skips"]) for r in rows)
    p = {name: high(lambda r: r[name]) for name in
         ("K_B", "dense_K_B", "incl_norm_source_B", "primary_K_B")}
    cap = max(max(r["upper"]) for r in rows)
    mass = max(max(r["observed"]) for r in rows)
    wins = sum(r["K_B"] < r["dense_K_B"] for r in rows)
    full = sum(r["unopened"] == 0 for r in rows)
    with_bits = sum(r["incl_norm_source_B"] < r["dense_K_B"] for r in rows)
    if summary is not None:
        assert summary["reasons"] == times and summary["calls"] == len(rows)
        assert summary["calls_with_whole_skips"] == counted
        assert summary["below_dense"] == wins and summary["open_all"] == full
        assert summary["below_dense_incl_norm_source"] == with_bits
        assert summary["largest_upper"] == cap and summary["largest_observed"] == mass
        for key in p:
            assert p[key] == summary["p95"][key]
            assert sum(r[key] for r in rows) == summary["total"][key]
    sparse = [r["payload_slack_B"] for r in rows if "payload_slack_B" in r]
    return dict(calls=len(rows), reasons=dict(times), whole_skips_calls=counted,
                checked_payload_floors=len(sparse), min_payload_slack_B=min(sparse),
                below_dense=wins, all_open=full, wins_incl_norm_source=with_bits,
                p95=p, max_upper=cap, max_observed=mass,
                p95_paired_delta_B=high(lambda r: r["K_B"]-r["dense_K_B"]))


def histories(args):
    def read(base):
        path = base.with_suffix(".jsonl")
        body = path.read_bytes() if path.exists() else gzip.decompress(path.with_suffix(".jsonl.gz").read_bytes())
        return digest(body), list(map(json.loads, body.splitlines()))

    sizes = (16384, 32768, 65536)
    cases = [f"{family}-{n}" for family in ("pg19", "ruler") for n in sizes] + ["nested"]
    report, all_native = {}, []
    file = args.mass/"summary.json"
    summary = json.loads(file.read_bytes()) if file.exists() else {}
    for case in cases:
        windows = sizes if case == "nested" else (int(case.split("-")[1]),)
        count = 384*len(windows)
        base = args.walk/f"{case}-0-{count}"
        meta = json.loads(base.with_suffix(".json").read_bytes())
        primary_hash, original = read(base)
        checksum, rows = read(args.mass/(case+"-mass"))
        assert meta["case"] == case and meta["bank"] == BANK and len(rows) == len(original) == count
        assert (meta["start"], meta["end"], meta["scheduled"]) == (0, count, False)
        if case == "nested":
            capture = json.loads((args.pack/"evidence/nested.json").read_bytes())["archive_sha256"]
        else:
            directory = Path("artifacts/kv-cache-reuse/rolling-generalization/capture-manifests/raw/smollm3")
            info = json.loads((directory/case/"manifest.json").read_bytes())
            capture = info["layer_file_sha256"]["layer_17.npz"]
        assert meta["source"] == capture
        if summary:
            assert checksum == summary["jsonl_sha256"][case]
        for i, (r, c) in enumerate(zip(rows, original)):
            offset, nominal = i%384, windows[i//384]
            n = nominal - 447 + offset
            m = (n-64)//128*128
            w = 4 if m < 16384 else 8
            assert (r["nominal"], r["offset"], r["visible"], c["pool"]) == (nominal, offset, n, m)
            for key in ("nominal", "offset", "visible", "output_sha256"):
                assert c[key] == r[key]
            assert r["source_bits"] == c["random_bits"] and c["norm_B"] == 128
            assert r["primary_proposals"] == c["proposals"] and r["primary_K_B"] == c["K_B"]
            assert r["mark_stop"] == [int(a) if a != "-" else None for a in c["levels"].split("/")]
            assert n == r["original_rows"] + r["unopened"]
            assert r["original_rows"]*256 == c["raw_K_B"] + 256*r["extra_rows"]
            u, v = r["prefix_B"]
            assert u%128 == v%128 == 0 and 0 <= c["prefix_2_B"] <= v <= u <= 32*m
            assert 0 <= c["prefix_1_B"] <= u and r["extra_rows"] >= 0
            coarse = 128 + 33024 + 2688 + 4*m + line(m//32) + 16*m//w
            assert c["coarse_B"] == coarse and c["dense_K_B"] == 256*n
            assert c["K_B"] == coarse+c["prefix_1_B"]+c["prefix_2_B"]+c["raw_K_B"]
            assert r["extra_K_B"] >= 0 and r["source_bits"] % 64 == 0
            assert r["K_B"] == coarse + u + v + 256*r["original_rows"] == c["K_B"] + r["extra_K_B"]
            regions = m//w - r["whole_skips"]
            assert 0 <= r["whole_skips"] <= c["skipped"] and 1 <= regions <= m//w
            assert r["whole_skips"]*w <= r["unopened"] and u <= 32*regions*w
            if r["reason"] in ("primary dense", "mass scan"):
                assert (r["reason"] == "primary dense") == (not c["issued"])
                assert r["unopened"] == 0 and not any(r["upper"])
            else:
                assert c["issued"] and regions <= u//128+1 and r["original_rows"] <= n-m+1+v//32
                assert (r["reason"] == "initial") == bool(c["k3_passed"])
                if r["reason"] == "refined":
                    assert sum(r["stage_skips"]) == r["unopened"] and min(r["stage_skips"]) >= 0
                    for t, b in zip(r["ticks"], r["upper"], strict=True):
                        assert 0 <= t < T and b <= up(F(t, 39*T+t))
                else:
                    assert r["reason"] == "initial" and r["extra_K_B"] == 0
            assert len(r["upper"]) == len(r["observed"]) == 4
            assert all(0 <= F(a) <= F(b) <= F(1, 40) for a, b in zip(r["observed"], r["upper"]))
            if offset in (0, 127, 255, 383):
                detail = json.loads((args.mass/f"{case}-{nominal}-{offset}-mass.json").read_bytes())
                assert r == detail["row"] and detail["source"] == meta["source"] and detail["bank"] == BANK
                t = detail["detail"]["traffic"]
                assert t["K_B"] == r["K_B"] and t["V_B"] == c["V_B"]
                assert t["address_sha256"]["K_rows"] == r["raw_digest"]
            if r["reason"] in ("initial", "refined"):
                floor = payload(n, m, r["original_rows"])
                assert r["K_B"] - coarse >= floor
                r["payload_slack_B"] = r["K_B"] - coarse - floor
            else:
                assert r["K_B"] >= 256*n
            r.update(dense_K_B=n*256, incl_norm_source_B=r["K_B"]+128+128*((r["source_bits"]+1023)//1024))
        report[case] = percentile(rows, summary.get("histories", {}).get(case))
        report[case].update(publication=publication(meta, original[0], original[-1]),
                            rows_sha256=checksum, primary_sha256=primary_hash)
        if case != "nested":
            all_native.extend(rows)
        else:
            report["windows"] = {str(n): percentile(rows[384*j:384*(j+1)], summary.get("nested_windows", {}).get(str(n)))
                                 for j, n in enumerate(sizes)}
    report["six_separate"] = percentile(all_native, summary.get("six_separate"))
    return report


def main():
    if not __debug__:
        raise RuntimeError("This audit requires assertions")
    ap = ArgumentParser(description=__doc__)
    for name in ("pack", "raw", "mpfr"):
        ap.add_argument(name, type=Path)
    ap.add_argument("--mass", type=Path)
    ap.add_argument("--walk", type=Path)
    ap.add_argument("--pilots-only", action="store_true")
    args = ap.parse_args()
    args.mass = args.mass or args.pack/"evidence/mass"
    args.walk = args.walk or args.pack/"evidence/walk"
    sys.path.insert(0, str(args.pack.resolve()))
    source = (args.pack/"ordinary.py").read_bytes()
    assert digest(source) == REVISION
    assert digest(source.replace(b'run.log["regions"]', b'run.m//run.width')) == PREVIOUS
    assert digest((args.pack/"mass_walk.py").read_bytes()) == WALK
    assert digest((args.pack/"prefill-bank.bin").read_bytes()) == BANK
    result = dict(ordinary=REVISION, previous=PREVIOUS, mass_walk=WALK, bank=BANK,
                  pg19_64K=SOURCE, boundary=fixtures(args.pack), pilots=pilots(args))
    if not args.pilots_only:
        result["histories"] = histories(args)
    print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))


if __name__ == "__main__":
    main()
