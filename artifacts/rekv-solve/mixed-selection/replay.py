"""Mixed-state top batches on shared KV pages. Python 3.9+, numpy for decoder mode."""

import argparse
import dataclasses
import gzip
import hashlib
import heapq
import json
import random
import sys
from collections import Counter
from fractions import Fraction
from math import ceil, gcd
from pathlib import Path

import threshold_floor


def hull(rows):
    # Entries are (slope, intercept, page ID). The intercept is ordered
    # lexicographically as (intercept, -ID), i.e. an infinitesimal tie rule.
    out = []
    for a, b, i in sorted(rows, key=lambda v: (v[0], -v[1], v[2])):
        if out and out[-1][0] == a:
            continue
        while out and (out[-1][1], -out[-1][2]) <= (b, -i):
            out.pop()  # dominated for x>=0
        while len(out) >= 2:
            a0, b0, i0 = out[-2]
            a1, b1, i1 = out[-1]
            d0, d1 = a1 - a0, a - a1
            if ((b0 - b1) * d1, (i1 - i0) * d1) < ((b1 - b) * d0, (i - i1) * d0):
                break
            out.pop()
        out.append((a, b, i))
    return tuple(i for _, _, i in out)


def block_max(ids, value):
    # No stored breakpoints. Cache evaluated adjacent comparisons locally.
    lo, hi = 0, len(ids) - 1
    while lo < hi:
        m = (lo + hi) // 2
        if value(ids[m]) < value(ids[m + 1]):
            lo = m + 1
        else:
            hi = m
    return value(ids[lo])


class Index:
    """Per-head winner bounds. Live mask and transient queues are private scratch."""

    def __init__(self, pairs, size, mode):
        self.pairs = pairs
        self.heads, self.pages = len(pairs), len(pairs[0])
        self.blocks = ceil(self.pages / size)
        self.size, self.mode = size, mode
        self.live = set(range(self.pages))
        self.lists = [
            set(range(j * size, min(self.pages, (j + 1) * size)))
            for j in range(self.blocks)
        ]
        self.meta = {}
        self.count = {}
        self.c = c = Counter()
        assert mode in ("hull", "box") and size in (8, 16, 32)
        self.width = size if mode == "hull" else 16
        # One byte per local hull ID (0xff sentinel). A box is two binary64 values.
        for h in range(self.heads):
            for j in range(self.blocks):
                self.rebuild(h, j, list(self.lists[j]))
        c["initial_pairs"] += self.pages * self.heads
        c["initial_pair_lines"] += ceil(self.pages / 8) * self.heads
        c["initial_meta_bytes"] += self.heads * self.blocks * self.width
        c["initial_meta_lines"] += self.heads * ceil(self.blocks * self.width / 128)

    def rebuild(self, h, j, ids):
        data = self.pairs[h]
        if self.mode == "box":
            self.meta[h, j] = (
                max(data[i][0] for i in ids),
                max(data[i][1] for i in ids),
            )
        else:
            self.meta[h, j] = hull([(*data[i], i) for i in ids])
        self.count[h, j] = len(ids)

    def query(self, score, take=None, tau=None, active=None):
        # Bounds and true candidates are in one priority queue. For equal
        # scores, use increasing global page ID before queue entry type.
        q = []
        c = self.c
        if active is None:
            active = range(self.heads)
        for h in active:
            c["read_meta_lines"] += ceil(self.blocks * self.width / 128)
            c["read_meta_bytes"] += self.blocks * self.width
            for j, l in enumerate(self.lists):
                if not l:
                    continue
                if self.mode == "box":
                    upper, i = score(h, *self.meta[h, j]), j * self.size
                    c["box_scores"] += 1
                else:
                    cache = {}

                    def val(i, h=h, cache=cache):
                        if i not in cache:
                            cache[i] = (score(h, *self.pairs[h][i]), -i)
                        return cache[i]

                    upper, ni = block_max(self.meta[h, j], val)
                    i = -ni
                    c["probe_pairs"] += len(cache)
                    c["probe_pair_lines"] += len({k // 8 for k in cache})
                q.append((-upper, i, 1, h, j))
        c["max_queue_entries"] = max(c["max_queue_entries"], len(q))
        heapq.heapify(q)
        out = []
        seen = set()
        while q and (take is None or len(out) < take):
            neg, i, virtual, h, j = heapq.heappop(q)
            if tau is not None and -neg <= tau:
                break
            if not virtual:
                if i not in seen:
                    out.append(i)
                    seen.add(i)
                continue
            ids = list(self.lists[j])
            c["refine_pairs"] += len(ids)
            c["refine_pair_lines"] += len({k // 8 for k in ids})
            if len(ids) != self.count[h, j]:
                self.rebuild(h, j, ids)  # re-use the same staged coefficients
                c["repair_meta_bytes"] += self.width
                c["repair_meta_lines"] += 1
            for k in ids:
                if k not in seen:
                    v = score(h, *self.pairs[h][k])
                    heapq.heappush(q, (-v, k, 0, h, j))
            c["max_queue_entries"] = max(c["max_queue_entries"], len(q))
        return out

    def open(self, ids):
        for i in ids:
            self.live.remove(i)
            self.lists[i // self.size].remove(i)

    def report(self):
        c = dict(self.c)
        c["charged_bytes"] = 16 * sum(
            v for k, v in c.items() if k.endswith("_pairs")
        ) + sum(v for k, v in c.items() if k.endswith("_meta_bytes"))
        c["charged_aligned"] = 128 * sum(
            v for k, v in c.items() if k.endswith("_lines")
        )
        return c


def direct(pairs, score, live, active, take=None, tau=None):
    rows = [(max(score(h, *pairs[h][i]) for h in active), -i) for i in live]
    return [
        -ni for s, ni in sorted(rows, reverse=True)[:take] if tau is None or s > tau
    ]


def test():
    rng = random.Random(2718281)
    cases = 0
    for trial in range(100):
        H, P = rng.randrange(1, 7), rng.randrange(2, 50)
        pairs = [
            [(rng.randrange(6), rng.randrange(6)) for i in range(P)] for h in range(H)
        ]
        if trial == 0:
            H, P, pairs = 1, 5, [[(3, 3), (6, 0), (0, 6), (3, 3), (0, 0)]]
        indexes = [Index(pairs, 8, m) for m in ("box", "hull")]
        while indexes[0].live:
            z = [rng.randrange(1, 8) for _ in range(H)]
            t = [rng.randrange(1, 8) for _ in range(H)]
            if not trial:
                z = t = [1]

            def score(h, a, b, z=z, t=t):
                return Fraction(a, t[h]) + Fraction(b, z[h])

            active = rng.sample(range(H), rng.randrange(1, H + 1))
            n = rng.randrange(1, 6)
            tau = max(score(h, *pairs[h][min(indexes[0].live)]) for h in active)
            for kw in ({"tau": tau}, {"take": n}):
                ref = direct(pairs, score, indexes[0].live, active, **kw)
                for idx in indexes:
                    assert ref == idx.query(score, active=active, **kw)
                cases += 1
            for idx in indexes:
                idx.open(ref)
    return {"random_small_rounds_including_threshold_ties": cases}


@dataclasses.dataclass
class Input:
    # Each plane shares a common unit for all coefficients and masses of a head.
    pairs: list
    m: list
    cap: list
    opened: list
    suffix: list
    units: list


def synthetic():
    rng = random.Random(230491)
    H, P = 6, 1022
    V = 8
    v = [rng.randrange(V + 1) for i in range(P)]
    pairs, m, cap, opened = [], [], [], []
    for h in range(H):
        aa, mm, cc, oo = [], [], [], []
        for i in range(P):
            e = rng.randrange(6)
            u, r = 1 << e, 1 << rng.randrange(e + 1)
            a = 2 * u * (u + 1) * rng.randrange(1, 10001)
            # 32 logits, mean log(a/32), half at +/-log(r), cap log(u).
            z = a * (r * r + 1) // (2 * r)
            t = a * (u * u + 1) // (2 * u)
            aa.append((V * (t - a), v[i] * a * (u - 1) // (u + 1)))
            mm.append(a)
            cc.append(t)
            oo.append(z)
        pairs.append(aa)
        m.append(mm)
        cap.append(cc)
        opened.append(oo)
    return Input(pairs, m, cap, opened, [1] * H, [1] * H)


def run(x, sizes, rounds, nominal=None, tau=None):
    H, P = len(x.pairs), len(x.pairs[0])
    ids = list(range(P))
    heads = list(range(H))
    live = set(ids)
    indexes = [Index(x.pairs, s, m) for s in sizes for m in ("box", "hull")]
    if nominal:
        raw = [
            [tuple(v / u for v in p) for p in line] for u, line in zip(x.units, x.pairs)
        ]
        boxes = [Index(raw, s, "box") for s in sizes]
    else:
        boxes = []
    z = [x.suffix[h] + sum(x.m[h]) for h in heads]
    t = [x.suffix[h] + sum(x.cap[h]) for h in heads]
    out = {
        "pages": P,
        "heads": H,
        "scan_bytes": 0,
        "scan_aligned": 0,
        "steps": 0,
        "opened": 0,
    }
    batches = []
    for step in range(rounds if tau is None else P + 1):
        if not live:
            break
        # Compare exact risks by multiplying each by the same denominator.
        den = 1
        for q in z + t:
            den = den // gcd(den, q) * q
        ca = [den // v for v in t]
        cb = [den // v for v in z]

        def score(h, a, b, ca=ca, cb=cb):
            return a * ca[h] + b * cb[h]

        take = (
            ceil((step + 1) * P / rounds) - ceil(step * P / rounds)
            if tau is None
            else None
        )
        kw = {"take": take, "tau": None if tau is None else Fraction(str(tau)) * den}
        ref = direct(x.pairs, score, live, heads, **kw)
        for idx in indexes:
            assert idx.query(score, **kw) == ref
            idx.open(ref)
        if nominal:
            order, above = nominal(step, ref, tau)
            assert ref == (order[:take] if take is not None else above)
            tf = [t[h] / x.units[h] for h in heads]
            zf = [z[h] / x.units[h] for h in heads]

            def risk(h, a, b, tf=tf, zf=zf):
                return a / tf[h] + b / zf[h]

            for box in boxes:
                assert box.query(risk, take=take, tau=tau) == ref
                box.open(ref)
        out["scan_bytes"] += 16 * H * len(live)
        out["scan_aligned"] += 128 * H * len({i // 8 for i in live})
        out["steps"] += 1
        out["opened"] += len(ref)
        batches.append(ref)
        if not ref:
            break
        for h in heads:
            z[h] += sum(x.opened[h][i] - x.m[h][i] for i in ref)
            t[h] += sum(x.opened[h][i] - x.cap[h][i] for i in ref)
        live.difference_update(ref)
    out["waves"] = [len(batch) for batch in batches]
    out["order_sha256"] = hashlib.sha256(json.dumps(batches).encode()).hexdigest()
    out["indexes"] = {f"{i.mode}{i.size}": i.report() for i in indexes}
    out["indexes"].update({f"float_box{i.size}": i.report() for i in boxes})
    return out


MANIFEST = "11a63f582d4bd7ac46b05b32465bf47ad11d75d94568aff3b8e9c9d43ffa0e70"
DEPS = {
    "kv_refinekv_rescore.py": "0f0fbaa8f942f3340c572b92534ad20710a85b326d5d84d6a63fd1a19bab2a02",
    "kv_cert_intervals.py": "982a33387972c98d1aff4d1bd6744f6d94d6d38594d53945f053b5e2997e3f5c",
    "replay_kv_decoder_certificates.py": "2684370fc88229966851e88e83c090040876f0f5d29bc19e0708689ed57449af",
    "kv_cert_reference.py": "33c1f68f5ec5530f66fd4bfb2f1313ae0831e4b70b6cf037a4c5660d7ac5e0fa",
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def quantized(data):
    import numpy as np
    from kv_refinekv_rescore import MA, MT, RA, RB

    x = Input([], [], [], [], [], [])
    for h in range(6):
        e = data.exponent[h]

        def wide(f, h=h, e=e):
            q = np.ldexp(data.coeff[f, h], e)
            assert np.isfinite(q).all() and np.array_equal(
                np.ldexp(q, -e), data.coeff[f, h]
            )
            return q

        arr = (
            wide(RA),
            data.coeff[RB, h],
            data.coeff[MA, h],
            wide(MT),
            data.raw.mass[0, h],
            data.suffix.mass[0, h],
        )
        (a, b, m, t, o, f), unit = threshold_floor.ints(arr)
        assert all(0 < r <= s <= w for r, s, w in zip(m, o, t))
        x.pairs.append(list(zip(a, b)))
        x.m.append(m)
        x.cap.append(t)
        x.opened.append(o)
        x.suffix.append(sum(f))
        x.units.append(unit)
    return x


def trial(data):
    from kv_refinekv_rescore import Reader

    x = quantized(data)
    out = {"pages": data.npages, "floor": threshold_floor.directed(data)}
    configs = [
        ("rank32", None, [8, 16, 32]),
        ("tau01", 0.01, [16]),
        ("tau10", 0.1, [16]),
    ]
    for label, tau, sizes in configs:
        r = Reader(data, "every")

        def nominal(step, ref, tau, r=r, label=label):
            r.mode = "every" if tau is None else label
            order, chosen = r.rank(
                initial=False
            )  # Include exact suffix even at step 0.
            r.mode = "every"
            selected = set(chosen.tolist())
            above = [i for i in order.tolist() if i in selected]
            if ref:
                r.expand(ref)
            return order.tolist(), above

        out[label] = run(x, sizes, 32, nominal, tau)
        assert all(
            v["direct_order_disagreements"] == v["direct_threshold_disagreements"] == 0
            for v in r.ranks
        )
    return out


def decoder(repo, root):
    import numpy as np

    sys.path.insert(0, str(repo / "scripts"))
    from kv_refinekv_rescore import Group, Header

    def bf(bits):
        return (bits.astype(np.uint32) << 16).view(np.float32).astype(np.float64)

    manifest = repo / "artifacts" / "kv_decoder_fresh_continuation_manifest.json"
    assert digest(manifest) == MANIFEST
    for f, pin in DEPS.items():
        assert digest(repo / "scripts" / f) == pin
    panel = json.loads(manifest.read_bytes())
    for pr in panel["prompts"]:
        for layer in panel["layers"]:
            file = f"layer_{layer:02}.npz"
            path = root / pr["id"] / file
            assert digest(path) == pr["layer_file_sha256"][file]
            with np.load(path) as d:
                assert d["query_positions"].tolist() == pr["query_positions"]
                for g in range(2):
                    k, v = bf(d["k"][:, g]), bf(d["v"][:, g])
                    prefix = pr["prefill_length"]
                    h = Header.build(k, v, prefix)
                    for pos, offset in enumerate(panel["generated_query_offsets"]):
                        n = pr["query_positions"][pos] + 1
                        assert n == prefix + offset + 1
                        data = Group(
                            h, bf(d["q"][pos, 6 * g : 6 * g + 6]), k[:n], v[:n], prefix
                        )
                        stats = trial(data)
                        stats.update(
                            prompt=pr["id"],
                            layer=layer,
                            group=g,
                            offset=offset,
                            position=n - 1,
                            rows=prefix,
                        )
                        yield stats


def summary(rows):
    groups = [r for r in rows if "prompt" in r]
    out = {
        "manifest_sha256": MANIFEST,
        "dependencies_sha256": DEPS,
        "policy_sha256": {
            x: digest(Path(__file__).with_name(x))
            for x in ["replay.py", "threshold_floor.py"]
        },
        "groups": len(groups),
        "heads_times_pages": sum(r["pages"] * 6 for r in groups),
        "checks": rows[0]["checks"],
    }
    assert (
        len(groups)
        == len({(r["prompt"], r["layer"], r["group"], r["offset"]) for r in groups})
        == 96
    )
    for f in ["margin", "both"]:
        out[f] = {
            "weakest_raw": min(r["floor"][f]["alpha_lo"] for r in groups),
            "weakest_normalized": min(r["floor"][f]["norm_alpha_lo"] for r in groups),
            "saturated": sum(
                r["floor"][f]["tau10_forced"] == r["pages"] for r in groups
            ),
        }
    for cfg in ["rank32", "tau01", "tau10"]:
        g = [r[cfg] for r in groups]
        stats = {
            k: sum(r[k] for r in g)
            for k in ["scan_bytes", "scan_aligned", "steps", "opened"]
        }
        stats.update(
            min_steps=min(r["steps"] for r in g),
            max_steps=max(r["steps"] for r in g),
            read_all=sum(r["opened"] == r["pages"] for r in g),
        )
        stats["indexes"] = {}
        for mode in g[0]["indexes"]:
            records = [r["indexes"][mode] for r in g]
            details = sum((Counter(r) for r in records), Counter())
            details["max_queue_entries"] = max(r["max_queue_entries"] for r in records)
            stats["indexes"][mode] = details
        out[cfg] = stats
    return out


def dump(x):
    return json.dumps(x, sort_keys=True, separators=(",", ":")).encode() + b"\n"


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo", type=Path, default=Path.cwd())
    p.add_argument("--captures", type=Path)
    p.add_argument("--output", type=Path)
    p.add_argument(
        "--check",
        type=Path,
        help="Check saved receipts, or match a full replay if --captures is set",
    )
    a = p.parse_args()
    checks = {**test(), **threshold_floor.verify()}
    rows = [{"checks": checks, "synthetic": run(synthetic(), [8, 16, 32], 32)}]
    if a.captures:
        rows.extend(decoder(a.repo, a.captures))
    elif not a.check:
        print(json.dumps(rows[0], sort_keys=True))
        return
    if a.check:
        saved = gzip.decompress((a.check / "groups.jsonl.gz").read_bytes())
        stored = [json.loads(s) for s in saved.splitlines()]
        assert rows == stored[: len(rows)]
        if not a.captures:
            rows = stored
    result = summary(rows)
    raw = b"".join(map(dump, rows))
    result["groups_jsonl_sha256"] = hashlib.sha256(raw).hexdigest()
    if a.check:
        assert saved == raw and result == json.loads(
            (a.check / "summary.json").read_bytes()
        )
    if a.output:
        a.output.mkdir(exist_ok=True, parents=True)
        (a.output / "groups.jsonl.gz").write_bytes(gzip.compress(raw, mtime=0))
        (a.output / "summary.json").write_text(
            json.dumps(result, indent=2, sort_keys=True) + "\n"
        )
    print(
        json.dumps(
            {
                k: result[k]
                for k in ("checks", "groups", "groups_jsonl_sha256", "margin", "both")
            }
        )
    )


if __name__ == "__main__":
    main()
