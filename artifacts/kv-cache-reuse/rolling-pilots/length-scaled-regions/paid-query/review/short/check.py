"""Cross-check short and oracle deposits against the frozen walks. Standard library only."""
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import struct
import sys

if not __debug__:
    raise RuntimeError("enable assertions")
NEW = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).resolve().parents[2]
OLD = Path("artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/dyadic/evidence")


def rows(path):
    with gzip.open(path) as file:
        return [json.loads(line) for line in file]


def line(size):
    return -(-size // 128) * 128


@cache
def ids(begin, end):
    return sha256(struct.pack(f"<{end - begin}Q", *range(begin, end))).hexdigest()


def p95(values):
    return sorted(values)[364]  # ceil(0.95 * 384), one-based


def trace(attempts):
    return sha256(json.dumps(attempts, sort_keys=True).encode()).hexdigest()


def checkpoint(full, source, short, m):
    """Recover the short stage hashes without changing any gate or mask."""
    log = full["reader"]
    assert not log["grid"]["terminal_enabled"]
    assert sha256(bytes.fromhex("".join(log["output_hex"]))).hexdigest() == short["output"]
    stages = log["attempts"]
    assert trace(stages) == source["trace_sha256"]
    for stage in stages:
        stage["cumulative"] = m - 1
        stage["fresh"] = m - 1 if stage["level"] == 0 else 0
        t = stage["traffic"]
        t["code_rows"][0] = t["code_requests"][0] = m - 1
        k = t["K_terms_B"]
        assert k["phase"] == 2688 and k["nodes"] == 4*m
        del k["phase"], k["nodes"]
        k["prefix_1"] = 32*m
        t["K_B"] = sum(k.values())
        t["joint_B"] = t["K_B"] + t["V_B"]
    assert trace(stages) == short["trace"]


def panel(case, walk, source, details):
    short, oracle = (rows(NEW / "evidence" / kind / f"{case}.jsonl.gz") for kind in ("short", "oracle"))
    assert len(walk) == len(source) == len(short) == len(oracle) == 384
    changed = 0
    for i, (b, d, s, o) in enumerate(zip(walk, source, short, oracle, strict=True)):
        n = 15937 + i
        pages = (n - 64) // 128
        m = 128 * pages
        assert i == b["offset"] == d["offset"] == s["offset"] == o["offset"]
        assert n == b["visible"] == d["visible"] and m == b["pool"]
        assert b["issued"] == d["issued"] == s["issued"] == o["issued"]
        assert b["output_sha256"] == d["output_sha256"] == s["output"] == o["output"]
        assert b["mark_sha256"] == s["tape"] == o["tape"]
        assert s["guard"] == b["guard"] <= .05 and s["checks"] == b["reached"]
        levels = b["levels"].split("/")
        assert len(levels) == 4 and ("-" in levels) == (not s["issued"])
        assert s["checks"] == sum(5 if lev == "-" else int(lev)+1 for lev in levels)
        assert b["norm_B"] == b["split_norm_B"] == s["norm"] == 128
        assert b["split_joint_B"] == s["split"] == o["split"]
        assert b["V_B"] == b["split_V_B"] == s["values"]
        assert b["split_K_B"] + s["values"] == s["split"]
        coarse = dict(descriptor=128, shared_bank=33024, rails=512*pages, balls=line(4*pages))
        grant = sum(coarse.values()) + 2688 + 4*m
        assert b["coarse_B"] == grant
        controls = o["cases"]
        assert controls["frozen"][:5] == [b[k] for k in
            ("proposals", "prefix_1_B", "prefix_2_B", "raw_K_B", "joint_B")]
        for name in ("unit", "frozen", "oracle", "ideal"):
            count, p1, p2, raw, total, _ = controls[name]
            assert total == grant + p1 + p2 + raw + s["values"]
            assert 0 <= p2 <= p1 <= 32*m and p2 % 128 == p1 % 128 == raw % 256 == 0
            assert 32*count <= p1 <= 128*count and s["values"] <= raw <= n*256
            if not s["issued"]:
                assert raw == s["values"] == 256*n
            elif name == "ideal":
                assert s["values"] == 256*(count + n - m + 1) == raw
        for parts in zip(*(controls[k][:5] for k in ("ideal", "oracle", "frozen", "unit"))):
            assert tuple(sorted(parts)) == parts
        count, p1, p2, raw, cost, _ = controls["unit"]
        assert count == m - 1 and p1 == 32*m
        assert s["k"] == dict(coarse, prefix_1=p1, prefix_2=p2, raw_keys=raw)
        assert s["joint"] == sum(s["k"].values()) + s["values"] == cost - 2688 - 4*m
        assert s["bits"] % 64 == 0 and s["bits"] >= 0
        assert s["priced"] == s["joint"] + line(s["bits"]//8)
        assert len(bytes.fromhex(s["wire"])) == 32 and s["visits"] >= 2*(m-1)
        if s["issued"]:
            assert s["bits"] >= 64*(raw//256 - (n-m+1))
        addr = s["addressed"]
        assert addr["code_1_rows"] == ids(1, m) and addr["code_1_lines"] == ids(0, m//4)
        for key in ("code_2_rows", "code_2_lines", "K_rows", "V_rows"):
            assert addr[key] == d["address_sha256"][key]
        changed += int(addr["code_1_lines"] != d["address_sha256"]["code_1_lines"])
        if i in details:
            checkpoint(details[i], d, s, m)
    p = [p95([r["cases"]["oracle"][4] for r in oracle])]
    p += [p95([r[k] for r in short]) for k in ("joint", "priced", "split")]
    assert p == {"pg19-16384": [947200, 1649408, 1668352, 1675904],
                 "ruler-16384": [984576, 1725440, 1745152, 1761920],
                 "nested": [1148672, 1814656, 1835648, 1854720]}[case]
    print(case, "p95 oracle, short, priced, split", *p, "changed first-line sets", changed,
          "checks", sum(r["checks"] for r in short), "dense", sum(1-r["issued"] for r in short))
    return short


def writers(case, metadata, last):
    """Charge each seal from geometry and the deposited split payload extents."""
    phases = 12 if case == "nested" else 4
    n, cold = last["reader"]["visible"], last["writer"]["seals"][0]["pool"]
    bank = 33024 + phases*2688
    a, b = 512*n + bank, 512*n - 256*cold
    old = header = locators = payload = 0
    for i, (pub, split) in enumerate(zip(last["writer"]["seals"], last["split"]["publication"], strict=True)):
        m = cold + i*128
        assert pub["pool"] == split["pool"] == m and pub["old_pool"] == old
        assert pub["visible"] == m + 64 + int(i == 0)
        assert pub["phase_count"] == phases and pub["page"] == 128
        width = 4 if m < 16384 else 8
        merge = old == 16256 and width == 8
        assert pub["width"] == width and pub["combine"] == merge and not pub["rebuild"]
        # Two common 128 B objects for the indexed writer, only norm for split.
        common = 128 if not i else 256
        balls = 4*(m//128)
        prior = 4*(old//128)
        ball_io = line(balls) - line(prior) + 256*bool(prior % 128)
        node_io = 4*old + 2*m if merge else 16*(m-old)//width
        a += bank + 2*common + 68*(m-old) + ball_io + phases*node_io
        assert pub["old_node_read_B"] == phases*(4*old if merge else 0)
        # Split offset array includes the initial zero, checkpoints are two bytes per eight rows.
        next_header, next_locators = (m//128+1)*8, m//4
        reads = 128*(int(bool(header % 128)) + int(bool(locators % 128)))
        writes = line(next_header) - line(header) + line(next_locators) - line(locators) + reads
        assert (reads, writes) == (split["directory_old_read_B"], split["directory_write_B"])
        payload += split["data_write_B"]
        assert split["resident_K_B"] == payload + line(next_header) + line(next_locators)
        b += common + reads + writes + split["data_write_B"]
        header, locators, old = next_header, next_locators, m
    assert old == n - 64 and i + 1 == (388 if phases == 12 else 4)
    for price, name in ((a, "dyadic"), (b, "split")):
        assert price == metadata[name]["fused_B"]
        assert price + 512*old == metadata[name]["unfused_B"]
    return a, b


def audit():
    nested = json.loads(gzip.decompress((OLD/"nested-details.json.gz").read_bytes()))
    separate = [0, 0, 0]
    for case in [f"{text}-{n}" for text in ("pg19", "ruler") for n in (16384, 32768, 65536)] + ["nested"]:
        carried = case == "nested"
        stem = f"{case}-0-{1152 if carried else 384}"
        base = rows(OLD/"walk"/(stem+".jsonl.gz"))
        previous = []
        for start in range(0, len(base), 384):
            previous += rows(OLD/"source"/f"{case}-source-{start}-{start+384}.jsonl.gz")
        assert len(previous) == len(base)
        last = nested["nested-65536-383.json"] if carried else json.loads((OLD/f"{case}-383.json").read_bytes())
        meta = json.loads((OLD/"walk"/(stem+".json")).read_bytes())
        q, split = writers(case, meta, last)
        priced = q
        short = []
        if carried or case.endswith("-16384"):
            details = {i: nested[f"nested-16384-{i}.json"] if carried else json.loads(
                (OLD/f"{case}-{i}.json").read_bytes()) for i in (0, 127, 255, 383)}
            short = panel(case, base[:384], previous[:384], details)
        for i, (old, deferred) in enumerate(zip(base, previous, strict=True)):
            assert old["visible"] == deferred["visible"]
            assert old["output_sha256"] == deferred["output_sha256"]
            assert old["norm_B"] == old["split_norm_B"] == 128
            split += old["split_joint_B"] + 128
            if old["visible"] < 16384:
                q += short[i]["joint"] + 128
                priced += short[i]["priced"] + 128
            else:
                q += old["joint_B"] + 128
                priced += old["joint_B"] + line(deferred["deferred_bits"]//8) + 128
        if short:
            assert split-priced == {"pg19-16384": 25518208, "ruler-16384": 27916672,
                                    "nested": 167449088}[case]
            print(case, "lifetime joint, priced, split", q, priced, split,
                  "priced saving", split - priced)
        if not carried:
            separate = [a + b for a, b in zip(separate, (q, priced, split), strict=True)]
    assert separate == [5154682368, 5279115392, 5630261120]
    print("six separate lifetime joint, priced, split", *separate, "priced saving", separate[2] - separate[1])


if __name__ == "__main__":
    audit()
