"""Check the complete phase panel against the direct native and physical references."""
import argparse
import ctypes
from fractions import Fraction
from hashlib import blake2b, sha256
import json
import math
from pathlib import Path
from statistics import median
import struct

import numpy as np


OFFSETS = (0,1,16,48,80,112,126,127,128,144,176,208,240,254,255,256,272,304,336,368,382,383)
REFS = {
    "fresh-rolling/L17-G0.json": "b658fe701f696ce6ff1a7f1ee86517242b129b109f505dd096a1dafc029b225a",
    "fresh-fp32-g0.json": "a7ba25737ed9fb4871e6e92b2c27fc98773797d35b188d2c65cea5435689b0ef",
    "review/life-g0.json": "16fcd620ce3d934649154b348f1de7c553ed99c9d8489cef99223ebf580e4c8d",
}
LATER = "85b49f917cc222d4c423c2902afc8ee678901e2fc5d293828c76098a78ce3c6d"
SLOTS = {2:(65088,65471), 9:(*range(65088,65471,48),65471)}


def digest(b):
    return sha256(b).hexdigest()


def file_digest(path):
    with path.open("rb") as handle:
        import hashlib
        return hashlib.file_digest(handle, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def marks(position, pool):
    tags = ["smollm3","pg19-later-window-100000",65536,17,0,position,0]
    preimage = json.dumps(tags, separators=(",", ":")).encode()
    salts = struct.unpack("<4I", sha256(preimage).digest()[:16])
    key = np.random.SeedSequence((0x4b3307, *salts)).generate_state(4, np.uint32).astype("<u4").tobytes()
    def uniform(start, size, tag):
        bits = int.from_bytes(blake2b(struct.pack("<QQB", start, size, tag), key=key, digest_size=8).digest(), "little")
        return ((bits >> 12) + 0.5) * 2**-52
    data = np.empty(pool)
    stack = []
    start = 0
    while start < pool:
        size = 1 << ((pool-start).bit_length()-1)
        stack.append((start, size, -math.log1p(-uniform(start,size,0))/size))
        start += size
    while stack:
        a, size, t = stack.pop()
        if size == 1:
            data[a] = -math.expm1(-t)
            continue
        half = size//2
        left = uniform(a,size,1) < .5
        other = t-math.log1p(-uniform(a,size,2))/half
        stack.append((a,half,t if left else other))
        stack.append((a+half,half,other if left else t))
    return data


def dyadics(words):
    e = (words & 0x7fff) >> 7
    valid = e[(words & 0x7fff) != 0]
    assert valid.min() > 0 and valid.max() < 255
    shift = max(0,134-int(valid.min()))
    floats = (words.astype("<u4") << 16).view("<f4").astype(float)
    ints = np.ldexp(floats,shift).astype(np.int64)
    assert np.array_equal(np.ldexp(ints.astype(float),-shift),floats)
    return ints, shift


def native_transcript(lib, qwords, keys, kshift, pos, m, stops):
    q, qshift = dyadics(qwords)
    assert int(np.abs(q).sum(1).max())*int(np.abs(keys).max()) < 2**63
    dot = q @ keys.T
    pivot = dot.argmax(1).tolist()
    assert all(int(a.max())-int(a.min()) < 2**63 for a in dot)
    sub = np.ascontiguousarray((dot-dot.max(1)[:,None])[:,:m])
    lo = np.empty(sub.shape)
    hi = np.empty_like(lo)
    lib.weights(sub,sub.size,-(kshift+qshift),128,lo,hi)
    tape = marks(pos,m)
    mark_lo = np.maximum(0.,np.nextafter(tape,-np.inf))
    mark_hi = np.minimum(1.,np.nextafter(tape,np.inf))
    first = np.full((4,m),161,dtype="<u2")
    heavy = np.empty((4,m),dtype=bool)
    for h, stop in enumerate(stops):
        for j in range(stop+1):
            v = 2.0**(-j/4)
            low = high = v
            if j % 4:
                low, high = np.nextafter(v,-np.inf), np.nextafter(v,np.inf)
            assert Fraction(low)**4 <= Fraction(1,2**j) <= Fraction(high)**4
            sure = lo[h] >= np.nextafter(high*mark_hi,np.inf)
            possible = hi[h] >= np.nextafter(low*mark_lo,-np.inf)
            assert np.array_equal(sure,possible)
            heavy[h] = lo[h] >= high
            assert np.array_equal(heavy[h],hi[h]>=low)
            first[h,sure] = np.minimum(first[h,sure],j)
    return dict(pivot=pivot, tape=digest(tape.astype("<f8").tobytes()),
                transcript=dict(first_entry_sha256=digest(first.tobytes()),heavy_sha256=digest(heavy.tobytes()),
                    union_sha256=digest((first<161).any(0).tobytes())),
                armed_head_levels=sum(j+1 for j in stops))


def dist(pairs):
    pairs = sorted(pairs)
    n = len(pairs)
    p95 = pairs[(95*n+99)//100-1]
    maximum = pairs[-1]
    return dict(n=n, minimum=pairs[0][0], median=median(x for x,_ in pairs), p95=p95[0],
                p95_offset=p95[1], maximum=maximum[0], maximum_offset=maximum[1], sum=sum(x for x,_ in pairs))


def base_comparators(root):
    for name,pin in REFS.items():
        assert file_digest(root/name) == pin
    rolling = read(root/"fresh-rolling/L17-G0.json")
    words = read(root/"fresh-fp32-g0.json")
    life = read(root/"review/life-g0.json")
    assert rolling["archive_sha256"] == words["archive_sha256"] == LATER
    assert tuple(rolling["offsets"]) == OFFSETS
    return rolling, words, life


def independently_verify_queries(cases, rolling, words, life, later, library):
    lib = ctypes.CDLL(str(library))
    ip = np.ctypeslib.ndpointer(np.int64,flags="C_CONTIGUOUS")
    fp = np.ctypeslib.ndpointer(np.float64,flags="C_CONTIGUOUS")
    lib.weights.argtypes = [ip,ctypes.c_size_t,ctypes.c_int,ctypes.c_int,fp,fp]
    lib.weights.restype = None
    assert file_digest(later) == LATER
    with np.load(later, allow_pickle=False) as z:
        k, shift = dyadics(z["k"][:,0])
        q, pos = z["q"][:,:4], z["query_positions"]
    rows = []
    for i,off in enumerate(OFFSETS):
        base, issued, phys = rolling["rows"][i], words["checks"][i], life["paid_split_rows"][i]
        assert all(r["offset"] == off for r in (base, issued, phys))
        g = base["progressive"]
        n,m = int(pos[off])+1, g["pool"]
        assert n-m == g["tail"]
        original = native_transcript(lib,q[off],k[:n],shift,n-1,m,issued["stops"])
        assert original["transcript"] == g["transcript"]
        assert original["tape"] == issued["posthoc"]["tape_sha256"]
        assert g["stops"] == issued["stops"]
        assert phys["signed_K_B"] == g["signed_K_B"]
        assert phys["terminal_K_B"] == base["shorter_prefix"]["paid_K_B"]
        values = dict(offset=off, true_position=n-1, pool=m, full_B=n*256,
                      signed_B=phys["signed_K_B"], split_B=phys["paid_K_B"],
                      visits=original["armed_head_levels"], mark_digest=original["tape"])
        for count, (paid, verified) in cases.items():
            r, v = paid["rows"][i], verified["rows"][i]
            assert r["offset"] == v["offset"] == off and (r["visible"],r["pool"]) == (n,m)
            assert r["fallback"] is False and r["fallback_K_B"] == r["fallback_V_B"] == 0
            slots = SLOTS[count]
            chosen = min(range(count),key=lambda j:(abs(slots[j]-n+1),j))
            assert r["selected_phase"] == slots[chosen] and r["phase_slot"] == chosen
            assert r["stops"] == issued["stops"] and r["upper_RMS"] == issued["upper_RMS"]
            assert max(r["upper_RMS"]) <= .05 and max(v["directed_realized_RMS_billionths"]) <= 50000000
            assert r["pivot"] == original["pivot"] == v["exact_pivot"]
            assert v["transcript"] == original["transcript"] and v["shared_mark_sha256"] == original["tape"]
            assert v["exact_head_level_checks"] == original["armed_head_levels"]
            blob = bytes.fromhex(r["emitted_FP32_le_hex"])
            assert len(blob) == 4*128*4 and digest(blob) == r["output_sha256"] == issued["output_words_sha256"] == v["output_sha256"]
            assert r["V_B"] == g["common_V_B"] and r["norm_B"] == 128
            assert all(u >= x for u, x in zip(r["ordinary_paid"]["ordinary_upper"], v["ordinary_unopened_fraction_directed"],strict=True))
            ledger, exact, pivot = r["ledger"],r["packed_exact_K_ledger"],r["pivot_reads"]
            assert sum(ledger.values())+sum(exact.values()) == r["paid_K_B"]
            assert sum(pivot["index"].values())+sum(pivot["exact"].values()) == pivot["K_B"]
            assert ledger["fine_codes"] == 32*r["native_rows_with_fine_codes"]
            assert pivot["index"]["fine_codes"] == 32*pivot["fine_rows"] == 128*r["pivot_fine_lines"]
            assert r["full_BF16_K_B"] == n*256 and exact["raw_suffix"] == (n-m)*256
            assert exact["signed_mantissas"] == 128*r["unique_pool_rows"]
            assert r["exact_B_if_unpacked"] == (n-m+r["unique_pool_rows"])*256
            assert ledger["directory"] == 128 and ledger["coarse_bank"] == 132096
            assert ledger["frontier"] == (m//256+bool(m%256))*384
            resident = r["resident_K"]
            assert resident["coarse_banks_B"] == count*132096 and resident["directory_B"] == 128
            assert resident["joint_B"] == count*384*(m//128+m//256)
            assert resident["conditional_B"] == count*32*16*(m//256)
            assert r["resident_K_B"] == sum(resident.values())
            values[str(count)] = dict(offset_to_bank=slots[chosen]-65088,distance=abs(slots[chosen]-(n-1)),
                paid_K_B=r["paid_K_B"],pivot_K_B=pivot["K_B"],pivot_fine_rows=pivot["fine_rows"],
                fine_rows=r["native_rows_with_fine_codes"],sealed_exact_rows=r["unique_pool_rows"],
                exact_pivot_pool_rows=r["pivot_pool_rows"], V_B=r["V_B"],norm_B=r["norm_B"],
                ordinary_upper=max(r["ordinary_paid"]["ordinary_upper"]),observed_ordinary_upper=max(v["ordinary_unopened_fraction_directed"]))
        rows.append(values)
    return rows


def price(paid, count, rows, life):
    pub = paid["publication"]
    previous = 0
    stage = []
    for rec in pub:
        m = rec["pool"]
        joint = 384*count*((m//128+m//256)-(previous//128+previous//256))
        conditional = 32*16*count*(m//256-previous//256)
        books = 132096*count if previous == 0 else 0
        coarse = 128+joint+conditional+books
        assert rec["coarse_transfers_B"] == coarse
        assert rec["old_packed_K_B"] == sum(rec["old_packed_K_ledger"].values())
        packed = sum(v for k,v in rec["packed"].items() if k.endswith(("_write_B","_reread_B")))
        stage.append(dict(offset=rec["offset"],joint_write_B=joint,witness_write_B=conditional,
            book_write_B=books,directory_write_B=128,coarse_B=coarse,packed_B=packed,
            fine_B=rec["fine_transfers_B"],old_packed_read_B=rec["old_packed_K_B"]))
        previous = m
    assert [x["offset"] for x in stage] == [0,127,255,383]
    last = rows[-1]
    raw_tail = (rows[0]["true_position"]+1-rows[0]["pool"]+last["offset"])*256
    common_v_publish = (last["true_position"]+1)*256
    common_norm_publish = sum(s["value_norm_write_B"] for s in pub)
    assert common_norm_publish == 4*128
    own_pub = raw_tail+sum(s["coarse_B"]+s["packed_B"]+s["fine_B"]+s["old_packed_read_B"] for s in stage)
    budgets = {}
    for label in ("candidate", "full", "split", "signed"):
        values = [(r[str(count)]["paid_K_B"] if label == "candidate" else r[label+"_B"],r["offset"]) for r in rows]
        summary = dist(values)
        if label == "candidate":
            publication = own_pub
        elif label == "full":
            publication = common_v_publish
        else:
            base = life["lifecycle"]["2+1+1" if label == "split" else "signed"]
            publication = raw_tail+base["new_K_data_B"]+base["directory_write_B"]
            assert publication+common_v_publish+common_norm_publish == base["direct_fused_total_B"]
        qkv = [((k+r["full_B"]) if label == "full" else (k+r[str(count)]["V_B"]+128),off)
               for (k,off),r in zip(values,rows,strict=True)]
        summary.update(fused_K_publication_B=publication, fused_K_lifecycle_B=summary["sum"]+publication,
            paired_candidate_wins=sum(r[str(count)]["paid_K_B"] < k for (k,_),r in zip(values,rows,strict=True)),
            dense_V_for_full_common_V_otherwise_KV_p95_B=dist(qkv)["p95"],
            fused_KV_lifecycle_B=sum(k for k,_ in qkv)+publication+common_v_publish+(0 if label=="full" else common_norm_publish))
        budgets[label] = summary
    k = str(count)
    anchor = [r for r in rows if r[k]["distance"] == 0]
    offgrid = [r for r in rows if r[k]["distance"] > 0]
    return dict(costs=budgets, stage=stage, peak_resident_K_B=max(r["resident_K_B"] for r in paid["rows"]),
        peak_resident_index_B=max(sum(v for name,v in r["resident_K"].items() if name not in ("exact_packed_B","exact_suffix_B")) for r in paid["rows"]),
        peak_resident_witness_streams_B=max(r["resident_K"]["conditional_B"] for r in paid["rows"]),
        prospective_anchor_offsets=[r["offset"] for r in anchor],
        measured_anchor_K_B=dist([(r[k]["paid_K_B"],r["offset"]) for r in anchor]),
        remaining_offgrid_K_B=dist([(r[k]["paid_K_B"],r["offset"]) for r in offgrid]),
        full_fine_calls=sum(r[k]["fine_rows"]==r["pool"] for r in rows),
        all_heads_ordinary_upper_at_most_2p5pct=sum(r[k]["ordinary_upper"]<=.025 for r in rows),
        all_heads_realized_ordinary_at_most_2p5pct=sum(r[k]["observed_ordinary_upper"]<=.025 for r in rows),
        further_candidate_raw_K_input_if_unfused_B=sum(s["input_raw_K_if_reread_B"] for s in pub))


def main():
    parser = argparse.ArgumentParser()
    for key in ("repo","later","mpfr","phase","out"):
        parser.add_argument(key,type=Path)
    args = parser.parse_args()
    root = args.repo/"artifacts/kv-cache-reuse/rolling-pilots/fresh-holdout"
    rolling, words, life = base_comparators(root)
    cases = {}
    sources = {}
    for count,name in ((2,"phase-two"),(9,"phase-nine")):
        d = args.phase/name
        paid, verified = read(d/"paid.json"),read(d/"verification.json")
        assert tuple(paid["schedule"]) == OFFSETS and tuple(paid["regional_phase_positions"]) == SLOTS[count]
        assert len(paid["rows"]) == len(verified["rows"]) == len(OFFSETS)
        assert paid["archive_sha256"] == LATER and len(paid["coarse_bank_sha256"]) == count
        cases[count] = paid,verified
        sources[name] = {f:file_digest(d/f) for f in ("paid.json","verification.json","isolated_paid_hull.py")}
    for field in ("phases","basis_sha256","widths_sha256","exponent_bank_sha256","calibration"):
        assert cases[2][0][field] == cases[9][0][field]
    assert tuple(cases[9][0]["phases"]) == SLOTS[2]
    assert cases[2][0]["coarse_bank_sha256"] == [cases[9][0]["coarse_bank_sha256"][i] for i in (0,-1)]
    rows = independently_verify_queries(cases,rolling,words,life,args.later,args.mpfr)
    answer = dict(phase_input_hashes=sources, exact_dense_directed_head_level_checks=sum(r["visits"] for r in rows),
        original_emitted_FP32_words_matched=22*4*128, archive_sha256=LATER, baseline_hashes=REFS,
        two=price(cases[2][0],2,rows,life),nine=price(cases[9][0],9,rows,life), rows=rows)
    args.out.write_text(json.dumps(answer,sort_keys=True,indent=2)+"\n")


if __name__ == "__main__":
    main()
