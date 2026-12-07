from collections import Counter
from itertools import accumulate
import struct
import zlib

import numpy as np

import exact_formats as codec
import check_mass_formats as packed_de
from independent_reader import PAGE, align, cli, load, read_job, regenerate


def line_writes(first, end):
    return 128 * len({0, *range(first // 128, (end - 1) // 128 + 1)})


def trailer_refs(tokens, count):
    last = {}
    refs = np.zeros(count, dtype="u1")
    for i, token in enumerate(tokens):
        t = int(token)
        if t in last:
            refs[i] = i - last[t]
        last[t] = i
    refs_raw = refs.tobytes()
    compressed = zlib.compress(refs_raw, 6)
    if len(compressed) < len(refs_raw):
        return refs, 3, compressed
    return refs, 2, refs_raw


def marshal(rows, pages):
    header = struct.pack("<8sIII", b"QKVPG001", rows.shape[1], len(pages), PAGE)
    entries = []
    blob = bytearray()
    lengths, predictors = [], Counter()
    for payload, mode, predictor, refs in pages:
        entries.append(struct.pack("<IBBH", len(payload), mode, predictor, len(refs)))
        combined = payload + refs
        record_size = align(len(combined))
        blob.extend(combined.ljust(record_size,b"\0"))
        lengths.append(record_size)
        predictors[predictor] += 1
    header += b"".join(entries)
    header = header.ljust(align(len(header)), b"\0")
    decoded, decode_counts = codec.unpack_pages(header, blob)
    np.testing.assert_array_equal(decoded, rows)
    assert sum(lengths) == len(blob)
    return header, blob, lengths, predictors, decode_counts


def page_layouts(rows, token_ids, extra):
    forms = {name:[] for name in ("literal","mixed","previous","same_token")}
    prev_ref = np.ones(PAGE,dtype="u1")
    prev_ref[0] = 0
    for at in range(0, len(rows), PAGE):
        page_slice = slice(at,at+PAGE)
        source = rows[page_slice]
        token_ref, ref_tag, wire_refs = trailer_refs(token_ids[page_slice], PAGE)
        literal = codec.literal_page(source)
        previous = codec.predictive_page(source, prev_ref, 1)
        same_token = codec.predictive_page(source, token_ref, ref_tag, wire_refs)
        winner = min([literal,previous,same_token], key=lambda row:align(len(row[0])+len(row[3])))
        forms["literal"].append(literal)
        forms["mixed"].append(winner)
        if extra:
            forms["previous"].append(previous)
            forms["same_token"].append(same_token)
    specs = {}
    for label, pages in forms.items():
        if not pages:
            continue
        header, stream, records, bits, compare = marshal(rows, pages)
        if extra:
            print(label, len(header)+len(stream), bits, compare, flush=True)
        specs[label] = tuple([0,*accumulate(records)])
    return specs


def full_packed(post, cache_type, reader_type):
    packed = []
    for group in range(2):
        cache = cache_type()
        cache.append(post[:,group])
        reader = reader_type(cache)
        assert len(cache.metadata()) == align(32 + 8*(len(cache.entries)+1))
        offsets = tuple(int(x) >> 16 for x in reader.entries)
        assert offsets[-1] == len(cache.stream)
        for p in range(len(post)//PAGE):
            reveal = reader.reveal(p,*reader.peek(p),packed_de.packed.REGIONS)
            np.testing.assert_array_equal(reveal,post[p*PAGE:(p+1)*PAGE,group])
        assert reader.prefix + reader.raw + reader.suffix == len(cache.stream)
        packed.append(offsets)
    return packed


def reconstructed_layouts(tokens, pre, post, value, nsealed):
    source = {"pre":pre, "post":post, "value":value}
    pages = {}
    for label, data in source.items():
        cols = data[:nsealed].reshape(nsealed,256)
        pages[label,"split"] = page_layouts(cols,tokens,False)
        if label in ("pre","post"):
            print("direct",label,flush=True)
            merged = np.concatenate((cols, value[:nsealed].reshape(nsealed,256)),axis=1)
            pages[label,"joint"] = page_layouts(merged,tokens,True)
    np.testing.assert_array_equal(regenerate(pre[:nsealed],np.arange(nsealed)),post[:nsealed])
    packed_first = full_packed(post[:nsealed],lambda: packed_de.packed.Cache(first_dictionary=True),packed_de.packed.Reader)
    packed_deflate = full_packed(post[:nsealed],packed_de.DeflateCache,packed_de.DeflateReader)
    layouts = {}
    for label in ("pre","post"):
        for shape in ("joint","split"):
            for mode in ("literal","mixed"):
                fl = [(pages[label,shape][mode], 20, 8, False)]
                if shape == "split":
                    fl.append((pages["value","split"][mode],20,8,False))
                layouts[f"{label}_{mode}_{shape}"] = fl
    for kind, records in (("first",packed_first),("deflate",packed_deflate)):
        layouts[f"packed_{kind}_key_literal_value"] = [
            (pages["value","split"]["literal"],20,8,False),
            *((bank,32,8,True) for bank in records),
        ]
    return layouts


def measure(layout, n, kind):
    sealed = max(0,(n-64)//128)*128
    pages = sealed // 128
    prefix = sum(x[0][pages] for x in layout)
    directory = sum(align(base+width*(pages+terminal)) for _,base,width,terminal in layout)
    directory_writes = sum(
        line_writes(base+width*i,base+width*(i+1+terminal))
        for _,base,width,terminal in layout for i in range(pages)
    )
    uploads = 1024*n + (640*n if kind == "pre" else 0)
    input_read_at_seal = (640+512 if kind == "pre" else 1024) * sealed
    return {
        "external_read_bytes":directory+prefix+(n-sealed)*1024,
        "directory_bytes":directory,
        "payload_bytes":prefix,
        "raw_tail_bytes":(n-sealed)*1024,
        "writer_read_bytes":input_read_at_seal,
        "writer_written_bytes":uploads+prefix+directory_writes,
        "directory_write_bytes":directory_writes,
    }


def check(inputs,kind,name,r):
    tokens,pre,post,value,prefill,_,_,_=read_job(inputs,kind,name)
    layouts = reconstructed_layouts(tokens,pre,post,value,(len(tokens)-64)//128*128)
    n_tot = len(tokens)
    n_pr = {k:measure(m,prefill,k.split("_")[0]) for k,m in layouts.items()}
    n_fn = {k:measure(m,n_tot,k.split("_")[0]) for k,m in layouts.items()}
    ledger = {}
    oracle = 0
    for seal in r["seals"]:
        for k,layout in layouts.items():
            snapshot = measure(layout,seal["visible_rows"],k.split("_")[0])
            assert all(v==seal["exact"][k][f] for f,v in snapshot.items()), (k,seal)
    for call in r["calls"]:
        n = call["position"] + 1
        scans = {k:measure(layout,n,k.split("_")[0])["external_read_bytes"] for k,layout in layouts.items()}
        assert scans == call["exact_bytes"]
        ledger[n] = scans
        oracle += min(scans.values())
    totals = {}
    for k in layouts:
        prefill_read = n_pr[k]["writer_read_bytes"]
        prefill_write = n_pr[k]["writer_written_bytes"]
        fin_read = n_fn[k]["writer_read_bytes"]
        fin_write = n_fn[k]["writer_written_bytes"]
        assert all(v==r["final_exact_comparators"][k][f] for f,v in n_fn[k].items())
        scan = sum(row[k] for row in ledger.values())
        totals[k] = total = scan + fin_read + fin_write
        assert r["exact_totals"][k] == {
            "prefill_writer_bytes":prefill_read+prefill_write,
            "decode_reads":scan,
            "append_writer_read_bytes":fin_read-prefill_read,
            "append_writer_written_bytes":fin_write-prefill_write,
            "lifetime_bytes":total,
        }
    floor = oracle + (n_tot-prefill)*1024
    chosen = min(totals,key=totals.get)
    assert r["best_fixed_exact"] == chosen
    assert r["optimistic_exact_lifetime_floor_bytes"] == floor
    print(kind,name,chosen,totals[chosen],f"floor={floor}",f"writer={n_fn[chosen]['writer_read_bytes']+n_fn[chosen]['writer_written_bytes']}",f"scan={sum(row[chosen] for row in ledger.values())}",flush=True)


if __name__ == "__main__":
    inputs = cli()
    evidence = load(inputs.artifact / "evidence.json.gz")
    for name in ("pg19-test-26493-16384","ruler-niah_multikey_1-seed-41-16384"):
        check(inputs,"holdout",name,evidence["results"][f"holdout:{name}"])

