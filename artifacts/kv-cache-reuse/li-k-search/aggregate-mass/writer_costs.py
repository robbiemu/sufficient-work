"""Price growing publication and cold calls under two explicit global snapshot schedules."""
import argparse
import json
from pathlib import Path
import tracemalloc
import zlib

import panel
import replay
from moment import DIM, HERE, LEAF, LINE, aligned, block_summary
from progressive import Writer
from geometry import packed_codes,unpack_codes
from run import CAPTURE, KINDS, ROW_BYTES, SealSource, digest, writer_extra


def sequential(raw):
    coded=zlib.compress(raw,level=9)
    assert zlib.decompress(coded)==raw
    return min(len(aligned(raw)),LINE+len(aligned(coded)))


def archive(header,blocks):
    # One charged read of the standard raw sealed prefix, then both formats
    # are created in temporary storage. The final winner is emitted once.
    src=header+b"".join(b.endpoints+b.high+b.low for b in blocks)
    nibbles=[]
    for start in range(LINE,len(src),8704):
        data=src[start:start+8704]
        codes=4*unpack_codes(data[512:4608],2,LEAF)+unpack_codes(data[4608:],2,LEAF)
        nibbles.append(data[:512]+packed_codes(codes,4).tobytes())
    alt=header+b"".join(nibbles)
    chosen=min(sequential(src),sequential(alt))
    return {"seal":len(blocks),"raw_snapshot_read_B":len(src),"global_snapshot_write_B":chosen,
            "bytes_fed_to_two_DEFLATE_candidates":len(src)+len(alt)}


def add_cost(records):
    return sum(r["raw_snapshot_read_B"]+r["global_snapshot_write_B"] for r in records)


def run(layer,capture,resultdir):
    data,source_hash=replay.load(capture,layer)
    prior=json.loads((resultdir/f"receipt-{layer:02}.json").read_text())
    sensitivity=json.loads((resultdir/f"incremental-{layer:02}.json").read_text())
    assert prior["capture_sha256"]==sensitivity["capture_sha256"]==source_hash
    writer=Writer()
    stage=SealSource(data["key_words"])
    requests={}
    for c in prior["calls"]:
        requests.setdefault(c["pool"]//LEAF,c["base_writer"]["best_global_full_index_B"])
    events=[]
    peak={4:0,16:0}
    key_archive=[]
    until=max(c["rows"] for c in prior["calls"])
    for n in range(1,until+1):
        old=len(writer.blocks)
        writer.append(stage)
        if old!=len(writer.blocks):
            for cells in (4,16):
                tracemalloc.start()
                block_summary(stage.buffer,writer.blocks[-1],cells)
                _,p=tracemalloc.get_traced_memory()
                tracemalloc.stop()
                peak[cells]=max(peak[cells],p)
            row=archive(writer.header,writer.blocks)
            events.append(row)
            if len(writer.blocks) in requests:
                assert requests[len(writer.blocks)]==row["global_snapshot_write_B"]
        if n in (4097,4098,16385,16386):
            raw=data["key_words"][:n].astype("<u2").tobytes()
            key_archive.append({"rows":n,"source_read_B":len(raw),"whole_packed_K_write_B":sequential(raw)})
    g=len(writer.blocks)
    original=stage.read_B
    raw_writes=g*8704
    header_reads=g*LINE
    header_writes=(g+1)*LINE
    raw_writer=original+raw_writes+header_reads+header_writes
    selected=[e for e in events if e["seal"] in requests]
    snapshots={"two_requested_pool_prefixes":add_cost(selected),"every_seal":add_cost(events)}
    extra=writer_extra([None]*g)["extra_publish_and_RMW_B"]
    base=prior["calls"][-1]["base_writer"]
    lazy_writer=sum(base[k] for k in ("raw_K_refetched_at_seals_B","packet_body_writes_B","directory_line_writes_B",
                                     "directory_prior_line_reads_B","prefix_header_writes_including_initial_B",
                                     "prefix_header_reads_at_seals_B"))
    optional=g*LEAF*(ROW_BYTES+2)
    rows={}
    for kind in KINDS:
        norm=optional if kind=="RMS_value" else 0
        summary={}
        for label in ("coarse_batched_spectrum","coarse_batched_caps","fine_batched_spectrum","fine_batched_caps",
                      "same_mark_per_key_caps","no_mark_per_key_spectrum","no_mark_per_key_caps",
                      "frozen_fine_closure","raw_allK_selectV","compressed_allK_selectV"):
            costs=[]
            for j,(c,ss) in enumerate(zip(prior["calls"],sensitivity["calls"])):
                bucket=c["arms"][1]["closures"][kind]["moment"]["controls"]
                if label in ("frozen_fine_closure","raw_allK_selectV","compressed_allK_selectV"):
                    field={"frozen_fine_closure":"frozen_eager_4bit_B","raw_allK_selectV":"raw_allK_select_V_B",
                           "compressed_allK_selectV":"compressed_allK_select_V_B"}[label]
                    cost=bucket[field]
                elif "per_key" in label:
                    marked=label=="same_mark_per_key_caps"
                    mode=next(x for x in ss["modes"] if x["mark_stage"]==marked)
                    name="moment" if "spectrum" in label else "cap"
                    cost=mode["results"][name][kind]["cold_including_external_tape_B"]
                else:
                    bins=4 if label.startswith("coarse") else 16
                    arm=next(a for a in c["arms"] if a["cells"]==bins)
                    name="moment" if "spectrum" in label else "cap"
                    cost=arm["closures"][kind][name]["cold_including_external_tape_B"]
                costs.append(cost)
                if label=="compressed_allK_selectV":
                    cmp=c["arms"][1]["closures"][kind]["moment"]["controls"]
                    assert cmp["raw_allK_select_V_B"]-cmp["compressed_allK_select_V_B"]==(
                        key_archive[j]["source_read_B"]-key_archive[j]["whole_packed_K_write_B"])
            bills={}
            for schedule,snapshot in snapshots.items():
                if label.startswith("coarse"):
                    published=lazy_writer
                elif label=="raw_allK_selectV":
                    published=0
                elif label=="compressed_allK_selectV":
                    published=sum(r["source_read_B"]+r["whole_packed_K_write_B"] for r in key_archive)
                else:
                    published=raw_writer+snapshot
                published+=norm+(extra if "spectrum" in label else 0)
                bills[schedule]={"index_build_reads_writes_B":published,"four_queries_plus_index_build_B":sum(costs)+published}
            summary[label]={"four_cold_queries_B":sum(costs),"call_B":costs,"schedules":bills}
        rows[kind]=summary
    return {"layer":layer,"source_sha256":source_hash,"writer_source_sha256":digest(Path(__file__).read_bytes()),
            "original_BF16_K_and_V_append_B_common_all_methods":until*2*ROW_BYTES,
            "optional_value_norm_source_plus_publish_B":optional,
            "raw_fine_writer":{"original_K_refetch_B":original,"immutable_raw_fourbit_writes_B":raw_writes,
                               "descriptor_prior_reads_B":header_reads,"descriptor_writes_B":header_writes},
            "fine_global_archive_events":events,"full_K_archive_events":key_archive,
            "global_fine_publication_extra_by_schedule_B":snapshots,
            "spectral_extra_cumulative_publication_reads_writes_B":extra,
            "spectral_two_dense_integer_matmuls_MAcc_per_seal":2*DIM**3,
            "spectral_dense_integer_matmuls_MAcc_through_last_prefix":g*2*DIM**3,
            "block_summary_max_traced_temporary_B_excluding_prepaid_source_and_input_packet":peak,
            "query_and_publication":rows}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--capture",type=Path,default=CAPTURE)
    p.add_argument("--manifest-sha256",default=replay.MANIFEST)
    p.add_argument("--receipts",type=Path,default=HERE)
    p.add_argument("--layer",type=int,required=True,choices=(0,13,27))
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    replay.MANIFEST=a.manifest_sha256
    panel.validate(a.capture,a.manifest_sha256,a.layer)
    panel.save(a.output,run(a.layer,a.capture,a.receipts))
