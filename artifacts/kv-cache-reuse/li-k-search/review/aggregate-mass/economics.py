"""Independent physical snapshot rebuild and accounting for four declared queries per layer."""
import argparse
import json
from pathlib import Path
import struct

import numpy as np

from arithmetic import D, ROW, block_writer, decode, digest, grid, pad, sequential, summary_wire, writer_layout
from reader import KINDS


def layer_cost(panel, capture, receiptdir, layer):
    root=Path(__file__).resolve().parent
    checked=json.loads((root/f"{panel}-{layer:02}.json").read_text())
    if (receiptdir/f"writer-{layer:02}.json").exists():
        old=json.loads((receiptdir/f"writer-{layer:02}.json").read_text())
    else:
        old=None
    source=capture/f"layer-{layer:02}.npz"
    assert digest(source.read_bytes())==checked["layer_sha256"]
    with np.load(source,allow_pickle=False) as file:
        keys=file["key_words"]
    g=(len(keys)-64)//D
    assert g==127
    ints=decode(keys,grid(keys))
    blocks=[block_writer(keys[i:i+D],ints[i:i+D]) for i in range(0,g*D,D)]
    # Each immutable 8,704-byte raw block is present. One input read feeds both compressed layouts.
    planes=bytearray()
    nibbles=bytearray()
    grid_so_far=127
    every_snap=0
    two_snap=0
    sum_global_deflate=0
    events=[]
    for i,b in enumerate(blocks,start=1):
        grid_so_far=min(grid_so_far,grid(keys[(i-1)*D:i*D]))
        header=pad(struct.pack("<4sIh",b"LP01",i*D,grid_so_far))
        planes.extend(b.endpoint+b.hiwire+b.lowire)
        nibbles.extend(b.endpoint+b.nibble)
        wo=header+planes
        wi=header+nibbles
        sp,sn=len(sequential(wo)),len(sequential(wi))
        shorter=min(sp,sn)
        read=len(wo)
        assert read==len(wi)==8704*i+D
        if old:
            assert old["fine_global_archive_events"][i-1]==dict(seal=i,raw_snapshot_read_B=read,global_snapshot_write_B=shorter,
                bytes_fed_to_two_DEFLATE_candidates=len(wo)+len(wi))
        every_snap+=read+shorter
        sum_global_deflate+=2*read
        if i in (31,127):
            two_snap+=read+shorter
            events.append({"seal":i,"raw_input_B":read,"published_B":shorter,
                           "chosen_layout":"planes" if sp<=sn else "nibbles"})
    optional=g*D*(ROW+2)
    base_raw_source=g*D*ROW
    raw_pub=g*8704+(2*g+1)*D
    base=base_raw_source+raw_pub
    rpad=len(pad(bytes(2*g)))
    spectrum=g*(256+4*D)+D-rpad
    geometry=writer_layout(blocks,grid_so_far)
    lazy=base_raw_source+(geometry["high_B"]+g*4096)+(2*g*D-geometry["directory_B"])+(2*g+1)*D
    compressed_keys=0
    for j,c in enumerate(checked["calls"]):
        n=c["rows"]
        raw=keys[:n].astype("<u2").tobytes()
        encoded=len(sequential(raw))
        compressed_keys+=len(raw)+encoded
        if old:
            assert old["full_K_archive_events"][j]=={"rows":n,"source_read_B":len(raw),"whole_packed_K_write_B":encoded}
    costs={}
    rows=checked["calls"]
    for kind in KINDS:
        norm=optional if kind==KINDS[1] else 0
        c=costs[kind]={}
        ledgers={
            "coarse_batched_spectrum":([r["cells"]["4"]["results"][kind]["moment"]["cold_B"] for r in rows],lazy+spectrum,lazy+spectrum),
            "coarse_batched_caps":([r["cells"]["4"]["results"][kind]["cap"]["cold_B"] for r in rows],lazy,lazy),
            "fine_batched_spectrum":([r["cells"]["16"]["results"][kind]["moment"]["cold_B"] for r in rows],base+two_snap+spectrum,base+every_snap+spectrum),
            "fine_batched_caps":([r["cells"]["16"]["results"][kind]["cap"]["cold_B"] for r in rows],base+two_snap,base+every_snap),
            "same_mark_per_key_caps":([r["sensitivity"][kind]["marked_cap"]["cold_B"] for r in rows],base+two_snap,base+every_snap),
            "no_mark_per_key_caps":([r["sensitivity"][kind]["unmarked_cap"]["cold_B"] for r in rows],base+two_snap,base+every_snap),
            "no_mark_per_key_spectrum":([r["sensitivity"][kind]["unmarked_moment"]["cold_B"] for r in rows],base+two_snap+spectrum,base+every_snap+spectrum),
            "frozen_fine_closure":([r["controls"][kind]["frozen_eager_4bit_B"] for r in rows],base+two_snap,base+every_snap),
            "raw_allK_selectV":([r["controls"][kind]["raw_allK_select_V_B"] for r in rows],0,0),
            "compressed_allK_selectV":([r["controls"][kind]["compressed_allK_select_V_B"] for r in rows],compressed_keys,compressed_keys)}
        for method,(bills,w2,wa) in ledgers.items():
            c[method]={"four_cold_B":sum(bills),"on_demand_publication_B":w2+norm,"all_seal_publication_B":wa+norm,
                       "on_demand_four_cold_and_publication_B":sum(bills)+w2+norm,
                       "all_seal_four_cold_and_publication_B":sum(bills)+wa+norm}
            if old:
                original=old["query_and_publication"][kind][method]
                assert original["call_B"]==bills and original["four_cold_queries_B"]==sum(bills)
                for tag,writer in (("two_requested_pool_prefixes",w2),("every_seal",wa)):
                    assert original["schedules"][tag]=={"index_build_reads_writes_B":writer+norm,
                            "four_queries_plus_index_build_B":sum(bills)+writer+norm}
    output={"layer":layer,"input_sha256":checked["layer_sha256"],"fine_raw_source_B":base_raw_source,
            "fine_raw_packet_descriptor_publication_B":raw_pub,"extra_spectral_line_reads_writes_B":spectrum,
            "extra_spectral_two_products_MAC":g*2*D**3,"optional_value_source_and_publication_B":optional,
            "global_snapshots_two_requested_B":two_snap,"global_snapshots_every_seal_B":every_snap,
            "every_seal_bytes_passed_to_DEFLATE":sum_global_deflate,"requested_actual_wires":events,
            "last_fine_raw_resident_B":D+g*8704,"last_spectral_resident_B":len(summary_wire(blocks,16)),
            "last_optional_norm_resident_B":2*g*D,"common_raw_KV_ingress_B":2*len(keys)*ROW,"methods":costs}
    if old:
        assert old["spectral_dense_integer_matmuls_MAcc_through_last_prefix"]==output["extra_spectral_two_products_MAC"]
        assert old["spectral_extra_cumulative_publication_reads_writes_B"]==spectrum
        assert old["optional_value_norm_source_plus_publish_B"]==optional
        assert old["original_BF16_K_and_V_append_B_common_all_methods"]==output["common_raw_KV_ingress_B"]
    return output


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--panel",choices=("alice","code"),required=True)
    p.add_argument("--capture",type=Path,required=True)
    p.add_argument("--receipts",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    rows=[layer_cost(args.panel,args.capture,args.receipts,l) for l in (0,13,27)]
    args.output.write_text(json.dumps({"panel":args.panel,"layers":rows},sort_keys=True,indent=2)+"\n")
