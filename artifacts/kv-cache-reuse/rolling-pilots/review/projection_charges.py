"""Rebill the saved distinct-address masks and binary-carry writes."""
import argparse
import base64
import gzip
import hashlib
import json
from pathlib import Path

def readz(path):
    with gzip.open(path) as f:
        return json.load(f)

def bitset(encoded):
    return int.from_bytes(base64.b64decode(encoded),"little")

def main(directory,leaves,reference):
    rec=json.loads((directory/"projection-receipt.json").read_bytes())
    maskfile=directory/"address-masks.json.gz"
    assert hashlib.sha256(maskfile.read_bytes()).hexdigest()==rec["address_masks_sha256"]
    m=readz(maskfile)
    rows=readz(reference)["rows"]
    ex=json.loads(leaves.read_bytes())
    for w1,w2 in zip((rec["writer"][0]["first_leaf_record_hex"],rec["writer"][-1]["last_leaf_record_hex"]),ex):
        assert w1==w2["header_hex"]
    last=0; bills=[]
    for r in rec["writer"]:
        end=r["pool"]
        n=lambda x,j:x//(16<<j)
        expected=[n(end,j)-n(last,j) for j in range((end//16).bit_length())]
        assert expected==r["new_records_by_level"]
        assert sum(expected)*128==r["node_writes_B"] and 256*sum(expected[1:])==r["uncached_two_child_reads_B"]
        last=end
    for r,ref in zip(rec["queries"],rows):
        off=r["offset"]
        assert off==ref["offset"]
        a=m[str(off)]; p=r["pool"]
        h=sum((bitset(x)|bitset(y)).bit_count() for x,y in zip(a["pivot_header_masks"],a["sample_header_masks"]))
        assert h==sum(p//(16<<j) for j in range((p//16).bit_length()))==r["distinct_headers"]
        pr,sa,hi=(bitset(a[k]) for k in ("pivot_rows","proposed_rows","true_rows"))
        assert pr==sa==(1<<p)-1 and hi.bit_count()==r["exact_rows"]
        assert (sa&~hi).bit_count()==r["false_proposals"]
        rhs=ref["replicas"][0]
        events=ref["tree"]["box_paid_pivot"]["addressed_clock"]
        union=hashlib.sha256(bytes((hi>>i)&1 for i in range(p))).hexdigest()
        assert union==rhs["stops"]["entry"]["union_sha256"]==r["transcript"]["union_sha256"]
        assert events["first_entry_sha256"]==r["transcript"]["first_entry_sha256"]
        assert events["exact_heavy_sha256"]==r["transcript"]["heavy_sha256"]
        assert rhs["stops"]["entry"]["levels"]==r["stops"]
        signed=r["paid_signed"]
        signed_B=signed["fixed_K_B"]+128*sum(bitset(s).bit_count() for s in a["paid_signed_masks"].values())
        assert signed_B==signed["total_K_B"]
        raw_B=128*h+7936+256*((sa|pr).bit_count()+r["tail"])
        assert raw_B==r["charged_raw_K_B"] and raw_B>signed_B
        budget=(signed_B-1-(r["tail"]+hi.bit_count())*256-7936-h*128)//256
        assert budget==r["grants"]["extra_false_rows_for_strict_win_given_pivot_and_pilot_headers"]
        bills.append(dict(offset=off,raw_K_B=raw_B,paid_signed_B=signed_B,headers=h,strict_budget=budget))
    print(json.dumps(bills,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for arg in ("directory","leaves","reference"):p.add_argument(arg,type=Path)
    main(**vars(p.parse_args()))
