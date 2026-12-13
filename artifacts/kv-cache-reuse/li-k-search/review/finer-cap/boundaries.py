"""Boundary challenges for all 256 codes, signed arithmetic, exact wire extents and seal entry."""
import argparse
from hashlib import sha256
from pathlib import Path
import sys
import tempfile
import zlib

import numpy as np

from archive_review import (D,ENDPOINT,I64,MAX_COUNT,RAW,ROW,SUBJECT,Invalid,aligned,candidates,decoded_words,
    descriptor,field,frame_wire,grid,invert_frame,make_block,obtain,padded,root_fields,upper_scores,write)
from decision_review import KINDS,cold
from arithmetic import scalar_norms

sys.path.insert(0,str(SUBJECT))
import archive8 as subject
import reader8 as issuer


def bf(values):
    words = np.asarray(values,dtype="<f4").view("<u4")
    assert not np.any(words & 65535)
    return (words >> 16).astype("<u2")


def rejected(fn, *args):
    try:
        fn(*args)
    except (AssertionError,ValueError,OverflowError):
        return
    raise AssertionError(f"accepted invalid input: {fn.__name__}")


def reference(raw, q, e):
    lo,hi = decoded_words(np.frombuffer(raw,"<u2",count=2*D).reshape(2,D),e)
    code = np.frombuffer(raw,np.uint8,offset=ENDPOINT).reshape(D,D)
    answer = []
    for row in code:
        scores = []
        for h in q:
            numerator = 0
            for x,t,a,b in zip(row,h,lo,hi,strict=True):
                first = 256*int(a)+int(x)*(int(b)-int(a))
                last = first+int(b)-int(a)
                numerator += max(int(t)*first,int(t)*last)
            whole,remainder=divmod(numerator,256)
            scores.append(whole+int(remainder>0))
        answer.append(scores)
    return np.array(answer,dtype=object)


def numerical():
    values = np.zeros((D,D),dtype=np.int64)
    for j in range(3):
        values[1,j] = 256
        values[2:,j] = [(126*j+i)%255+1 for i in range(126)]
    values[:,3] = -values[:,0]
    values[0,5],values[2:,6],values[2,7] = -1,1,-1
    w = bf(values)
    w[0,4],w[1,5],w[1,6],w[0,7] = 0x8000,0x8000,0x8000,0x8000
    raw,e = make_block(w)
    ours = subject.seal8(w)
    assert (ours[0].canonical(),ours[1]) == (raw,e)
    ep = np.frombuffer(raw,"<u2",count=256).reshape(2,D)
    assert ep[:,4].tolist() == [32768,32768] and ep[1,5]==32768 and ep[0,6]==0 and ep[1,7]==32768
    q = np.zeros((2,D),dtype=np.int64)
    q[0,:8],q[1,:8] = (5,-7,3,-1,2,3,-1,1),(-17,19,-43,1,0,-1,5,2)
    u,promoted = issuer.supports(ours[0],q,e)
    assert not promoted and np.array_equal(reference(raw,q,e),u) and np.array_equal(u,upper_scores(raw,q,e))
    assert np.all(u >= decoded_words(w,e) @ q.T)
    old_projection = upper_scores(raw,q,e,16)
    assert np.all(u<=old_projection)
    codes = np.frombuffer(raw,np.uint8,offset=ENDPOINT).reshape(D,D)
    assert set(codes[:,:3].ravel())==set(range(256))
    points = decoded_words(w,e)
    for j in range(D):
        low,high = min(map(int,points[:,j])),max(map(int,points[:,j]))
        for i,x in enumerate(points[:,j]):
            expected = min(255,(256*(int(x)-low))//(high-low)) if high>low else 0
            assert int(codes[i,j]) == expected
    # Check the adjacent representable BF16 value below +2^53 and both signed conversion cutoffs.
    largest = 255 << 45
    vals = np.zeros((D,D),dtype=np.int64)
    vals[0,0],vals[1:,0],vals[0,1],vals[1:,1],vals[0,2] = -largest,largest,largest,-largest,1
    raw_w,e2 = make_block(bf(vals))
    tm,tg=subject.seal8(bf(vals))
    assert tg==e2==0 and tm.canonical()==raw_w
    wq=np.zeros((2,D),dtype=np.int64)
    wq[0,:3],wq[1,:3]=[23,19,-1],[-37,-29,1]
    out,promoted=issuer.supports(tm,wq,e2)
    assert promoted and np.array_equal(out,reference(raw_w,wq,e2)) and np.array_equal(out,upper_scores(raw_w,wq,e2))
    guards=[]
    for cutoff in (1<<53,129<<46):
        for sign in (1,-1):
            source = np.zeros_like(vals)
            source[0,0],source[0,1]=sign*cutoff,1
            rejected(subject.seal8,bf(source))
            rejected(make_block,bf(source))
            guards.append(sign*cutoff)
    for bad in (0x7f80,0xff80,0x7fc1):
        words=np.zeros((D,D),dtype="<u2")
        words[0,0]=bad
        rejected(subject.seal8,words)
        rejected(make_block,words)
    words[0,0],words[0,1]=0x0001,0x7f7f
    rejected(subject.seal8,words)
    rejected(make_block,words)
    over = np.zeros_like(vals)
    over[0,0],over[0,1]=1<<40,1
    cap,g=subject.seal8(bf(over))
    wide=np.zeros_like(q)
    wide[0,0]=1<<23
    rejected(issuer.supports,cap,wide,g)
    rejected(upper_scores,cap.canonical(),wide,g)
    return {"all_codes_present":len(set(codes.ravel())),"independent_scalar_cell_checks":D*D,
        "mixed_sign_raw_supports_checked":u.size,"promoted_supports_checked":out.size,
        "signed_zero_endpoint_words_by_column":ep[:,4:8].T.tolist(),
        "largest_admitted_BF16_grid0_integer":largest,"rejected_grid0_integers":guards,
        "largest_writer_numerator_in_wide_fixture":256*2*largest,
        "wide_support_min_max":[int(out.min()),int(out.max())],"out_of_table_upper_rejected":2**63}


def replace(raw, offset, data):
    return raw[:offset]+data+raw[offset+len(data):]


def frame_tests():
    raw = bytes(RAW)
    checksum=sha256(raw).digest()
    encoded=zlib.compress(raw,9)
    z=lambda s:frame_wire(0,0,0,1,s,checksum)
    good=z(encoded)
    orig = subject.restore_frame(good,0)
    assert orig[0].canonical()==invert_frame(good,0)[0]==raw
    malformed = {"wrong_magic":replace(good,0,b"C4F1"),"version":replace(good,4,b"\2"),
        "layout":replace(good,5,b"\2"),"codec":replace(good,6,b"\2"),"bits":replace(good,7,b"\4"),
        "shape":replace(good,8,field(127,2)),"ordinal":replace(good,12,field(1,4)),
        "grid":replace(good,16,field(-134,2,True)),"reserved":replace(good,18,b"\1"),
        "raw_length":replace(good,24,field(RAW-1,4)),"aligned_length":replace(good,28,field(len(good)+D,4)),
        "digest":replace(good,32,bytes([good[32]^1])),"header_fill":replace(good,64,b"\1"),
        "payload_fill":replace(good,len(good)-1,b"\1"),"truncated_frame":good[:-1],
        "short_inflated":z(zlib.compress(raw[:-1],9)),"long_inflated":z(zlib.compress(raw+b"\0",9)),
        "truncated_zlib":z(encoded[:-1]),"excess_zlib_byte":z(encoded+b"\0"),
        "two_zlib_streams":z(encoded+encoded),"empty_zlib_stream":z(zlib.compress(b"",9)),
        "literal_short":frame_wire(0,0,0,0,raw[:-1],checksum),
        "literal_long":frame_wire(0,0,0,0,raw+b"\0",checksum)}
    for bad in malformed.values():
        rejected(invert_frame,bad,0)
        rejected(subject.restore_frame,bad,0)
    assert zlib.decompress(encoded+b"\0")==raw
    rng=np.random.default_rng(612920)
    noisy=rng.bytes(RAW)
    tie=None
    for tail in range(16,321,16):
        candidate=noisy[:-tail]+bytes(tail)
        data,choice,rows=candidates(candidate,0,0)
        if rows[0]["frame_B"]==rows[1]["frame_B"] and choice["layout"]==choice["encoding"]==0:
            assert choice==subject.choose(subject.CellBlock(candidate[:ENDPOINT],candidate[ENDPOINT:]),0,0)[1]["selected"]
            assert invert_frame(data,0)[0]==candidate
            tie={"zero_suffix":tail,"aligned_extent":len(data),"literal_payload_B":RAW,
                 "compressed_payload_B":rows[1]["payload_B"],"chosen_layout_codec":[0,0]}
            break
    assert tie is not None
    return {"strict_rejections_by_both":list(malformed),"plain_inflater_accepts_extra_byte":True,"literal_tie":tie}


def directories():
    template = bf(np.column_stack((np.zeros(D,dtype="i8"),np.ones(D,dtype="i8"),np.zeros((D,D-2),dtype="i8"))))
    raw,exp=make_block(template)
    value=bf(np.tile(np.arange(D,dtype="i8")%5-2,(D,1)))
    q=np.zeros((2,D),dtype=np.int64)
    q[:,0]=[1,-1]
    qwords=bf(q)
    runs=[]
    with tempfile.TemporaryDirectory() as temp:
        home=Path(temp)
        live=subject.Writer(home/"live")
        (home/"norms.bin").write_bytes(b"")
        (home/"root-000.bin").write_bytes(descriptor(0,0,0))
        (home/"ends-000.bin").write_bytes(b"")
        (home/"frames.bin").write_bytes(b"")
        ends=[]
        pg = (0,1,16,17)
        snapshots={0:b""}
        ledgers={}
        for g in range(18):
            if g:
                selected,_,_=candidates(raw,g-1,exp)
                start=ends[-1] if ends else 0
                ends.append(start+len(selected))
                packet=scalar_norms(value)[0].astype("<u2").tobytes()
                with (home/"norms.bin").open("ab") as n, (home/"frames.bin").open("ab") as b:
                    n.write(packet)
                    b.write(selected)
                row=live.append(subject.CellBlock(raw[:ENDPOINT],raw[ENDPOINT:]),exp,D*ROW)
                assert row["writer"]["directory_prior_line_read_B"] == (D if (g-1)%16 else 0)
                if g in pg:
                    d=descriptor(g,exp,ends[-1])
                    p=padded(b"".join(field(t,8) for t in ends))
                    (home/f"root-{g:03}.bin").write_bytes(d)
                    (home/f"ends-{g:03}.bin").write_bytes(p)
                    assert (live.root.read_bytes(),live.ends.read_bytes())==(d,p)
                    ledgers[g]=row["writer"]
                    snapshots[g]=(home/"norms.bin").read_bytes()
            if g not in pg:
                continue
            ns={0:(1,63,64,191),1:(192,),16:(2239,),17:(2240,)}[g]
            for n in ns:
                k_source=np.resize(template,(n,D)).astype("<u2").tobytes()
                v_source=np.resize(value,(n,D)).astype("<u2").tobytes()
                for name,source in (("causal_K",k_source),("K",k_source),("causal_V",v_source),("V",v_source)):
                    (home/name).write_bytes(source)
                assert max(0,(n-64)//D)==g
                for kind in KINDS:
                    model,_,orders,outputs,_,_ = cold(home,kind,n,qwords)
                    actual,_,result,_,_,visits,_ = issuer.cold8(kind,0,n,qwords,live,home)
                    assert all(actual[key]==model[key] for key in model)
                    assert all(np.array_equal(z[0],t[0]) and np.array_equal(z[1],t[1])
                               for z,t in zip(outputs,result,strict=True))
                    expected_order=[orders[k] for k in ("K_first_paid_order","V_first_paid_order",
                                                         "head0_retained_order","head1_retained_order")]
                    assert all(np.array_equal(e,s) for e,s in zip(expected_order,visits,strict=True))
                    assert not any(x["new_pool_keys"] for x in actual["opening"]["max_search"])
                    if kind==KINDS[0]:
                        required=max(n-g*D,(39*n+39)//40)
                        assert all(len(x[0])==required for x in outputs)
                        assert len(orders["K_first_paid_order"])==required
                    assert np.array_equal(orders["K_first_paid_order"][:n-g*D],np.arange(g*D,n))
                    runs.append({"n":n,"g":g,"tail":n-g*D,"criterion":kind,
                                 "head_checkpoints":[o[2]["additional_K_probes"] for o in outputs],
                                 "K_rows":model["bought_original_K_rows"],"V_rows":model["bought_original_V_rows"],
                                 "cold_B":model["cold_B"],"index_B":model["opening"]["base_code_B"]})
        old,old_bill=obtain(home,16)
        assert len(old)==16 and old_bill["source_bytes"]["fine_directory_B"]==D
        assert subject.read_view(home/"root-016.bin",home/"ends-016.bin",live.body,16)[1]==old_bill
        assert ledgers[16]["directory_prior_line_read_B"]==D and ledgers[17]["directory_prior_line_read_B"]==0
        rb=(home/"root-017.bin").read_bytes(); di=(home/"ends-017.bin").read_bytes(); stream=(home/"frames.bin").read_bytes()
        invalid_roots={"root_version":replace(rb,4,b"\2"),"pointer_width":replace(rb,5,b"\4"),
            "root_fill":rb[:-1]+b"x","root_count_max":descriptor(MAX_COUNT+1,0,(MAX_COUNT+1)*2*D),
            "root_grid":replace(rb,10,field(128,2,True)),"root_directory_extent":replace(rb,24,field(D,8)),
            "root_extent_unaligned":replace(rb,16,field(len(stream)-1,8)),"empty_wrong_grid":descriptor(0,1,0)}
        for bad in invalid_roots.values():
            rejected(root_fields,bad); rejected(subject.parse_root,bad)
        badviews={"short_directory":(rb,di[:-1],stream),"long_directory":(rb,di+b"\0",stream),
            "directory_fill":(rb,di[:-1]+b"x",stream),"unaligned_pointer":(rb,replace(di,0,field(255,8)),stream),
            "nonincreasing":(rb,replace(di,8,di[:8]),stream),"end_beyond":(rb,replace(di,128,field(len(stream)+D,8)),stream),
            "final_end_short":(rb,replace(di,128,field(len(stream)-D,8)),stream),
            "truncated_body":(rb,di,stream[:-1]),"wrong_eligible_count":((home/"root-016.bin").read_bytes(),di,stream),
            "bodies_reordered":(rb,di,stream[ends[0]:ends[1]]+stream[:ends[0]]+stream[ends[1]:]),
            "different_prefix_grid":(replace(rb,10,field(exp-1,2,True)),di,stream)}
        for r,d,b in badviews.values():
            paths=(home/"root-017.bin",home/"ends-017.bin",home/"frames.bin")
            for path,v in zip(paths,(r,d,b),strict=True):
                path.write_bytes(v)
            rejected(obtain,home,17)
            rejected(subject.read_view,*paths,17)
    return {"causal_calls":runs,"root_rejections_by_both":list(invalid_roots),
        "directory_rejections_by_both":list(badviews),"directory_prior_read_B_at_seals_16_and_17":
        [ledgers[i]["directory_prior_line_read_B"] for i in (16,17)]}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    a=ap.parse_args()
    write(a.output,{"numerical":numerical(),"frame":frame_tests(),"directory_and_issuer":directories()})
