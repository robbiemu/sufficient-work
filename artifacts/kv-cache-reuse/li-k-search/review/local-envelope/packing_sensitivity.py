"""Lossless alternative packing at the subject's existing packet and stream granularities."""
from fractions import Fraction
import json
from pathlib import Path
import struct
import zlib
import argparse
import numpy as np

from common import BLOCK,DIM,HERE,LINE,SUBJECT,T,digest,dumps,pack,pad,read_layer,unpack
from nested import Online,PLANE,codec

PLAN="43a3f724fbfb768c052b8fe20bafb7e6777db2255734328dcc751beab6998a47"


def transpose(code,width):
    bits=((code[...,None]>>np.arange(width))&1).astype(np.uint8)
    return np.packbits(bits.transpose(2,1,0),bitorder="little").tobytes()


def inverse(wire,width):
    bits=np.unpackbits(np.frombuffer(wire,np.uint8),bitorder="little").reshape(width,DIM,BLOCK)
    return bits.transpose(2,1,0) @ (1<<np.arange(width,dtype=np.uint8))


def layouts(online):
    directory=[];mandatory=[];full=[];codes=[];selected={"raw":0,"original":0,"transposed":0}
    for end,hi,lo,_,_ in online.seals:
        high=unpack(hi,2,BLOCK);low=unpack(lo,2,BLOCK);cell=4*high+low
        four=transpose(cell,4);two=transpose(high,2)
        assert np.array_equal(inverse(four,4),cell) and np.array_equal(inverse(two,2),high)
        full.append(end+four);codes.append(four)
        raw=end+hi
        old=zlib.compress(raw,9)
        alt=zlib.compress(end+two,9)
        choice=min([(len(raw),"raw",raw,0),(len(pad(old)),"original",pad(old),len(old)),
                    (len(pad(alt)),"transposed",pad(alt),len(alt)|(1<<15))],key=lambda x:x[0])
        _,name,body,length=choice
        selected[name]+=1
        directory.append(length);mandatory.append(body)
    dirs=pad(np.array(directory,dtype="<u2").tobytes())
    # Decode using only the declared modes and lengths. Preserve the physical four-row low pages.
    for i,body in enumerate(mandatory):
        n=struct.unpack_from("<H",dirs,i*2)[0]
        if n:
            plain=zlib.decompress(body[:n&32767])
            if n>>15:
                plain=plain[:512]+pack(inverse(plain[512:],2),2)
        else:
            plain=body
        assert plain==online.seals[i][0]+online.seals[i][1]
    fixed=len(online.headers[-1])+len(dirs)+sum(map(len,mandatory))
    return fixed,selected,codec(online.headers[-1]+b"".join(full)),codec(b"".join(codes))


def run():
    assert digest((HERE/"packing-sensitivity-plan.md").read_bytes())==PLAN
    result=[]
    for layer in (0,13,27):
        ds=read_layer(layer)
        independent=json.loads((HERE/f"nested-{layer:02}.json").read_text())["calls"]
        packets=json.loads((HERE/f"packet-{layer:02}.json").read_text())["calls"]
        old=json.loads((SUBJECT/f"progressive-{layer:02}.json").read_text())["result"]
        online=Online();calls=[]
        for j,pos in enumerate(ds["query_positions"]):
            n=int(pos)+1
            while online.n<n:online.append(ds["key_words"][online.n].astype("<u2").tobytes())
            m=independent[j];a=packets[j];p=m["pool"]
            fixed,count,global_full,global_code=layouts(online)
            raw_fixed=LINE+(p//BLOCK)*(PLANE+512)
            raw_total=len(online.wire())
            best_global=min(a["global_full_eager_index_B"],global_full["smaller_sequential_B"])
            original=old["original_codec_controls"][j//2]["variants"]
            prior=min(w["codes_only"]["smaller_sequential_B"] for k,w in original.items() if "-4" in k)
            best_bare=min(m["code_only_competitor_B"],prior,global_code["smaller_sequential_B"])
            thresholds=[]
            for t in (0,1):
                lazy=m["variants"]["lazy"]["first_levels"][t]
                eager=m["variants"]["eager"]["first_levels"][t]
                cost=lazy["expected_B_over_T4_numerator"]+(fixed-raw_fixed)*T**4
                glob=eager["expected_B_over_T4_numerator"]+(best_global-raw_total)*T**4
                thresholds.append({"tau":lazy["tau"],"lazy_expected_B":float(Fraction(cost,T**4)),
                    "best_global_eager_expected_B":float(Fraction(glob,T**4)),
                    "lazy_wins_global":cost<glob,
                    "lazy_wins_free_geometry":cost<best_bare*T**4,
                    "lazy_plus_external_tape_wins_free_geometry":cost+m["external_tape_B"]*T**4<best_bare*T**4})
            calls.append({"rows":n,"pool":p,"external_tape_B":m["external_tape_B"],"decoded_leaf_modes":count,
                          "lazy_mandatory_B":fixed,"global_transposed_full":global_full,"global_transposed_code":global_code,
                          "best_global_full_index_B":best_global,"best_global_codes_only_B":best_bare,"thresholds":thresholds})
        result.append({"layer":layer,"calls":calls})
    return {"plan_sha256":PLAN,"layers":result}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--output",type=Path,required=True);a=p.parse_args()
    dumps(a.output,run())
