"""Read actual signed-cache lines on the row-cell reader's requested raw key addresses."""
import hashlib
import json
import struct
import sys
from pathlib import Path
import numpy as np

packet, rawdir, source, output=map(Path,sys.argv[1:])
sys.path.insert(0,str(packet))
import physical_rows as p
import replay_signed_prefix as signed
import replay_split_prefix as fmt

LINE=128
PAGE=D=128
stages=(0,1,2,3,7)


class RangeRead:
    def __init__(self, data):
        self.data=data
        self.used={}

    def get(self,start,end):
        assert 0<=start<=end<=len(self.data)
        first=start//LINE
        stop=(end+LINE-1)//LINE
        for line in range(first,stop):
            if line not in self.used:
                block=self.data[line*LINE:(line+1)*LINE]
                assert len(block)==LINE
                self.used[line]=block
        offset=start-first*LINE
        return b"".join(self.used[i] for i in range(first,stop))[offset:offset+end-start]

    def digest(self):
        raw=np.array(sorted(self.used),dtype="<u8").tobytes()
        return hashlib.sha256(raw).hexdigest()


def decode_addresses(words, wanted):
    ex=((words>>7)&255).astype("u1")
    plan=signed.SignedPlan.encode(words)
    cache=signed.SignedCache.encode(words,fmt.exact_widths(ex,stages,"row"),plan,stages,"row")
    directory,stream=RangeRead(cache.metadata),RangeRead(cache.stream)
    n, desc=struct.unpack("<QQ",directory.get(0,16))
    assert n==len(words) and [j for j in range(8) if desc&(1<<j)]==list(stages) and fmt.ALLOCATION[(desc>>8)&7]=="row"
    decoded, verified, rawrows = [],0,0
    per_kind={k:set() for k in ("prefix","band","raw")}
    def data(kind,start,end):
        per_kind[kind].update(range(start//LINE,(end+LINE-1)//LINE))
        return stream.get(start,end)
    for page in np.unique(wanted//PAGE):
        page=int(page)
        ids=wanted[wanted//PAGE==page]%PAGE
        entry,next_entry=struct.unpack("<QQ",directory.get(16+page*8,32+page*8))
        start,tag=divmod(entry,65536)
        end=next_entry>>16
        assert end>=start and start%LINE==end%LINE==0
        if tag==65535:
            assert end-start==2*PAGE*D
            assembled=np.concatenate([np.frombuffer(data("raw",start+2*D*i,start+2*D*(i+1)),
                              "<u2")[None,:] for i in ids])
            rawrows+=len(ids)
        else:
            first=start+tag*LINE
            exponents,signs=signed.SignedTile(data("prefix",start,first)).decode()
            exponents,signs=exponents[ids],signs[ids]
            widths=fmt.exact_widths(exponents,stages,"row")
            assembled=(exponents.astype("u2")<<7)|(signs.astype("u2")<<15)
            for old,new in zip(stages,stages[1:]):
                stride=(new-old)*D//8
                runs=[data("band",first+int(r)*stride,first+(int(r)+1)*stride) for r in ids]
                assembled |= fmt.unpack_band(b"".join(runs),fmt.band_mask(widths[new],widths[old]))
                first+=stride*PAGE
            assert first==end
        assert np.array_equal(assembled,words[page*PAGE+ids])
        decoded.append(assembled.astype("<u2").tobytes())
        verified+=len(assembled)
    assert verified==len(wanted)
    assert not (per_kind["band"]&per_kind["prefix"]) and not (per_kind["raw"]&(per_kind["band"]|per_kind["prefix"]))
    assert len(stream.used)==sum(map(len,per_kind.values()))
    return dict(verified_BF16_words=verified*D, raw_rows=rawrows, directory_B=len(directory.used)*LINE,
                stream_B=len(stream.used)*LINE, directory_line_ids_sha256=directory.digest(),stream_line_ids_sha256=stream.digest(),
                stream_by_kind_B={k:len(x)*LINE for k,x in per_kind.items()},
                decoded_key_words_sha256=hashlib.sha256(b"".join(decoded)).hexdigest())


def main():
    receipt=json.loads(source.read_bytes())
    pub=p.Records(*p.train(rawdir,"external-ends",256))
    results=[]
    cap=rawdir/"pg19-65536"/"layer_17.npz"
    for i,(writer,q,k,v,src,_,_,_,seals) in enumerate(p.prepared(cap)):
        for seal in seals[len(pub.history):]:
            pub.write(k[pub.m:seal["pool"]])
        reader=p.Reader(pub,q)
        m=pub.m
        keys=p.wire.RawKeys(q,k,m)
        shift,low,wins=p.choose_pivot(keys,reader)
        seed=p.ref.seed_for(tuple(src[x] for x in p.IDENTITY),0)
        p.wire.sample_adaptively(keys,reader,v,m,shift,low,seed,writer.vmax)
        record=decode_addresses(k[:m],np.flatnonzero(keys.paid[:m]))
        tail=(len(k)-m)*D*2
        operand=record["directory_B"]+record["stream_B"]+tail
        allin=operand+reader.page_B+reader.bank_B+len(reader.open_code_lines)*LINE
        expected=receipt["ends"][i]
        assert operand==expected["query_ledger_B"]["signed_address_exact_operand"]
        assert allin==expected["bought_K_B"]["signed_addresses"]
        record.update(offset=src["offset"],tail_B=tail,signed_operand_B=operand,signed_address_B=allin)
        results.append(record)
        print(src["offset"],operand,allin,flush=True)
    output.write_text(json.dumps(results,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()

