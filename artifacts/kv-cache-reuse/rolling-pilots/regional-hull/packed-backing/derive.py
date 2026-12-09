"""Add an optional lossless native backing to the pinned conditional reader."""

import argparse
from hashlib import sha256
from pathlib import Path


PIN = "3105211f84cd7fe8f28a2f1fab25e925906768fdeeb4288ff11d0f5937776cd6"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("out",type=Path)
    args = parser.parse_args()
    data = args.source.read_bytes()
    assert sha256(data).hexdigest() == PIN
    source = data.decode()

    def replace(old, new):
        nonlocal source
        assert source.count(old) == 1, old
        source = source.replace(old, new)

    replace(
        "class Reader:\n",
        "class CodeWindow:\n"
        "    def __init__(self, arena, start, stop):\n"
        "        self.arena,self.start,self.stop=arena,start,stop\n\n"
        "    def __buffer__(self, flags):\n"
        "        return memoryview(self.arena)[self.start:self.stop]\n\n\n"
        "class Reader:\n")
    replace("self.norm=b'';self.disabled=''", "self.norm=b'';self.disabled='';self.native_grid=None")
    replace("        self.fine.write(keys[old:pool])",
            "        self.fine.write(keys[old:pool])\n"
            "        self.native_grid=self.fine.global_grid()")
    replace("        self.writer,self.q=writer,q\n", "        self.writer,self.q=writer,q\n"
            "        self.native_grid=writer.native_grid\n")
    replace("            local.rails=memoryview(full.rails)[begin:begin+ph.PAGE_TYPE.itemsize]",
            "            local.rails=bytes(full.rails[begin:begin+ph.PAGE_TYPE.itemsize])")
    replace("len(full.global_grid())","len(self.native_grid)")
    replace("            local.codes=memoryview(full.codes)[code_start:code_start+128*full.per_row]\n"
            "            local.global_grid=full.global_grid",
            "            local.codes=CodeWindow(full.codes,code_start,code_start+128*full.per_row)\n"
            "            local.global_grid=lambda: self.native_grid")
    replace(
        "    domain(np.isfinite(centers).all(),'region center outside finite half range')",
        "    domain(np.isfinite(centers).all(),'region center outside finite half range')\n"
        "    # Half subnormals and the lowest normal bin can have odd 2^-24 units.\n"
        "    units=np.rint(np.ldexp(centers.astype(float),ph.K_SHIFT))\n"
        "    centers=np.ldexp(units,-ph.K_SHIFT).astype('<f2')"
    )
    replace("def serve_one(writer,q,k,v,ref,directed,nominal,mode,vmax):",
            "def serve_one(writer,q,k,v,ref,directed,nominal,mode,vmax,packed=None):")
    replace("    bought={}\n    def get_keys(*args):\n        bought['k']=old_keys(*args)",
            "    bought={}\n"
            "    assert packed is None or packed.rows==m\n"
            "    exact_source=packed.reader(k[m:n]) if packed is not None else None\n"
            "    def get_keys(query,source,pool,length):\n"
            "        operands=source if exact_source is None else exact_source\n"
            "        bought['k']=old_keys(query,operands,pool,length)")
    replace("        ledger=reader.ledger(); raw=stages['raw_reveal_and_suffix_B']",
            "        ledger=reader.ledger(); raw=stages['raw_reveal_and_suffix_B']\n"
            "        if exact_source is not None:\n"
            "            stages['exact_B_if_unpacked']=raw\n"
            "            stages['packed_exact_K_ledger']=exact_source.ledger()\n"
            "            raw=stages['raw_reveal_and_suffix_B']=exact_source.paid_bytes()")
    replace("        value=p.prior.decode(v[:n]);key=p.prior.decode(k[:n])\n"
            "        out,ratio=completion.dense_words(q,key,value,iv,gate)\n"
            "        sunk_K=256*len(bought['k'].dots) if 'k' in bought else 0",
            "        value=p.prior.decode(v[:n])\n"
            "        if packed is None:\n"
            "            key=p.prior.decode(k[:n])\n"
            "            sunk_K=256*len(bought['k'].dots) if 'k' in bought else 0\n"
            "            fallback_K=n*256\n"
            "        else:\n"
            "            dense_source=packed.reader(k[m:n])\n"
            "            key=p.prior.decode(dense_source[:n])\n"
            "            sunk_K=exact_source.paid_bytes()\n"
            "            fallback_K=dense_source.paid_bytes()\n"
            "        out,ratio=completion.dense_words(q,key,value,iv,gate)")
    replace("paid_K_B=sum(ledger.values())+sunk_K+n*256,","paid_K_B=sum(ledger.values())+sunk_K+fallback_K,")
    replace("fallback_K_B=n*256,fallback_V_B=n*256,sunk_K_before_dense_B=sunk_K,",
            "fallback_K_B=fallback_K,fallback_V_B=n*256,sunk_K_before_dense_B=sunk_K,")
    with args.out.open("x") as f:
        f.write(source)


if __name__=="__main__":
    main()
