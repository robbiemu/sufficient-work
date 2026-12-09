"""Trace direct guarded invocation against each original interval check and actual K/V indices."""
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np

repo, raw, packet, driver, out_dir = map(Path,sys.argv[1:])
pilots=repo/"artifacts/kv-cache-reuse/rolling-pilots"
sys.path.insert(0,str(pilots/"bound-slack/ladder"))
import hierarchical_grant as walker

expected=json.loads((pilots/"directed-sampled-output/receipt.json").read_bytes())["queries"]
answers=[]
serve_original=walker.serve
sha=lambda b:hashlib.sha256(b).hexdigest()


class Raw:
    def __init__(self, source, indices=None, accesses=None):
        self.source=source
        self.indices=np.arange(len(source)) if indices is None else indices
        self.accesses=[] if accesses is None else accesses

    def __getitem__(self,key):
        selected=self.indices[key]
        if isinstance(key,slice):
            return Raw(self.source,selected,self.accesses)
        self.accesses.extend(map(int,np.atleast_1d(selected)))
        return self.source[selected]

    def astype(self,*args,**kw):
        self.accesses.extend(map(int,self.indices))
        return self.source[self.indices].astype(*args,**kw)


def serve_traced(q,k,v,m,n,vmax,seed,payload,directory,issuer,gate):
    keys,values=Raw(k),Raw(v)
    saved=gate.check
    checks=[]
    def checked(*args,**kwargs):
        record,anchor=saved(*args,**kwargs)
        checks.append(record.copy())
        return record,anchor
    gate.check=checked
    try:
        result,proof=serve_original(q,keys,values,m,n,vmax,seed,payload,directory,issuer,gate)
    finally:
        gate.check=saved
    tape,path,words,paid_ids=proof
    old=expected[len(answers)]
    assert len(keys.accesses)==len(set(keys.accesses))==len(paid_ids)
    assert set(keys.accesses)==set(paid_ids)
    assert len(values.accesses)==len(set(values.accesses))
    assert len(values.accesses)*256==result["V_B"]
    assert len(keys.accesses)*256==result["raw_reveal_and_suffix_B"]
    assert b"".join(bytes.fromhex(h) for h in old["output_words_little_endian_hex"])==words.astype("<f4").tobytes()
    assert len(checks)==len(path)
    for receipt,(h,j,hits,heavy) in zip(checks,path,strict=True):
        expected_check=old["head_checks"][h][j]
        submitted=dict(receipt,head=int(h),heavy_ids_sha256=sha(heavy.astype("<u4").tobytes()),hits_sha256=sha(hits.astype("<u4").tobytes()))
        assert submitted==expected_check, (int(h),int(j),[(k,submitted.get(k),expected_check.get(k)) for k in expected_check if submitted.get(k)!=expected_check[k]][:1])
    answers.append(dict(offset=old["offset"],all_directed_scalar_and_membership_receipts_equal=len(checks),
              words_equal=int(words.size),K_decoded_B=256*len(keys.accesses),V_decoded_B=256*len(values.accesses),
              paid_pool_key_ids_sha256=sha(np.asarray(sorted(i for i in paid_ids if i<m),dtype="<u4").tobytes()),
              paid_pool_value_ids_sha256=sha(np.asarray(sorted(i for i in values.accesses if i<m),dtype="<u4").tobytes())))
    return result,proof


walker.serve=serve_traced
spec=importlib.util.spec_from_file_location("direct_guarded_projected",driver)
entry=importlib.util.module_from_spec(spec)
spec.loader.exec_module(entry)
sys.argv=[str(driver),str(repo),str(raw),str(packet),str(out_dir/"direct-guard-traced.json")]
entry.main()
(out_dir/"direct-guard-audit.json").write_text(json.dumps(answers,sort_keys=True,indent=2)+"\n")

