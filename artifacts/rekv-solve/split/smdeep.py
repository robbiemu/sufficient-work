import hashlib,json,sys
from pathlib import Path
import small as s
old=s.J.serve
def serve(path,holdout):
    if holdout!=3:
        yield from old(path,holdout)
        return
    b=(Path(path)/"manifest.json").read_bytes()
    assert hashlib.sha256(b).hexdigest()=="d21a29ef7c3156f69f6a4750aeed7aadda2a0ffa78784ec8da5353066e7c8f90"
    for m in json.loads(b)["prompts"]:
        for layer in (4,13,27):
            meta=dict(m,length=m["rows"],operand_sha256_le_u16=m["operand_sha256_le_u16"][str(layer)])
            yield Path(path)/m["id"],meta,layer,range(4)
s.J.serve=serve
if __name__=="__main__":
    s.main()
