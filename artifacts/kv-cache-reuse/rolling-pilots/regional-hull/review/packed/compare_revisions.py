from pathlib import Path
from hashlib import sha256
import json, sys
a,b,c=map(Path,sys.argv[1:])
pairs=(('packed64-corrected.json','paid64-final-center.json'),('packed-ladder-corrected.json','ladder-final-center.json'),('growth-packed.json','growth-final-center.json'))
report=[]
for x,y in pairs:
    old=json.loads((a/x).read_bytes())
    new=json.loads((b/y).read_bytes())
    meta='reader_sha256' if x.startswith('growth') else 'paid_hull_sha256'
    assert old.pop(meta)=='e89cb7cc80864db02025e204d6a8b3f434e9aafa478ff43d1b9566c0e2482031'
    assert new.pop(meta)=='411ff76caf1c9afd900a50fe2eba75d05333792eb8378d6e374fd147216bb9ea'
    if not x.startswith('growth'):
        assert new.pop('center_lattice')
    assert old==new
    report.append(dict(previous=x,final=y,final_sha256=sha256((b/y).read_bytes()).hexdigest(),remaining_fields_identical=True))
c.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
