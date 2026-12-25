"""A same-process query when fresh. Recharge a singleton only on a partial score pass."""
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import json

import night_current as c


def check(root, full):
    mode = "full" if full else "head"
    p = c.parts
    obj = object()
    with (patch.object(p,"FOLDER",root),patch.object(p.engine,"source",return_value={"version":"toy"}),
          patch.object(p.engine,"query",return_value=(obj,5,{"norm2":5,"count":1})) as inner,
          patch.object(p,"poll",return_value=None)):
        def restart():
            return c.Current(["synthetic"],mode)
        book = restart()
        q,n,r = c.query(book,None,None,full)
        assert q is obj and n==5 and inner.call_count==1 and not book.repeats
        assert book.key!=p.Journal(["synthetic"],mode).key
        for i in range(17):
            book = restart()
            q,n,r2 = c.query(book,None,None,full)
            assert r2 == r
            if i<16:
                assert n==5 and q is obj and len(book.repeats)==1
                assert book.repeats[0]["mode"]==mode
                book.piece(f"{mode}-{i:02d}",lambda _:dict(index=i))
            else:
                assert q is n is None and not book.repeats
            assert inner.call_count==min(17,2+i)
        ptr = json.loads((book.root/(mode+"-query")).read_bytes())
        assert sorted(p.name for p in (book.root/ptr["area"]).iterdir())==["index","ready"]
        print(mode,"1 fresh, 16 partial, 1 complete restart, no query tensor written")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    with TemporaryDirectory() as tmp:
        for full in (True,False):
            check(Path(tmp).resolve(),full)
