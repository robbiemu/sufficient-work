"""Keep every completed comparison through a guard exit. Private per-arm journal."""
from collections import Counter
from pathlib import Path
from time import perf_counter_ns as now

from oracle import pin, read, write
from products import SIDES


class Journal:
    def __init__(self, folder, identity):
        self.folder = Path(folder)
        self.folder.mkdir(mode=0o700, exist_ok=True)
        self.seed = pin(identity)
        self.resumed = self.write_ns = self.read_ns = 0

    def row(self, pos, r, method, group, xs, cache, engine, bounded, guard, make):
        """Only complete, audited arms are reusable. No search for a faster trial."""
        t = now()
        dest = self.folder/f"{pos}-{r}-{method}.json.gz"
        key = [self.seed, pos, r, method]
        if dest.exists():
            obj, _ = read(dest)
            assert obj["key"] == key and obj["pin"] == pin(obj["result"])
            result = obj["result"]
            assert result["method"] == method and result["cache_miss"] == (group not in cache)
            for ident, table in obj["bounded"].items():
                assert pin(table) == ident
                bounded[ident] = table
            # Successive maps only share prepared activation arrays. Recreate
            # those in consumption order, without invoking a timed method.
            if group not in cache:
                cache[group] = engine.inputs(xs)
            x = cache[group]
            for entry in result["calls"][:result["ordinary"]]:
                guard()
                for part in SIDES[entry["side"]]:
                    x.prepare(engine.lib, part, entry["mode"] == "exact", Counter())
            assert inventory(x) == obj["cache"]
            self.resumed += 1
            self.read_ns += now()-t
            return result
        prior = set(bounded)
        result = make()
        t = now()
        new = {k: v for k, v in bounded.items() if k not in prior}
        write(dest, dict(key=key, result=result, pin=pin(result), bounded=new,
                         cache=inventory(cache[group])))
        self.write_ns += now()-t
        return result


def inventory(x):
    return [x.nbytes, *(sorted(p) for p in (x.coded, x.split, x.wide, x.failed))]
