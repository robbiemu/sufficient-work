"""Chunk restart with an in-process query. No query tensor serialization."""
from time import perf_counter
import warnings

import night_chunks as parts
from night_data import digest

DRIVER = digest(__file__)


class Current(parts.Journal):
    def __init__(self, enc, first):
        super().__init__(dict(input=enc,current=DRIVER),first)
        self.repeats = []

    def record(self):
        return dict(**super().record(),current=DRIVER,repeated_now=self.repeats)


def query(book, model, enc, full):
    mode = "full" if full else "head"
    key = mode+"-query"
    q,norm = None,None

    def get(_):
        nonlocal q,norm
        t = perf_counter()
        q,norm,times = parts.engine.query(model,enc,full)
        return dict(query=times,elapsed=perf_counter()-t)
    info,_ = book.piece(key,get)
    # A fully checkpointed pass never calls score_batch and needs no query.
    if q is None and not all((book.root/f"{mode}-{i:02d}").is_file() for i in range(16)):
        repeat = get(None)
        assert repeat["query"]["norm2"] == info["query"]["norm2"]
        print("repeat_query",book.key[:12],mode,repeat["elapsed"],flush=True)
        book.repeats.append(dict(mode=mode,seconds=repeat["elapsed"]))
    return q,norm,info


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    warnings.filterwarnings("error",message="mkldnn_matmul failed.*")
    root = parts.FOLDER
    root.mkdir(mode=0o700,exist_ok=True)
    assert root.resolve()==root and not root.stat().st_mode & 0o077
    parts.Journal = Current
    parts.fetch_query = query
    parts.engine.measure = parts.measure
    parts.engine.dump = parts.complete
    parts.engine.main()


if __name__=="__main__":
    main()
