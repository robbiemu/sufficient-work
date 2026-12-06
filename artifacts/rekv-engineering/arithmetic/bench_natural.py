"""Compare completions on the two declared development pairs only."""
from functools import partial
from hashlib import sha256
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import torch
import triton

from dense import decode
from dense_limited import make_limited
from dense_triton import make_dense
from natural import make_natural, validate_kv
from cases import cases
from benchmark import graphs, collect
from panel_oracle import audit

PANEL = "460f30a4c6c5bb6230a3010159fb5f980506dc77def9b96b7abc117530461a76"
lib = Path(sys.argv[2]).resolve()


def words(out):
    return out.view(torch.int16).cpu().numpy().view(np.uint16)


def run(case, head):
    arrays = (case.q, case.k, case.v)
    q, k, v = (torch.from_numpy(x.view(np.int16)).view(torch.bfloat16).cuda() for x in arrays)
    kmax = validate_kv(k, v)
    reference = torch.empty_like(q)
    base = torch.empty(6, device="cuda")
    make_dense(q, k, v, reference, base, force=True)()
    one = base.clone()
    one[head] = float("inf")
    calls, state = {}, {}
    native = partial(make_natural, library=lib, key_bound=kmax)
    for name, factory in [
            ("original", make_dense), ("limited", make_limited),
            ("scalar", native), ("scalar2", partial(native, heads=2)),
            ("scalar128", partial(native, heads=1, blocks=128))]:
        for mode in ("idle", "one", "all"):
            key = name + "_" + mode
            y, p = reference.clone(), base.clone()
            launch = factory(q, k, v, y, p, force=mode == "all")
            state[key] = y, p

            def call(y=y, p=p, mode=mode, launch=launch):
                if mode == "one":
                    p.copy_(one)
                launch()
                return y

            calls[key] = call
    gs = graphs(calls, {})
    before = {}
    for name, (graph, _) in gs.items():
        graph.replay()
        y, p = state[name]
        before[name] = words(y), p.cpu().numpy().copy()
    check = audit(SimpleNamespace(**dict(zip(("q64", "k64", "v64"), map(decode, arrays)))))
    errors = check({name: decode(item[0]) for name, item in before.items()})
    for name, err in errors.items():
        assert np.all(err <= before[name][1]) and np.all(before[name][1] <= .05)
    warm = collect(gs, 24, 6)
    scrub = collect(gs, 24, 6, torch.zeros(2**24, dtype=torch.int32, device="cuda"))
    for name, (y, p) in state.items():
        np.testing.assert_array_equal(words(y), before[name][0])
        np.testing.assert_array_equal(p.cpu().numpy(), before[name][1])
    return {**case.provenance(), "single_head": head, "key_bound": kmax,
            "pressure": {k: p.tolist() for k, (_, p) in before.items()},
            "error": {k: e.tolist() for k, e in errors.items()},
            "outputs": {k: sha256(y.tobytes()).hexdigest() for k, (y, _) in before.items()},
            "warm": warm, "scrub": scrub}


sources = ["bench_natural.py", "natural.cu", "natural.py", "dense_limited.py", "dense_triton.py"]
print(json.dumps({"manifest": PANEL, "device": torch.cuda.get_device_name(),
                  "torch": torch.__version__, "triton": triton.__version__,
                  "sources": {p: sha256(Path(__file__).with_name(p).read_bytes()).hexdigest()
                              for p in sources}, "library": sha256(lib.read_bytes()).hexdigest()}), flush=True)
for i, case in enumerate(cases(Path(sys.argv[1]), PANEL)):
    if i in (4, 5, 32, 33):
        print(json.dumps(run(case, 3 if i == 33 else 0), allow_nan=False), flush=True)
    if i == 33:
        break
