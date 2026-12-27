"""Small full service cross-check, including fallback and every cache path."""
import sys
import numpy as np
import decisions as d
from service import METHODS, MASK_ONLY, Service, undo, wire
from reference import evaluate
from products import Engine


def check(engine, w, x, budgets):
    exact = evaluate(w, x)
    truth = d.checked(d.exact_curve(exact), exact)
    cases = [*budgets, *(b + t for b,_,_ in truth for t in (-1,0,1)), *budgets]
    want = [d.exact_reply(truth,b) for b in cases]
    cases_record = []
    for name in METHODS:
        cache = {}
        svc = Service(name, engine, w, x, cache, "x", lambda: None)
        assert svc.miss
        for b, reply in zip(cases, want, strict=True):
            raw = svc.ask(b)
            got = undo(raw, svc.g)
            assert raw == wire(got, svc.g)
            if name == "float":
                continue
            if name in MASK_ONLY and reply is not None:
                reply = reply[0], None
            assert got == reply, (b, name, got, reply)
        assert svc.state()["cache_hits"] == len(cases)-len(set(cases))
        # Give the next consumer the same cached input but a new weight.
        new = Service(name, engine, w, x, cache, "x", lambda: None)
        assert not new.miss and new.ask(cases[0]) == svc.ask(cases[0])
        cases_record.append((name, svc.state()["fallback"]))
    return exact, cases_record


def run(lib, kernel=None):
    engine = Engine(lib, kernel)
    w = np.zeros((64, 16), np.float32)
    x = np.zeros_like(w)
    w[0,:2], x[32,1] = (8,1), 127
    switch = (127*73)**2 << 514
    table, _ = check(engine, w, x, [0, switch, switch-1])
    assert table == [[(0, switch), (0, 0)]]
    top, tiny = 255.*2**120, 2.**-133
    w.fill(0)
    x.fill(0)
    w[:2,:3] = (top, tiny, -top)
    x[[0,32],:3] = (top, tiny, top)
    table, cancelled = check(engine, w, x, [0,1,2])
    assert table == [[(2,2), (2,2)]]
    rng = np.random.default_rng(881)
    for i in range(4):
        w = rng.integers(-255, 256, size=(64*(i+1), 64)).astype(np.float32)
        x = rng.integers(-255, 256, size=(64,64)).astype(np.float32)
        check(engine, w, x, [1 << 610,0,3])
    # A complement changes decoded rows only. Never share a target between
    # distinct populations or across activation objects.
    for route in ("repair", "compact"):
        alt = Engine(lib, kernel, route)
        a, b = alt.weights(w), alt.inputs(x)
        for side, mask, reuse in [("second",1,False), ("second",14,True),
                                  ("first",1,False), ("first",2,True)]:
            cells, entry = alt.run(a,b,"exact",side,mask)
            assert entry["reused_target"] == reuse
            fresh, _ = alt.run(alt.weights(w),alt.inputs(x),"exact",side,mask)
            assert cells == fresh
        _, entry = alt.run(a,alt.inputs(x),"exact","first",2)
        assert not entry["reused_target"]
    return dict(cases=6, methods=len(METHODS), cancellation=cancelled, reuse=10)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    kernel = None
    if "--i8mm" in sys.argv:
        from int_products import Kernels
        kernel = Kernels()
    print(run(sys.argv[1], kernel))
