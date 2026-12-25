"""A changed, equal-norm query across partial-pass restart. No model."""
import contextlib
import io
from pathlib import Path
import tempfile
from types import SimpleNamespace
from unittest.mock import patch

import torch
import night_chunks as chunks
import night_current as current
import night_direction as direction
import night_panel as engine
import night_exact as exact
from night_score import Block, Embedding, Full, Head
from night_metrics import evaluate as verdict

class Zero:
    out_features = 1
    def __call__(self, x):
        return x * 0

def witness(folder, repair):
    mlp = SimpleNamespace(gate_proj=Zero(), up_proj=Zero(), down_proj=Zero(), act_fn=torch.nn.functional.silu)
    model = SimpleNamespace(model=SimpleNamespace(layers=[SimpleNamespace(mlp=mlp)] * 24))
    rows = list(range(65))
    labels = [0] * 65
    probes = dict(order=list(range(64)), pairs=[[i, i+20] for i in range(16)])
    sign = 1
    def features(_model, rows, full):
        n = len(rows)
        h = Head(torch.ones(n, 1), torch.tensor([[-0.5, 0.5]]).repeat(n, 1))
        if not full:
            return h, dict(count=n)
        z = torch.zeros(n, 1, 1)
        du, v = direction.recover(mlp, z, z)
        blk = Block(z, z, z, z, z, z, du, v)
        e = Embedding(torch.zeros(n, 1, dtype=torch.long), z, h)
        u = torch.tensor([[2.*sign if i == 0 else 1. if i <= 16 else 2.] for i in rows])
        return Full(e, u, [blk] * 24), dict(count=n)

    def interrupted(stop):
        def cut(book, name, make):
            answer = original(book, name, make)
            if name == stop:
                raise SystemExit(75)
            return answer
        with patch.object(current.Current, "piece", cut):
            try:
                chunks.measure(model, rows, "full")
            except SystemExit as e:
                assert e.code == 75
            else:
                raise AssertionError("stop missed")

    def outcomes(run):
        r, h, f = run
        return verdict(h, f, labels, probes, r["direction"]["centered"])["outcomes"]

    with contextlib.ExitStack() as stack:
        for mod in (chunks, engine, direction):
            stack.enter_context(patch.object(mod, "poll", return_value=None))
        for obj, key, fn in ((engine, "source", lambda: {"toy":"v1"}), (engine, "evaluate", features),
                             (chunks,"FOLDER",folder), (chunks,"Journal",current.Current),
                             (chunks,"fetch_query",exact.query if repair else current.query)):
            stack.enter_context(patch.object(obj, key, fn))
        original = current.Current.piece
        canonical = engine.measure(model, rows, "full")
        interrupted("full-03")
        sign = -1
        log = io.StringIO()
        with contextlib.redirect_stdout(log):
            if repair:
                try:
                    interrupted("full-15")
                except ArithmeticError as exc:
                    assert "factors changed" in str(exc)
                else:
                    raise AssertionError("modified query was accepted")
                assert not (current.Current(rows, "full").root / "full-04").exists()
                sign = 1
            interrupted("full-15")
            resumed = chunks.measure(model, rows, "full")
        r, s = canonical[0], resumed[0]
        assert r["full"]["query"]["norm2"] == s["full"]["query"]["norm2"] == 4.5
        assert r["head"]["rows"] == s["head"]["rows"]
        assert r["full"]["order"][:16] == list(range(16, 32))
        if repair:
            for mode in ("head","full"):
                assert r[mode]["rows"] == s[mode]["rows"]
                assert r[mode]["order"] == s[mode]["order"]
                assert s[mode]["query"]["query_source"] == exact.DRIVER
            assert r["direction"]["parts"] == s["direction"]["parts"]
            assert outcomes(canonical) == outcomes(resumed)
            assert log.getvalue().count("repeat_query ") == 2
            print("Repair rejects the altered query before full-04. Stable resume reproduces both orders and all 26 Grams.")
            return
        assert s["full"]["order"][:16] == list(range(16))
        assert r["direction"]["centered"] == -1 and s["direction"]["centered"] == 1
        assert not outcomes(canonical)["joint"] and outcomes(resumed)["joint"]
        assert log.getvalue().count("repeat_query ") == 1
        assert not s["chunks"]["repeated_now"]
        print("Equal norm witness. Both squared norms are 4.5 and all folded head scores agree.")
        print("Canonical full top 16 is 16 to 31. Mixed top 16 is 0 to 15.")
        print("Centered cosine changes from -1 to 1 and joint from fail to pass.")
        print("One repeat in interrupted logs, zero in the last receipt.")

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    torch.set_num_threads(1)
    torch.set_num_interop_threads(1)
    for repair in (False, True):
        with tempfile.TemporaryDirectory() as folder:
            witness(Path(folder).resolve(), repair)
