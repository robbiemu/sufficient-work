"""Trace the actual first-prefix gets on synthetic CPU inputs across a seal."""
from hashlib import sha256
from pathlib import Path
import json

import numpy as np

import prefetch
from bounds import Access
from calibrate import BANK, PHASES
from dyadic_index import Writer
from issue import Run
from prefetch import Demand, Lookahead, Staging, record
from replay_paid import seed_for


class Tracked(np.ndarray):
    """Keep ndarray views, logging backing-array vector gathers only."""
    calls = []

    def __getitem__(self, index):
        result = super().__getitem__(index)
        if self.ndim == 3 and self.shape[1:] == (4, 32):
            assert isinstance(index, np.ndarray) and index.ndim == 1
            self.calls.append(index.tolist())
            return np.asarray(result)
        return result


def fake_calls():
    # Seal the second page with one append. Exercise repeated row/line requests.
    k = np.zeros((320, 128), "<u2")
    k[::2, 3] = 0x3f80
    k[::3, 1] = 0xbf80
    w = Writer(320, BANK.read_bytes(), (PHASES[0],))
    w.append(k[:319], k[:319])
    assert w.m == 128 and not w.disabled
    w.stages[0] = w.stages[0].view(Tracked)
    Tracked.calls.clear()
    snapshot = np.asarray(w.stages[0][:128]).copy()
    stage = Staging(w, np.array([0, 2, 5, 7, 31]))
    assert not np.shares_memory(stage.backing.data, w.stages[0])
    w.append(k[319:], k[319:])
    assert w.m == 256 and not w.disabled
    np.testing.assert_array_equal(snapshot, np.asarray(w.stages[0][:128]))
    acc = Access(w)
    acc.prefix_buffers[0] = Demand(stage)
    for rows in ([1, 2, 5, 6, 20, 20, 28, 124, 127, 128, 129, 255], [1, 4, 26, 26, 34, 150], []):
        ids = np.array(rows, dtype="i8")
        np.testing.assert_array_equal(acc.codes(0, ids), np.asarray(w.stages[0])[ids])
    assert Tracked.calls == [[0, 2, 5, 7, 31], [1, 32, 63], [6, 8, 37]]
    assert acc.receipt()["K_terms_B"]["prefix_1"] == 1280
    assert set(stage.backing.ids) - set(acc.prefix_buffers[0].ids) == {2}
    assert len(stage.backing.ids) == 11
    return Tracked.calls.copy()


def integration():
    # Adapt check_reader.overflow to a genuine adjacent pair. The second call
    # exits before any proposal, making every prefetched line a paid miss.
    k = np.zeros((4161, 128), "<u2")
    k[0, :2] = k[4096:, :2] = 0xbf80
    v = np.full_like(k, 0x3f80)
    w = Writer(len(k), BANK.read_bytes(), (PHASES[0],))
    w.append(k[:4159], v[:4159])
    assert w.m == 3968 and not w.disabled
    w.stages[0] = w.stages[0].view(Tracked)
    Tracked.calls.clear()
    stage = Staging(w, np.array([], dtype="i8"))
    checks = []
    for i in range(3):
        if i:
            w.append(k[w.n:w.n+1], v[w.n:w.n+1])
        assert not w.disabled
        q = np.zeros((4, 128))
        if i == 1:
            q[:, :2] = (8000., 20.)
        trial = Lookahead(w, q, stage)
        charged = record(trial, len(k), i)
        fetched = [line for batch in Tracked.calls for line in batch]
        assert len(fetched) == len(set(fetched))
        assert set(fetched) == set(trial.demand.ids) | set(stage.predicted)
        assert 128 * len(fetched) == charged["physical_prefix_1_B"]
        ref = Run(w, q, PHASES[0], seed_for(w.n))
        assert trial.log == ref.log and trial.output.tobytes() == ref.output.tobytes()
        assert charged["joint_B"] == ref.log["traffic"]["joint_B"] + charged["unused_B"]
        if i == 1:
            assert w.m == 4096 and trial.log["dense_reason"] == "grid range"
            assert len(trial.demand.ids) == 0
            assert charged["unused_B"] == charged["predicted_B"] > 0
            assert len(trial.access.key_rows) == len(trial.access.value_rows) == w.n
        else:
            assert charged["predicted_B"] == 0
        checks.append(dict(n=w.n, pool=w.m, predicted_B=charged["predicted_B"],
                           unused_B=charged["unused_B"], joint_B=charged["joint_B"],
                           demanded_lines=len(trial.demand.ids), exit=trial.log["dense_reason"],
                           output_sha256=trial.log["output_sha256"]))
        if i < 2:
            Tracked.calls.clear()
            stage = Staging(w, trial.demand.ids)
    return checks


if __name__ == "__main__":
    assert __debug__
    rev = sha256(Path(prefetch.__file__).read_bytes()).hexdigest()
    assert rev == "7c9ef2cab92c09cac9181a4eac242b65a4b13ddd0e4a1dc17a035715874a07da"
    print(json.dumps(dict(revision=rev, gathers=fake_calls(), calls=integration()), sort_keys=True, indent=2))
