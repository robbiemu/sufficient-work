from pathlib import Path
import sys

import numpy as np

from growth_store import Store, scan
from physical import rotate
import replay


def construct(tokens, pre, value):
    post = rotate(pre, np.arange(len(pre)))
    store = Store(4)
    for token, k0, k, v in zip(tokens, pre, post, value):
        ids = store.append(int(token), k0, k, v)
    store.publish()
    for capacity in (None, 256):
        output, _ = scan(store.header, store.ids, store.bank, store.spill, store.raw, capacity)
        np.testing.assert_array_equal(output[:, 0], post)
        np.testing.assert_array_equal(output[:, 1], value)
    return store, post, ids


def main():
    assert Path(replay.__file__).resolve() == Path(sys.argv[1]).resolve()
    rows = 192
    tokens = np.arange(rows, dtype="<u4")
    tokens[3] = tokens[2]
    pre = np.full((rows, 2, 128), 0x3f80, dtype="<u2")
    value = pre.copy()
    value[3, 0, 0] = 0x3f81
    store, post, ids = construct(tokens, pre, value)
    assert ids[:4] == [0, 1, 65535, 65535]
    assert replay.native_examples(store, tokens, pre, post, value, 2) == {}
    print("Spilled same-token variants", ids[:4], "exact words in both readers, no prototype example")
    tokens = np.arange(rows, dtype="<u4")
    tokens[1] = tokens[0]
    zero_key = np.zeros_like(pre)
    store, post, ids = construct(tokens, zero_key, pre)
    assert ids[:2] == [0, 0]
    np.testing.assert_array_equal(post[0], post[1])
    assert replay.native_examples(store, tokens, zero_key, post, pre, 1) == {}
    print("Identical rotated keys", ids[:2], "exact words in both readers, no fabricated changed coordinate")
    store, post, ids = construct(tokens, pre, pre)
    assert ids[:2] == [0, 0]
    examples = replay.native_examples(store, tokens, pre, post, pre, 1)
    assert examples["decode_reuse"]["positions"] == [0, 1]
    print("Genuine reuse still yields the rotated-word example", examples)


if __name__ == "__main__":
    main()

