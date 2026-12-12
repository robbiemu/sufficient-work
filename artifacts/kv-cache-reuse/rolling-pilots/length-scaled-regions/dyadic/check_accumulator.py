"""Find every wide native observer call and repeat its dot in Python integers."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from aggregate import CASES
from audit_paid import audit, checked_dots
from inputs import digest
from lifecycle import trajectory


def check(raw, nested):
    wide, count = [], 0
    for case in (*CASES, "nested"):
        k, _, windows, _ = trajectory(nested if case == "nested" else raw, case)
        for size, q, pos in windows:
            # The final key lattice can only make this coarse test harder.
            ki, ks = audit.integer_operands(k[:int(pos[-1])+1])
            assert np.abs(ki).max() < 2**50 and ki.min() > -(2**50)
            scale = 128*int(np.abs(ki).max())
            for offset, words in enumerate(q):
                count += 1
                qi, qs = audit.integer_operands(words)
                assert np.abs(qi).max() < 2**50 and qi.min() > -(2**50)
                if int(np.abs(qi).max())*scale < 2**62:
                    continue
                n = int(pos[offset])+1
                visible, vs = audit.integer_operands(k[:n])
                coarse = int(np.abs(qi).max())*int(np.abs(visible).max())*128
                if coarse < 2**62:
                    continue
                try:
                    audit.exact_dot(words, visible, vs)
                except AssertionError:
                    pass
                else:
                    raise AssertionError("expected the coarse guard to reject")
                peak = (np.abs(qi).astype(object) @ np.abs(visible).max(axis=0).astype(object)).max()
                assert peak < 2**62
                dots, exp = checked_dots(words, visible, vs)
                assert exp == -qs-vs
                # Unbounded products and sums on every coordinate of each dot.
                for first in range(0, n, 1024):
                    block = visible[first:first+1024].astype(object)
                    exact = qi.astype(object) @ block.T
                    np.testing.assert_array_equal(dots[:, first:first+1024], exact)
                wide.append(dict(case=case, nominal=size, offset=offset, visible=n, coarse=coarse,
                                 column_bound=int(peak), max_dot=int(np.abs(dots).max()),
                                 scale=exp, sha256=digest(dots.astype("<i8"))))
    assert count == 3456
    assert [(x["case"], x["offset"]) for x in wide] == [("ruler-32768", 354), ("nested", 201)]
    return dict(checked=count, wide=wide)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("raw", type=Path)
    p.add_argument("nested", type=Path)
    args = p.parse_args()
    print(json.dumps(check(args.raw, args.nested), sort_keys=True, indent=2))
