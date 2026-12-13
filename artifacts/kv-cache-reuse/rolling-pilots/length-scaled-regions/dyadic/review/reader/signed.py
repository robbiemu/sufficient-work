"""Exercise the signed int64 absolute-value boundary and exact column cutoff."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np

assert __debug__
packet = Path(sys.argv[1])
sys.path.insert(0,str(packet))
from audit_paid import checked_dots, audit

sha = hashlib.sha256((packet/"audit_paid.py").read_bytes()).hexdigest()
old = sha == "afd9eec5c80944b05c569519f68cb5f965f15ae8fb89ba24f5e2ff70f80c0ad3"


def write_bf16(rows):
    arr = np.zeros((len(rows),128),"<f4")
    arr[:,:3] = rows
    assert np.all((arr.view("<u4") & 65535)==0)
    return (arr.view("<u4") >> 16).astype("<u2")


def probe(name, q, k, expected):
    qw, kw = write_bf16([q]*4), write_bf16(k)
    qi, qe = audit.integer_operands(qw)
    ki, ke = audit.integer_operands(kw)
    assert qe == ke == 7
    exact = qi.astype(object) @ ki.astype(object).T
    try:
        dots, scale = checked_dots(qw,ki,ke)
    except AssertionError:
        outcome = "rejected"
    else:
        assert scale == -14
        outcome = "exact" if np.array_equal(dots,exact) else "wrapped"
        if outcome=="exact":
            diff = dots-dots.max(1,keepdims=True)
            assert np.array_equal(diff,exact-exact.max(1,keepdims=True))
    assert outcome==expected, (name,outcome,expected)
    return outcome


errors = {}
for label,q,k in (
    ("query_min",[-2**56,1,0],[1,0,0]),
    ("key_min",[1,0,0],[-2**56,1,0]),
    ("query_min_column",[-2**56,2**30,1],[2**20,0,1]),
    ("key_min_column",[2**20,0,1],[-2**56,2**30,1])):
    errors[label] = probe(label,q,[k],"wrapped" if old else "rejected")
errors["at_limit"] = probe("at_limit",[2**24,1,0],[[2**24,0,1]],"rejected")
errors["below_limit"] = probe("below_limit",[255*2**16,1,0],
                                [[2**24,0,1],[-2**24,0,1]],"exact")
print(json.dumps(dict(source=sha, checks=errors),sort_keys=True))
