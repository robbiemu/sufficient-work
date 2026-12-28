"""Small checks for T2 modular rank, independent of any trace or earlier receipt."""
from collections import Counter
from importlib.util import spec_from_file_location, module_from_spec
from itertools import permutations, product
from math import prod
from pathlib import Path

import numpy as np
import audit_tc_t2_span as span

if not __debug__:
    raise RuntimeError("enable assertions")
spec = spec_from_file_location("review", Path(__file__).with_name("t-span-receipts.py"))
verify = module_from_spec(spec)
spec.loader.exec_module(verify)
stats = Counter()


def direct_det(a):
    sign = lambda v: (-1)**sum(x>y for j,x in enumerate(v) for y in v[j+1:])
    return sum(sign(v)*prod(int(a[i,j]) for i,j in enumerate(v)) for v in permutations(range(len(a))))


def basis_rank(a,p):
    """Reduce one row at a time against a dictionary of normalized basis rows."""
    basis = {}
    for row in a.tolist():
        for j,u in enumerate(row):
            if not u:
                continue
            if j not in basis:
                basis[j] = [(pow(u,-1,p)*v) % p for v in row]
                break
            row[:] = [(v-u*b) % p for v,b in zip(row,basis[j],strict=True)]
    return len(basis)


def compare(matrix,p):
    a = matrix % p
    r, c = span.pivots(a.copy(),p)
    assert len(set(r)) == len(set(c)) == len(r) == len(c) == basis_rank(a,p)
    assert verify.determinant(a[np.ix_(r,c)],p)
    if a.shape == (3,3):
        assert verify.determinant(a,p) == direct_det(a)%p
        stats["direct determinants"] += 1
    stats["pivot sets"] += 1


def residue(v,p):
    m,d = float(v).as_integer_ratio()
    return m * pow(d,-1,p) % p


def expect_stop(v,x,chosen,p):
    try:
        span.proof(v,x,chosen,p)
    except ValueError:
        stats["stops"] += 1
        return
    raise AssertionError("accepted a rank-deficient witness")


rng = np.random.default_rng(220120)
for p in (65519,65521):
    for E in range(255):
        raw = [sign | (E<<23) | frac for sign,frac in product((0,1<<31),(0,1,2**23-1))]
        a = np.array(raw, np.uint32).view(np.float32).reshape(2,-1)
        exact = np.array([residue(v,p) for v in a.flat]).reshape(a.shape)
        assert np.array_equal(exact,span.reduced(a,p)) and np.array_equal(exact,verify.residues(a,p))
        stats["residues"] += a.size
    for bits in product((0,1),repeat=9):
        compare(np.asarray(bits,np.int64).reshape(3,3),p)
    for m,n in ((3,3),(7,9),(12,5),(5,101),(198,5),(99,97),(97,99)):
        a = rng.integers(0,p,(m,n),dtype=np.int64)
        compare(a,p)
        a[:,1] = a[:,0]
        a[1] = a[0]
        compare(a,p)
    # The leading 3-by-3 is singular. A later example completes the basis.
    v = np.array([[1,0,0],[0,0,1]],np.float32)
    x = np.array([[1,0,2],[3,3,3],[2,0,1],[1,2,3],[4,0,0]],np.float32)
    witness = span.proof(v,x,[0,2,3,4],p)
    assert witness["additional"] == [3] and witness["minor"] == 3
    a = np.vstack((v,x[witness["additional"]]))[:,witness["columns"]].astype(np.int64)
    assert direct_det(a) % p
    stats["dependent prefix"] += 1
    expect_stop(v,x,[0,2,4],p)
    expect_stop(v[[0,0]],x,[3],p)
    # Nonzero exact determinant p vanishes modulo p. A deficient modular
    # rank does not establish a corresponding upper bound over the reals.
    singular = np.array([[0,p,0]],np.float32)
    expect_stop(v,singular,[0],p)
    assert abs(direct_det(np.vstack((v,singular)))) == p
print(dict(stats))
