"""Conservative real-matrix certificates for split activation-fixing shears.

See theory/shear-bounds.md for the arithmetic model and proof. All successful
certificates concern the exact matrices represented by the inputs. LAPACK
outputs are proposals only. A failed certificate does not imply nonexistence.
"""
from math import sqrt
from time import perf_counter
import numpy as np

from shear_rank import cols

# Gross overestimates, including accumulation order.
DOT = 2.0**-38
SHORT = 2.0**-44
PAD = 1.0 + 2.0**-18
DUST = 2.0**-400
RADII = (.25, .5, 1., 2., 4., 8., 16.)


def up(x):
    return (x + DUST)*PAD


def norm(x):
    return float(up(np.sqrt(np.sum(x*x))))


def grouped_norm(x, groups):
    return up(np.sqrt(np.sum((x*x).reshape(groups, -1), axis=1)))


def feasible(x):
    return np.isfinite(x).all() and (not x.size or np.max(np.abs(x)) <= 2.**70)


def projector(b):
    """Return Q and a bound on ||QQ' - proj(im b)||_2."""
    keep = cols(b)
    cl = np.ascontiguousarray(b[:, keep])
    if not keep:
        return dict(keep=[], ortho=0., residual=0., error=0.), cl
    q, r = np.linalg.qr(cl, mode="reduced")
    j = np.linalg.inv(r)
    if not feasible(q) or not feasible(j) or norm(q) > 16:
        raise ValueError("unsafe activation basis")
    small = np.eye(len(keep))
    orth = up(norm(q.T @ q - small) + 2*DOT*(norm(q)**2+norm(small)))
    residual = up(norm(q - cl @ j) + 2*SHORT*(norm(cl)*norm(j)+norm(q)))
    if orth >= .25 or residual >= .025:
        raise ValueError("uncertified activation rank")
    error = up(orth + 2*residual*(4+residual))
    return dict(keep=keep, ortho=orth, residual=residual, error=error), q


def inputs(a, b, u, v, tick=lambda: None):
    """Original weight, activation matrix and two decoded weight candidates."""
    m, k = a.shape
    r = b.shape[1]
    n = (k-r)//2
    assert 0 < m <= 5000 and 0 < n and k <= 5000 and r <= 64
    assert (u.shape == v.shape == a.shape and b.shape[0] == k)
    assert all(t.dtype == np.float64 and feasible(t) for t in (a,b,u,v))
    # Exact W4 * FP16 words are integers on 2^-24 and <=7*65504.
    for word in (u,v):
        raw = np.ldexp(word, 24)
        assert np.max(np.abs(word)) <= 7*65504 and np.array_equal(raw, np.trunc(raw))
    tick()
    meta, q = projector(b[n:])
    h = v-u
    d = ((u+v)*.5-a)*h
    target = d.sum(axis=1)
    # h is exact. Unique-column checks for q keep strict equalities only.
    left = np.ascontiguousarray(a[:, :n])
    right = np.ascontiguousarray(h[:, n:])
    tick()
    prod = right @ q
    gram = right @ right.T
    gram -= prod @ prod.T
    tick()
    gram *= left @ left.T
    tick()
    return dict(left=n, right=k-n, projection=meta), (gram, target, left, right, h)


def normalized(blocks, a, u, v, width, projection_error):
    raw, target, left, right, h = blocks
    m = len(a)
    g = m//width
    assert 1 <= width <= 64 and m == g*width
    if width == 1:
        c = raw
        d = target
    else:
        c = raw.reshape(g,width,g,width).sum(axis=(1,3))
        d = target.reshape(g,width).sum(axis=1)
    diag = np.diag(c)
    if not np.isfinite(diag).all() or np.min(diag) < 2.**-120:
        raise ValueError("unscaled diagonal")
    s = np.sqrt(diag)
    if not feasible(s):
        raise ValueError("normalizer")
    weights = up(grouped_norm(left,g)*grouped_norm(right,g)/s)
    # The exact normalized target and Gram divide by the *stored* s values.
    k = c/s[:,None]
    k /= s[None,:]
    i = np.triu_indices(g, 1) if g < 256 else None
    if i is not None:
        k[i] = k.T[i]
    else:
        # Copy the lower triangle in small pieces without a pair of dense index arrays.
        for j in range(g):
            k[j,j+1:] = k[j+1:,j]
    rhs = d/s
    d_size = up((grouped_norm(a,g)+grouped_norm(u,g)+grouped_norm(v,g))*grouped_norm(h,g)/s)
    kgap = up((projection_error+256*DOT)*norm(weights)**2)
    dgap = up(16*DOT*norm(d_size))
    if not (feasible(k) and feasible(rhs) and kgap < 1 and dgap < 1):
        raise ValueError("wide input bound")
    return k, rhs, s, dict(gram_gap=kgap, target_gap=dgap,
                            max_weight=float(np.max(weights)), weights_norm=norm(weights),
                            max_scale=float(np.max(s)), min_scale=float(np.min(s)))


def certify(k, rhs, kgap, dgap, tick=lambda: None):
    """Enclose the exact squared distance to the intersection of the bisectors."""
    g = len(rhs)
    assert k.shape == (g,g) and 0 <= kgap < 1 and 0 <= dgap < 1
    assert g <= 5000 and np.array_equal(k, k.T)
    nt, nk = norm(rhs), norm(k)
    j = np.diag_indices(g)
    for shift in (.25, .0625, .015625, .00390625, .000244140625):
        if shift <= kgap:
            raise ValueError("insufficient eigenvalue margin")
        tick()
        mat = k.copy()
        mat[j] -= shift
        try:
            l = np.linalg.cholesky(mat)
        except np.linalg.LinAlgError:
            continue
        if not feasible(l):
            raise ValueError("triangular proposal")
        made = perf_counter()
        tick()
        mat -= l @ l.T
        rem = up(norm(mat) + 8*DOT*(nk+norm(l)**2+sqrt(g)))
        del mat, l
        # Subtract from an exact dyadic shift, allow slack even after cancellation.
        floor = (shift-up(rem+kgap+DOT))/PAD
        if not 2.**-40 < floor < 1:
            raise ValueError("uncertified positive Gram")
        verified = perf_counter()
        tick()
        x = np.linalg.solve(k,rhs)
        after = perf_counter()
        if not feasible(x):
            raise ValueError("solution proposal")
        nx = norm(x)
        dot = float(rhs @ x)
        res = up(norm(rhs-k @ x)+4*DOT*(nt+nk*nx)+dgap+kgap*nx)
        slack = up((2*DOT*nt+dgap+res)*nx + 2*DOT*abs(dot))
        high2 = up(dot+up(slack+res**2/floor+4*DOT*abs(dot)))
        low2 = max(0., (dot-up(slack+4*DOT*abs(dot)))/PAD)
        if not 0 <= low2 <= high2 < 2.**100:
            raise ValueError("inconsistent squared bounds")
        upper = up(sqrt(high2))
        lower = sqrt(low2)/PAD
        assert lower <= upper
        meta = dict(shift=shift, remainder=rem, eigen_lower=floor, estimate2=dot,
                    inverse_residual=res, x_norm=nx, rhs_norm=nt, gram_norm=nk,
                    squared_lower=low2, squared_upper=high2, lower=lower, upper=upper,
                    verified_s=verified-made+perf_counter()-after, solve_s=after-verified)
        return meta, x
    raise ValueError("no verified shift")


def witness(blocks, a, b, u, v, width, s, k, rhs, bound, mask, tick=lambda: None):
    """Materialize an approximate interior shear and check direct nearest decisions.

    The exact witness is defined by the real solve at the certified margin,
    not by this floating matrix. No clipping rule or scale is refitted here.
    """
    g = len(s)
    n = blocks[2].shape[1]
    assert 0 <= mask < (1 << g)
    sg = np.array([1 if mask >> i & 1 else -1 for i in range(g)])
    cap = next((r for r in RADII if r > bound["upper"]), 2*bound["upper"]+1.)
    eps = (cap-bound["upper"])*sqrt(bound["eigen_lower"]/g)*.25
    assert eps > 0
    tick()
    x = np.linalg.solve(k, rhs+eps*sg)
    if not feasible(x):
        raise ValueError("unsafe witness coefficients")
    _, q = projector(b[n:])
    change = blocks[2].T @ (blocks[3]*np.repeat(x/s, width)[:,None])
    change -= (change @ q) @ q.T
    moved = a.copy()
    moved[:,n:] += blocks[2] @ change
    direct = (((moved-u)**2-(moved-v)**2)*.5).reshape(g,-1).sum(axis=1)
    factored = ((moved-(u+v)*.5)*(v-u)).reshape(g,-1).sum(axis=1)
    keep = change @ b[n:]
    if not all(np.isfinite(t).all() for t in (change,keep,direct/s,factored/s)):
        raise ValueError("nonfinite witness")
    return dict(mask_hex=format(mask, "x"), cap=cap, epsilon=eps,
                measured_norm=norm(change), fixed_residual=norm(keep),
                min_scaled_margin=float(np.min((direct/s)*sg)),
                max_scaled_error=float(np.max(np.abs(direct/s-eps*sg))),
                wrong=int(np.count_nonzero(direct*sg <= 0)),
                factored_min=float(np.min((factored/s)*sg)),
                factored_error=float(np.max(np.abs(factored/s-eps*sg))),
                factored_wrong=int(np.count_nonzero(factored*sg <= 0)))


def evaluate(blocks, a, b, u, v, width, projection_error, mask=None, tick=lambda: None):
    start = perf_counter()
    result = dict(width=width, certified=False)
    try:
        k, rhs, s, info = normalized(blocks,a,u,v,width,projection_error)
        result.update(info)
        measured = perf_counter()
        box, _ = certify(k,rhs,info["gram_gap"],info["target_gap"],tick)
        tested = perf_counter()
        result.update(box, certified=True, normalize_s=measured-start,
                      solve_and_verify_s=tested-measured,
                      yes=[r for r in RADII if r>box["upper"]],
                      no=[r for r in RADII if r<=box["lower"]])
        if mask is not None:
            result["witness"] = witness(blocks,a,b,u,v,width,s,k,rhs,box,mask,tick)
            result["witness_s"] = perf_counter()-tested
    except (ValueError, np.linalg.LinAlgError) as e:
        result["witness_unknown" if result["certified"] else "unknown"] = str(e)
    result["elapsed_s"] = perf_counter()-start
    return result
