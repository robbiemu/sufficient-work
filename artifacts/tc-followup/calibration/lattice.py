"""One exact shape/range test, plus numerical spectral estimates and construction checks."""
from bisect import bisect_left
from fractions import Fraction as Q
import numpy as np

RATE = (4, 6, 8)
WIDTH = (64, 256)


def field(u):
    e, j = divmod(u, 256)
    assert 0 <= e < 256
    return Q((256+j) << e, 1 << 136)  # (1+j/256)*2**(e-128)


def headroom(m, b, r, row2, col2, norm2):
    gamma2 = min(1, Q(347*(4*r*(m+64)-1).bit_length(), 250*r))
    weight = (gamma2*m/(3*((1 << b)-1)**2))**2*row2
    active = gamma2*32*col2/(12*255**2)
    goal = max(weight, active)*Q(144, m*32)

    def square(i):
        return field(i)**2

    word = bisect_left(range(65536), goal, key=square)
    report = dict(width=r, bits=b, payload=16+r*(b*m+8*64), raw=16*64*m,
                  small=16+r*(b*m+8*64) < 16*64*m, gamma2=str(gamma2),
                  binding="activation" if active >= weight else "weight")
    if word == 65536:
        return {**report, "available": False}
    assert square(word) >= goal and (word == 0 or square(word-1) < goal)
    sigma2 = Q(m*32, 144)*square(word)
    rest = min(norm2)/4-r*sigma2
    enough = min(norm2) > 0 and rest >= 0 and rest**2 >= 256*sigma2*max(norm2)
    # The centered-product noise alone forbids the requested target below this range.
    floor_fails = 4*r*sigma2 > min(norm2)
    assert not (enough and floor_fails)
    return dict(**report, word=word, step=str(field(word)), sigma2=str(sigma2),
                available=True, guaranteed=bool(enough), constant_exceeds=bool(floor_fails))


def references(y, e):
    m, n = y.shape
    assert n == 64 and m >= 64
    h = (y*y).reshape(m, 2, 32)
    row2 = int(h.sum(2).max())
    col2 = int(h.sum(0).max())
    totals = [int(t) for t in h.sum((0, 2))]
    assert 0 < min(totals) and max(totals) >= max(row2, col2)
    factor = Q(1, 1 << (-2*e))
    C = np.ldexp(y.astype(float), e)
    G = C.T @ C
    assert np.isfinite(G).all()
    for j in range(2):
        assert abs(np.trace(G[32*j:32*(j+1), 32*j:32*(j+1)])-float(totals[j]*factor)) < (
            1e-11*float(totals[j]*factor))
    meta = dict(m=m, exponent=2*e, largest_row_sq=row2, largest_column_sq=col2,
                frobenius_sq=totals, small_gram=G[np.triu_indices(64)].tolist())
    return meta, C


def screen(meta):
    factor = Q(1, 1 << -meta["exponent"])
    return [headroom(meta["m"], b, r, meta["largest_row_sq"]*factor,
                     meta["largest_column_sq"]*factor, [v*factor for v in meta["frobenius_sq"]])
            for r in WIDTH for b in RATE]


def hadamard():
    H = np.ones((1,1))
    for _ in range(6):
        H = np.block([[H,H],[H,-H]])
    H /= 8
    assert np.array_equal(H.T @ H, np.eye(64))
    return H


def sample(C, A, B, case, position):
    """Numerical witness for the equal-price development cases, independent of dither."""
    assert case["width"] == 64
    m = len(C)
    d = float(Q(case["step"]))
    s = float(Q(case["sigma2"]))**.5
    p = m/12
    q = 32*d*d/12
    b = case["bits"]
    U, vals, Vt = np.linalg.svd(C, full_matrices=False)
    tau = vals/np.sqrt(2.)
    z = np.maximum(0., tau/s-1.)
    mu = np.sqrt(z)
    # B is supplied in conventional orientation, so A @ B is the target.
    left = B @ (Vt.T*np.divide(np.sqrt(p)*mu, vals, out=np.zeros_like(mu), where=mu>0))
    right = (mu/(np.sqrt(p)*(1+z)))[:, None]*(U.T @ A)
    W0, X0 = A @ left, right @ B
    w_res = np.linalg.norm(W0-np.sqrt(p)*U*mu)/max(1., np.linalg.norm(W0))
    x_res = np.linalg.norm(X0-(mu/(np.sqrt(p)*(1+z)))[:, None]*(U.T @ C))/max(1., np.linalg.norm(X0))
    Wlim = ((1 << b)-1)/2
    Xlim = 255*d/2
    rng = np.random.default_rng([20261225, position, b])
    H = hadamard()
    attempts = []
    for _ in range(32):
        rotation = H*rng.choice([-1, 1], size=64)
        W, V = W0 @ rotation.T, rotation @ X0
        ratio = [float(np.max(abs(W))/Wlim), float(np.max(abs(V))/Xlim)]
        attempts.append(ratio)
        if max(ratio) <= 1:
            break
    losses = []
    for j in range(2):
        idx = slice(j*32, j*32+32)
        losses.append(float(np.sum((W @ V[:,idx]-C[:,idx])**2)+p*np.sum(V[:,idx]**2)
                            +q*np.sum(W**2)+64*p*q))
    expected = 64*s**2+sum(np.where(tau<s, tau**2, 2*s*tau-s**2))
    err = abs(expected-sum(losses)/2)/max(expected, 1e-300)
    return dict(bits=b, valid=bool(max(attempts[-1]) <= 1 and max(err, x_res, w_res) < 1e-8),
                left=float(w_res), right=float(x_res), attempts=attempts, losses=losses,
                expected=float(expected), error=float(err), positive=int(np.sum(z>0)))


def acquire(y, e, w, x, pos):
    meta, C = references(y, e)
    meta["tests"] = screen(meta)
    if pos < 14:
        meta["samples"] = [sample(C, w.astype(float), x.T.astype(float), r, pos)
                           for r in meta["tests"] if r["width"] == 64 and r["available"]]
    return meta
