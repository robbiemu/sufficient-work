"""Optional stronger exclusion using leave-one-out distances and a dyadic recurrence."""
import hashlib
import math
import numpy as np


def gaps(x, steps):
    """A dual certificate of distance from each row to the hull of all other rows."""
    panels, w, d = x.shape
    assert d == 32 and w >= 4 and int(np.abs(x).max()) < 2**26
    direction = x - x.sum(axis=1, keepdims=True) // w
    best = np.zeros((panels, w), dtype=np.int64)
    j = np.arange(w)
    for t in range(steps):
        assert int(np.abs(direction).max()) < 2**27
        # |inner products| < 2^58, squared direction lengths < 2^59.
        projection = direction @ x.swapaxes(1, 2)
        own = projection[:, j, j].copy()
        projection[:, j, j] = -(1 << 61)
        nearest = projection.argmax(axis=2)
        separation = np.maximum(own - projection.max(axis=2), 0)
        square = np.einsum("ijk,ijk->ij", direction, direction)
        ceiling = np.sqrt(square.astype(float)).astype(np.int64) + 1
        assert ((0 < ceiling) & (ceiling < 2**30)).all() and (ceiling**2 >= square).all()
        best = np.maximum(best, separation // ceiling)
        if t + 1 < steps:
            neighbor = x[np.arange(panels)[:, None], nearest]
            direction = ((t+1) * direction + x - neighbor) // (t+2)
    assert (best < 2**30).all()
    return np.sort(best, axis=1)[:, ::-1]


def node_costs(points, dots, q2, cut):
    """Undercharge every node, granting all index and metadata access."""
    result = {}
    n = len(points)
    qnorm = np.array([[math.isqrt(int(z)) for z in row] for row in q2]).T
    assert (qnorm < 2**21).all() and (np.abs(dots) < 2**50).all()
    for w in (4, 8, 16, 32, 64, 128, 256):
        nodes = n // w
        size = nodes * w
        raw = dots[:, :, :size].reshape(4, 4, nodes, w)
        supports = raw.max(axis=3)
        # The sink is a duplicate of row one for the geometry only.
        # It cannot be proposed or chosen as an actual local prototype.
        def charge(lower, c):
            forced = (np.repeat(lower, w, axis=1) >= cut[1, :, :size]).any(axis=0)
            forced[0] = False
            return np.maximum(c, forced.reshape(nodes, w).sum(axis=1))

        if w > 64:
            result[w] = charge(supports.sum(axis=0), 1)
            continue
        lower = np.array([gaps(points[:size, g].reshape(nodes, w, 32), 6) for g in range(4)])
        # For c >= 9 use the support alone. For c = w the row cost is w.
        price = charge(supports.sum(axis=0), min(w, 9))
        for c in range(1, min(w, 9)):
            residual = qnorm[:, :, None, None] * lower[:, None, :, c, None]
            each = np.maximum(supports[..., None], raw + residual).sum(axis=0)
            # For every chosen ID j, each_h(j) is a lower bound on the
            # purchased sum of group supports. Max over c included IDs
            # dominates the c-th smallest over all candidate IDs.
            bound = np.partition(each, c - 1, axis=-1)[..., c - 1]
            price = np.minimum(price, charge(bound, c))
        result[w] = price
    return result


def recurrence(layers):
    roots, totals = None, []
    for width in sorted(layers):
        self_cost = layers[width]
        if roots is None:
            roots = self_cost
        else:
            paired = 2 * len(self_cost)
            children = roots[:paired].reshape(-1, 2).sum(axis=1)
            roots = np.r_[np.minimum(self_cost, children), roots[paired:]]
        totals.append(int(roots.sum()))
    return totals


def shortest_path(layers):
    """Independent scalar recurrence over chronological aligned intervals."""
    widths = sorted(layers)
    n = len(layers[widths[0]]) * widths[0]
    totals = []
    for last in widths:
        best = {n: 0}
        for i in range(n-4, -1, -4):
            best[i] = min(int(layers[w][i//w]) + best[i+w] for w in widths
                          if w <= last and i % w == 0 and i+w <= n)
        totals.append(best[0])
    return totals


def fixture():
    test = {4: np.array([3, 1, 2]), 8: np.array([2])}
    assert recurrence(test) == shortest_path(test) == [6, 4]
    corners = np.zeros((1, 4, 32), np.int64)
    corners[0, :, :2] = [(0, 0), (30, 0), (30, 40), (0, 40)]
    # Every corner is exactly 24 units from the triangle of the other three.
    gap = gaps(corners, 6)
    assert ((0 < gap) & (gap <= 24)).all()
    # With a duplicate, at least two leave-one-out separations vanish.
    corners[0, 0] = corners[0, 1]
    assert (gaps(corners, 6)[0, 2:] == 0).all()
    # A joint dot maximization over two groups can be strictly tighter.
    dots = np.array([[1, 0], [0, 1]])
    assert dots.max(axis=1).sum() == 2 and dots.sum(axis=0).max() == 1
    return True


def summary_dp(orders, base, budget):
    assert fixture()
    orders = dict(orders)
    orders["vary_order"] = {w: np.minimum(orders["contiguous"][w], orders["rotary_pairs"][w])
                            for w in orders["contiguous"]}
    output = {}
    for name, layers in orders.items():
        totals = recurrence(layers)
        assert totals == shortest_path(layers)
        digest = hashlib.sha256()
        for w in sorted(layers):
            digest.update(layers[w].astype("<u4").tobytes())
        bill = base + 256 * totals[-1]
        assert bill > budget
        output[name] = dict(rows_by_maximum_width=totals, joint_lower_no_index_B=bill,
                            beyond_split_B=bill-budget, costs_sha256=digest.hexdigest())
        print("variable", name, totals, bill - budget, flush=True)
    return output

