"""Append-only binary forest and shared six-head traversal for disjoint KV regions.

The leaves of a completed chunk are adjacent in its private spatial order.
Above that level adjacent chronological chunks merge by binary carries. All
nodes can therefore be numbered by dyadic aligned ranges of spatial leaf IDs.
"""

from dataclasses import dataclass, field
import heapq

import numpy as np

from kv_cert_intervals import (
    _inverse_sqrt_bounds, distance_upper, down, exp_bounds, norm_bounds,
    positive_sum_bounds, scores, up,
)
from replay_kv_decoder_certificates import f32_endpoint
from replay_kv_decoder_headroom import expand_bf16


def round_bf16(array):
    """Return the stored real value of a round-to-nearest-even BF16 center."""
    bits = np.asarray(array, dtype=np.float32).view(np.uint32)
    rounded = (bits + 0x7fff + ((bits >> 16) & 1)) >> 16
    return expand_bf16(rounded.astype(np.uint16))


def safe_product(x, y):
    """Directed upper bound for a product of nonnegative extended-real bounds."""
    with np.errstate(invalid="ignore", over="ignore", under="ignore"):
        result = up(x * y)
    return np.where((np.asarray(x) == 0.) | (np.asarray(y) == 0.), 0., result)


def stored_log_average(logits, weights=None):
    """Upper log average of exponentials along the last axis, stored in FP32.

    weights, when supplied, are exact nonnegative dyadic weights summing to one.
    A directed exponential verifies the log estimate. The maximum is a valid
    finite fallback independent of the quality of the platform logarithm.
    """
    pivot = logits.max(axis=-1)
    finite = np.isfinite(pivot)
    with np.errstate(invalid="ignore"):
        arg = np.where(finite[..., None], np.minimum(0., up(logits-pivot[..., None])), 0.)
    hi = exp_bounds(arg, arg)[1]
    if weights is None:
        mean = up(positive_sum_bounds(hi)[1] / logits.shape[-1])
    else:
        mean = positive_sum_bounds(safe_product(weights, hi))[1]
    mean = np.minimum(1., mean)
    candidate = f32_endpoint(up(pivot+np.log(mean)), upper=True)
    with np.errstate(invalid="ignore"):
        delta = np.where(finite, down(candidate-pivot), 0.)
    passed = (candidate >= pivot) | (exp_bounds(delta, delta)[0] >= mean)
    return np.where(finite & passed, candidate, f32_endpoint(pivot, upper=True))


def parent_balls(child_centers, child_radii):
    parent = round_bf16(child_centers.mean(axis=1))
    spread = distance_upper(child_centers, parent[:, None, :])
    return parent, f32_endpoint(up(child_radii+spread).max(axis=1), upper=True)


@dataclass
class RegionTree:
    base: object
    center: np.ndarray
    radius: np.ndarray
    sizes: np.ndarray
    levels: list
    children: np.ndarray
    roots: np.ndarray
    profiles: dict = field(default_factory=dict)
    absolute_profiles: dict = field(default_factory=dict)

    @classmethod
    def build(cls, base):
        centers, radii = [base.center], [base.radius]
        levels = [(0, len(base.center))]
        roots = []
        while len(centers[-1]) >= 2:
            c, r = centers[-1], radii[-1]
            offset, length = levels[-1]
            if length % 2:
                roots.append(offset+length-1)
            pairs = length//2
            child_centers = c[:2*pairs].reshape(pairs, 2, c.shape[1])
            parent, radius = parent_balls(child_centers, r[:2*pairs].reshape(-1, 2))
            centers.append(parent)
            radii.append(radius)
            levels.append((offset+length, pairs))
        start, n = levels[-1]
        if n:
            roots.append(start)
        nodes = start + n
        child_ids = np.full((nodes, 2), -1, dtype=int)
        sizes = np.empty(nodes, dtype=int)
        for level, (start, count) in enumerate(levels):
            sizes[start:start+count] = base.members.shape[1] * 2**level
            if level:
                child_ids[start:start+count] = levels[level-1][0]+np.arange(2*count).reshape(-1, 2)
        return cls(base, np.concatenate(centers), np.concatenate(radii), sizes, levels,
                   child_ids, np.asarray(roots, dtype=int))

    def materialize(self, indices, keys):
        self.base.materialize(indices, keys)
        todo = sorted(set(map(int, indices))-self.profiles.keys())
        for start in range(0, len(todo), 8):
            ids = todo[start:start+8]
            lo, hi = scores(self.base.library[ids], self.center)
            ell = np.empty_like(lo)
            leaves = len(self.base.center)
            ell[:, :leaves] = [self.base.profiles[k] for k in ids]
            for offset, count in self.levels[1:]:
                parents = slice(offset, offset+count)
                children = self.children[parents]
                delta = up(hi[:, children]-lo[:, parents, None])
                ell[:, parents] = stored_log_average(up(ell[:, children]+delta))
            self.profiles.update(zip(ids, ell))

    def materialize_absolute(self, indices, keys):
        self.base.materialize_absolute(indices,keys)
        todo = sorted(set(map(int,indices))-self.absolute_profiles.keys())
        for start in range(0,len(todo),8):
            ids = todo[start:start+8]
            ell = np.empty((len(ids),len(self.center)))
            ell[:,:len(self.base.center)] = [self.base.absolute_profiles[i] for i in ids]
            for offset,count in self.levels[1:]:
                nodes = slice(offset,offset+count)
                ell[:,nodes] = stored_log_average(ell[:,self.children[nodes]])
            self.absolute_profiles.update(zip(ids,ell))

    def logmean_upper(self, query, keys, use_profile, choose_mixture):
        """Use center geometry or the best of its calibration mixtures and singles."""
        heads, d = query.shape
        quant = _inverse_sqrt_bounds(d)[1]
        center = scores(query, self.center)[1]
        dev = safe_product(safe_product(norm_bounds(query)[1][:, None], self.radius), quant)
        upper = up(center+dev)
        if not use_profile:
            return upper, 0, []
        library = self.base.library
        per_head = len(library)//heads
        columns = 0
        residuals = []
        for h, q in enumerate(query):
            start = per_head*h
            lib = library[start:start+per_head]
            idx, coeff, rad = choose_mixture(q, lib)
            self.materialize(idx+start, keys)
            columns += len(idx)
            profiles = np.asarray([self.profiles[int(i)+start] for i in idx])
            deps = safe_product(safe_product(distance_upper(lib[idx], q)[:, None], self.radius), quant)
            alone = up(up(profiles+deps)+center[h]).min(axis=0)
            mix_deviation = safe_product(safe_product(rad, self.radius), quant)
            mixed = up(up(stored_log_average(profiles.T, coeff)+mix_deviation)+center[h])
            upper[h] = np.minimum(upper[h], np.minimum(alone, mixed))
            qnorm = np.linalg.norm(q)
            residuals.append(float(rad/qnorm) if qnorm else 0.)
        return upper, columns, residuals

    def cut(self, max_size):
        """Disjoint frontier made by splitting every larger root recursively."""
        pending = self.roots.tolist()
        result = []
        while pending:
            node = pending.pop()
            if self.sizes[node] <= max_size:
                result.append(node)
            else:
                pending.extend(self.children[node])
        return np.asarray(result, dtype=int)

    def any_order_cost(self, upper, raw_lo, total_hi):
        """Conservatively share each ancestor's omission cost among its leaves."""
        mass_lo = np.zeros_like(upper)
        leaves = len(self.base.center)
        mass_lo[:, :leaves] = raw_lo
        for offset, count in self.levels[1:]:
            nodes = slice(offset, offset+count)
            mass_lo[:, nodes] = positive_sum_bounds(mass_lo[:, self.children[nodes]])[0]
        leaves_per_node = self.sizes/self.base.members.shape[1]
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            cost = np.maximum(0., down(down(down(down(39.*upper)+mass_lo) / total_hi[:, None])
                                      / leaves_per_node))
        cost = np.where(np.isnan(cost), 0., cost)
        for offset, count in reversed(self.levels[1:]):
            nodes = slice(offset, offset+count)
            children = self.children[nodes]
            cost[:, children] = np.minimum(cost[:, children], cost[:, nodes, None])
        return cost[:, :leaves]


def traverse(tree, upper, raw_lo, initial_lo, accept):
    """Expose just the roots, children of expanded nodes, and selected raw leaves.

    Heaps use revealed upper bounds. Approximate running masses only schedule
    work. Every accepted early stop sums a disjoint live frontier outwards and
    delegates the returned-vector check to accept().
    """
    heads, n = upper.shape
    active = np.zeros(n, dtype=bool)
    active[tree.roots] = True
    queues = [[(-upper[h,r], int(r)) for r in tree.roots] for h in range(heads)]
    for heap in queues:
        heapq.heapify(heap)
    held = initial_lo.copy()
    remaining = upper[:, tree.roots].sum(axis=1)
    opened = []
    visits = len(tree.roots)
    step = 0
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        while True:
            if step % 16 == 0 or not np.all(np.isfinite(remaining)):
                remaining = upper[:, active].sum(axis=1)
            if np.all(39.*remaining <= 1.000001*held) or not active.any():
                u = (positive_sum_bounds(upper[:, active])[1] if active.any()
                     else np.zeros(heads))
                result = accept(opened, u)
                if result is not None:
                    return opened, visits, result
            if not active.any():
                break
            ratio = np.where(remaining == 0., -np.inf, np.log(remaining)-np.log(held))
            h = int(ratio.argmax())
            while queues[h] and not active[queues[h][0][1]]:
                heapq.heappop(queues[h])
            _, node = heapq.heappop(queues[h])
            active[node] = False
            remaining = np.maximum(0., remaining-upper[:, node])
            child = tree.children[node]
            if child[0] < 0:
                opened.append(node)
                held += raw_lo[:, node]
            else:
                active[child] = True
                visits += 2
                remaining += upper[:, child].sum(axis=1)
                for h, heap in enumerate(queues):
                    heapq.heappush(heap, (-upper[h,child[0]], int(child[0])))
                    heapq.heappush(heap, (-upper[h,child[1]], int(child[1])))
            step += 1
    return opened, visits, None


def packed_header(center, radius, profile):
    """Canonical packed BF16 center, FP32 radius, and FP32 calibration columns."""
    bits = (np.asarray(center,dtype="<f4").view("<u4") >> 16).astype("<u2")
    if not np.array_equal(expand_bf16(bits), center):
        raise ValueError("the stored center must be BF16")
    scalars = np.r_[radius,profile]
    encoded = np.asarray(scalars, dtype="<f4")
    if not np.array_equal(encoded.astype(np.float64),scalars):
        raise ValueError("the stored bounds must be FP32")
    return bits.tobytes()+encoded.tobytes()


class AppendOnlyForest:
    """Seal a chunk once, write immutable headers, and merge equal-sized roots."""

    def __init__(self, chunk, leaf, library, make_regions, *, absolute=False):
        self.chunk = chunk
        self.leaf = leaf
        self.library = library
        self.make_regions = make_regions
        self.absolute = absolute
        self.tail = []
        self.chunks = 0
        self.headers = {}
        self.offsets = []
        self.roots = {}
        self.max_carries = 0
        self.carries = 0

    def append(self, key):
        self.tail.append(np.array(key, copy=True))
        if len(self.tail) < self.chunk:
            return
        keys = np.asarray(self.tail)
        base = self.make_regions(keys,self.library)
        tree = RegionTree.build(base)
        if self.absolute:
            tree.materialize_absolute(range(len(self.library)),keys)
            columns = tree.absolute_profiles
        else:
            tree.materialize(range(len(self.library)),keys)
            columns = tree.profiles
        table = np.asarray([columns[i] for i in range(len(self.library))]).T
        self.offsets.append(base.members.astype("<u2").tobytes())
        start = self.chunk*self.chunks
        for node, count in enumerate(tree.sizes):
            level = (int(count)//self.leaf).bit_length()-1
            pos = start+(node-tree.levels[level][0])*int(count)
            self.headers[pos,int(count)] = packed_header(tree.center[node],tree.radius[node],table[node])
        c, r, ell = tree.center[-1], tree.radius[-1], table[-1]
        count = self.chunk
        carries = 0
        while count in self.roots:
            left_start, left_c, left_r, left_ell = self.roots.pop(count)
            pair = np.stack((left_c,c))
            parent, radius = parent_balls(pair[None,:,:],np.asarray([[left_r,r]]))
            children = np.column_stack((left_ell,ell))
            if self.absolute:
                ell = stored_log_average(children)
            else:
                lo, hi = scores(self.library,np.vstack((pair,parent)))
                correction = up(hi[:,:2]-lo[:,2,None])
                ell = stored_log_average(up(children+correction))
            c,r = parent[0],radius[0]
            start = left_start
            count *= 2
            self.headers[start,count] = packed_header(c,r,ell)
            carries += 1
        self.roots[count] = start,c,r,ell
        self.max_carries = max(self.max_carries,carries)
        self.carries += carries
        self.chunks += 1
        self.tail = []
