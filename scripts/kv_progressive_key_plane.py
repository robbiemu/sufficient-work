"""Read a coarse key prefix and a separate refinement plane from one exact key wire."""

import numpy as np

from kv_capped_staging import SparseKeyTiles
from kv_cert_intervals import box_scores, scores
from kv_narrow_bins import pack_indices, unpack_indices
from replay_kv_channel_bins import bin_endpoints
from replay_kv_decoder_headroom import expand_bf16
from replay_kv_lossless_exponents import RECORD, WIDTH
from replay_kv_streaming_lattice import MU, R, RV, total_stats


PLANE_BYTES = RECORD * (WIDTH//8)


class ProgressiveKeyTiles(SparseKeyTiles):
    def __init__(self, packed, tail, n, policy, quota, wire):
        super().__init__(packed, tail, n, policy)
        if packed.fields.bits != 8 or policy.records < self.n_records or not 0 <= quota <= 1:
            raise ValueError("this progressive experiment keeps the coarse prefix resident")
        self.bits = 7
        self.bin_bytes -= PLANE_BYTES
        self.quota = quota
        self.high_codes, self.eighth_plane = wire
        self.streams[3] -= PLANE_BYTES * int((~self.tags).sum())
        self.direct_rank = self.rank_aligned.copy()
        self.rank_aligned += PLANE_BYTES * (~self.tags)
        self.planes = {}
        self.plane_ids = []
        self.plane_prepass = []
        self.completion_planes = PLANE_BYTES * int((~self.tags).sum())

    @staticmethod
    def pack(packed):
        codes = packed.fields.low_byte
        coarse = pack_indices(codes.astype(np.uint16) >> 1, 7)
        planes = np.packbits(codes & 1, axis=-1, bitorder="little")
        if coarse.nbytes + planes.nbytes != codes.nbytes:
            raise ArithmeticError("the two streams did not partition the eight-bit key code")
        rebuilt = 2 * unpack_indices(coarse, 7) + np.unpackbits(planes, axis=-1, bitorder="little")
        if not np.array_equal(codes, rebuilt):
            raise ArithmeticError("the progressive streams did not reconstruct the original key prefixes")
        return coarse, planes

    def fields(self, b):
        index = self.codes[b]
        return self.packed.fields.endpoints[:, index].copy(), self.high_codes[index].copy()

    @staticmethod
    def fine_bounds(tile, plane):
        ends, coarse = tile
        low, high = expand_bf16(ends)
        idx = 2 * unpack_indices(coarse, 7)
        if plane is None:
            # The two adjacent eight-bit cells form one seven-bit parent.
            lower, _ = bin_endpoints(low, high, idx, 8)
            _, upper = bin_endpoints(low, high, idx + 1, 8)
            return lower, upper
        idx += np.unpackbits(plane, axis=-1, bitorder="little")
        return bin_endpoints(low, high, idx, 8)

    def bounds(self, tile):
        return self.fine_bounds(tile, None)

    def read_plane(self, b):
        if self.tags[b] or b in self.plane_ids:
            raise ArithmeticError("a previously unavailable refinement plane must be read just once")
        data = self.eighth_plane[self.codes[b]].copy()
        self.plane_ids.append(b)
        self.rank += PLANE_BYTES
        self.padded_rank += PLANE_BYTES
        self.rank_aligned[b] = self.direct_rank[b]
        return data

    def prepare(self, query, stats, cap_hi, allowance, update, accepted):
        # This only proposes reads. The updated intervals drive the same guard.
        eligible = np.flatnonzero(~self.tags)
        limit = min(len(eligible), int(np.ceil(self.quota * len(eligible))), max(0, allowance//PLANE_BYTES))
        if not limit or accepted():
            return
        denominator = np.maximum(total_stats(stats)[:, MU], 1e-300)
        gap = (stats[eligible, :, RV] + cap_hi*stats[eligible, :, R]) / denominator
        # A short exact suffix is preferable to spending a plane alone.
        priority = gap.max(axis=1) * np.minimum(1., self.direct_rank[eligible]/PLANE_BYTES)
        for b in eligible[np.argsort(-priority, kind="stable")[:limit]]:
            b = int(b)
            plane = self.read_plane(b)
            self.planes[b] = plane
            self.plane_prepass.append(b)
            lower, upper = self.fine_bounds(self.cache[b][0], plane)
            lo, hi = box_scores(query, lower, upper)
            update(b, (lo[0], hi[1]))
            self.cache_peak = max(self.cache_peak, len(self.cache)*self.bin_bytes + len(self.planes)*PLANE_BYTES)
            self.cache_written += PLANE_BYTES
            if accepted():
                break

    def exact(self, query, b):
        tile, _ = self.cache.pop(b)
        plane = self.planes.pop(b) if b in self.planes else self.read_plane(b)
        lower, upper = self.fine_bounds(tile, plane)
        known = self.packed.suffix.read(b, lower, upper)
        self.rank += int(self.rank_lengths[b])
        self.padded_rank += int(self.direct_rank[b])
        return scores(query, expand_bf16(known))
