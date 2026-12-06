"""Prepare an immutable BF16 cache group and expose a checked attention read."""

from pathlib import Path
from types import SimpleNamespace
import sys

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
for path in (HERE / "device", HERE / "arithmetic", HERE / "seal", HERE.parents[1] / "scripts"):
    sys.path.insert(0, str(path))

from dense_triton import make_dense
from kv_cert_intervals import norm_bounds
from native import NativeSealer
from natural import make_natural
from packed_variants import PackedVariantReader
from seal import admit, merge_scales, widen


LIMIT = 0.04999999701976776


def _up32(x):
    rounded = np.asarray(x, dtype=np.float32)
    return np.where(rounded < x, np.nextafter(rounded, np.float32(np.inf)), rounded)


def _compact_group(q, k, v, sealed, sealer):
    count = (len(k) + 127) // 128
    prefix = sealed // 128
    stop = 128 * prefix
    fields = sealer(k[:stop].reshape(prefix, 128, 128), v[:stop].reshape(prefix, 128, 128))
    if fields.metadata.shape != (12, 4 * prefix):
        raise ValueError("the tight reader requires the twelve-field seal")
    tail = []
    for words in (k, v):
        operand = widen(words[stop:])
        admit(operand)
        tail.append(np.pad(operand, ((0, count * 128 - len(k)), (0, 0))).reshape(-1, 32, 128))
    value_lower, value_upper = norm_bounds(tail[1])
    key_rows = _up32(norm_bounds(tail[0])[1].max(axis=1))
    value_rows = _up32(value_upper.max(axis=1))
    geometry = np.pad(fields.metadata, ((0, 0), (0, 4 * (count - prefix))))
    geometry[:4, 4 * prefix:] = np.stack((key_rows, key_rows, value_rows, 8. * value_rows))
    u, vmax, tolerance = merge_scales(fields, value_lower.max(initial=0.), value_rows.max(initial=0.))
    return SimpleNamespace(
        bits=10, q=q, k=k, v=v, rows=len(k), sealed_tiles=prefix, tiles=count, total_pages=4 * count,
        km=fields.km, ks=fields.ks, vm=fields.vm, vs=fields.vs,
        key_high=fields.key_high, shared=fields.shared, metadata=geometry,
        uscale=u, vscale=vmax, tol=tolerance,
    )


class CertifiedGroup:
    """One fixed-length attention group with a mutable query and immutable K/V.

    Supply CPU uint16 arrays of the original BF16 words. Keep the group's
    tensors and scratch on one ordered CUDA stream. A different K/V image
    requires a new seal and admission check.
    """

    def __init__(self, q, k, v, *, sealed_rows=0, seal_library=None, dense_library=None, device="cuda"):
        if (q.ndim != 2 or q.shape[1] != 128 or not 1 <= len(q) <= 128
                or k.ndim != 2 or k.shape[1] != 128 or k.shape != v.shape
                or not 1 <= len(k) <= 65536 or not isinstance(sealed_rows, (int, np.integer))
                or not 0 <= sealed_rows <= len(k)
                or any(x.dtype != np.uint16 for x in (q, k, v))):
            raise ValueError("expected BF16 query and KV words at width 128")
        q, k, v = (np.ascontiguousarray(x) for x in (q, k, v))
        prepared = None
        if seal_library is not None and len(q) == 6 and sealed_rows >= 128:
            sealer = NativeSealer(seal_library, slope=True)
            try:
                prepared = _compact_group(q, k, v, sealed_rows, sealer)
            except ValueError:
                # A compact-domain failure is still eligible for checked dense.
                pass
        self.compact = prepared is not None
        if self.compact:
            reader = PackedVariantReader(prepared, schedule="parallel", budget=8, slope=True,
                                         wider=True, reciprocal=True, fallback=dense_library is None,
                                         device=device)
            self.query, self.output, self.pressure = reader.q, reader.out, reader.pressure
            if dense_library is not None:
                reader.fallback = make_natural(
                    reader.q, reader.k, reader.v, reader.out, reader.pressure,
                    library=dense_library, key_bound=float(prepared.metadata[1].max()),
                )
            self._run = reader.launch
        else:
            q, k, v = (torch.from_numpy(x.view(np.int16)).view(torch.bfloat16).to(device)
                       for x in (q, k, v))
            self.query, self.output = q, torch.empty_like(q)
            self.pressure = torch.empty(len(q), dtype=torch.float32, device=q.device)
            self._run = None
            if dense_library is not None and len(q) == 6:
                try:
                    self._run = make_natural(q, k, v, self.output, self.pressure,
                                             library=dense_library, force=True)
                except ValueError:
                    pass
            if self._run is None:
                self._run = make_dense(q, k, v, self.output, self.pressure, force=True)

    def enqueue(self):
        """Queue one read. A GPU consumer must check the returned pressures."""
        with torch.cuda.device(self.query.device):
            self._run()
        return self.output, self.pressure

    def read(self):
        """Queue a read and synchronize its certificate before returning."""
        y, pressure = self.enqueue()
        if not bool(torch.all((0 <= pressure) & (pressure <= LIMIT)).item()):
            raise ArithmeticError("one or more BF16 returns could not be certified")
        return y
