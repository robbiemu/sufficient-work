"""Alternate fixed schedules that restore an initial-order wave in parallel."""

import triton
import triton.language as tl

from fixed_reader import EXPSCALE, HEADS, SCALE, FixedReader, _raw_step


@triton.jit
def _restore_wave(Q, K, V, Geometry, Pivots, Mass, Num, NumNorm, BoundA, BoundB, Opened,
                  Plan, Selected, N: tl.constexpr, T: tl.constexpr, G: tl.constexpr,
                  START: tl.constexpr, SCALE: tl.constexpr, ES: tl.constexpr):
    h = tl.program_id(0)
    rank = START + tl.program_id(1)
    # The wave's first selection was made in the preceding guard. Its slot is
    # read-only during this launch, so all wave CTAs take the same decision.
    if tl.load(Selected + START) >= 0:
        tile = tl.load(Plan + rank)
        if tile >= 0:
            if (rank > START) & (h == 0):
                tl.store(Selected + rank, tile)
            _raw_step(Q, K, V, Geometry, Pivots, Mass, Num, NumNorm, BoundA, BoundB, Opened,
                      h, tile, h * T + tile, N, G, SCALE, ES, True, True, False)


class ParallelReader(FixedReader):
    """Use one full repair wave, or check one repair before a remaining wave.

    The checked wave boundary controls subsequent exact work and fallback.
    `selected` records every opened tile and `checks` counts actual guard
    evaluations. This schedule uses the ordinary static captured launch API.
    """

    def __init__(self, capture, *, schedule="parallel", **kwargs):
        if schedule not in ("parallel", "one_then_parallel") or kwargs.get("ordering", "initial") != "initial":
            raise ValueError("parallel schedules require an initial frozen order")
        super().__init__(capture, **kwargs)
        self.schedule = schedule

    def _launch_wave(self, start):
        return _restore_wave[(HEADS, self.budget - start)](
            *self._restore_args, self._plan_store, self._select_store, self.rows, self.tiles,
            self.pages, start, SCALE, EXPSCALE, num_warps=self.raw_warps,
            num_stages=1, enable_fp_fusion=False,
        )

    def launch_compact(self, *, inspect=False, record=False):
        packed, suffix = self._launch_producers(record)
        initial = self._launch_check(True)
        kernels = {"packed": packed, "suffix": suffix, "initial_check": initial} if inspect else None
        if self.budget:
            start = 0
            if self.budget > 1 and self.schedule == "one_then_parallel":
                first = self._launch_restore()
                middle = self._launch_check(False)
                if inspect:
                    kernels.update(restore_first=first, middle_check=middle)
                start = 1
            wave = self._launch_wave(start)
            final = self._launch_check(False)
            if inspect:
                kernels.update(restore_wave=wave, final_check=final)
        merge = self._launch_merge()
        if inspect:
            kernels["merge"] = merge
            return {name: kernel for name, kernel in kernels.items() if kernel is not None}
        return self.out
