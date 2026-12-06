"""Measure one public split checkpoint and its terminal action selection."""
from dataclasses import dataclass
import ctypes
from time import perf_counter_ns

import numpy as np

from live_terminal import PAD, WORDS, Device, summary


@dataclass
class Tail:
    delta: object
    incoming: object
    aux: object
    active: int
    staged: object
    prepare_staged: object
    compute_delta: object = None


class FusedDevice(Device):
    def __init__(self, torch, library):
        super().__init__(torch, library)
        self.fused = self.library.rekv_checkpoint_select
        ptr = ctypes.c_void_p
        self.fused.argtypes = self.run.argtypes + [ptr, ptr, ptr, ctypes.c_int]
        self.fused.restype = ctypes.c_int

    def synthetic_tail(self, fixture, checkpoint, triton):
        torch = self.torch
        image = np.frombuffer(fixture.image, dtype="<i4").copy()
        primary = image[:774].copy().view("<f4")
        image[:774] = (primary * np.float32(0.5)).view("<i4")
        aux_words = image[774:822].copy()
        image[774:822] = 0
        # Both waves contain real changes to mass and numerator, independent of
        # the selector's existing fixture generator.
        to_device = lambda a: torch.from_numpy(np.ascontiguousarray(a)).to("cuda")
        incoming = to_device(image)
        aux = to_device(aux_words)
        active = 1 if fixture.centered else 2
        delta = to_device(np.tile(primary.astype(np.float64) / (2 * active), (active, 1)))
        staged = torch.empty_like(incoming)

        def prepare_staged():
            return checkpoint[(4,)](delta, incoming, staged, aux, active, triton.next_power_of_2(active), 0,
                                    num_warps=4, enable_fp_fusion=False)

        return Tail(delta, incoming, aux, active, staged, prepare_staged)

    def stage_fused(self, fixture, tail, observations=None, real_delta=False, prepare_short=False):
        torch = self.torch
        if tail.active not in (1, 2):
            raise ValueError("fused benchmark supports a last wave of one or two actions")
        if real_delta and tail.compute_delta is None:
            raise ValueError("timed real delta requires K/V and actions")
        tape = self.upload_words(fixture.tape)
        if observations is None:
            observations = torch.tensor(fixture.observations or ((0.,) * 6,), device="cuda", dtype=torch.float64)
        caps = torch.tensor(fixture.caps, device="cuda", dtype=torch.float64)
        pool = len(fixture.tape) // (4 * WORDS)
        updated = torch.empty_like(tail.incoming)
        out = torch.empty((pool, 3), dtype=torch.int32, device="cuda")
        core = tuple(t.data_ptr() for t in (tape, observations, caps, out))
        extra = tuple(t.data_ptr() for t in (tail.delta, tail.aux, updated)) + (tail.active,)
        if prepare_short:
            projection = torch.empty(24, dtype=torch.int32, device="cuda")
            project = self.library.rekv_project
            ptr = ctypes.c_void_p
            project.argtypes = [ptr, ptr, ptr, ctypes.c_int, ptr]
            project.restype = ctypes.c_int
            short = self.library.rekv_select_projected
            short.argtypes = self.run.argtypes
            short.restype = ctypes.c_int
            tail.prepare_staged()
            status = project(tail.staged.data_ptr(), caps.data_ptr(), projection.data_ptr(), fixture.centered,
                             torch.cuda.current_stream().cuda_stream)
            if status:
                raise RuntimeError(f"CUDA projection launch returned error {status}")

        def launch(arm):
            path, selection = arm.split("_")
            mode = (2 if fixture.centered else 1) if selection == "live" else 0
            stream = torch.cuda.current_stream().cuda_stream
            if real_delta:
                tail.compute_delta()
            if path == "fused":
                status = self.fused(tail.incoming.data_ptr(), *core, pool, mode, stream, *extra)
            elif path == "short":
                status = short(projection.data_ptr(), *core, pool, mode, stream)
            else:
                if path == "staged":
                    tail.prepare_staged()
                status = self.run(tail.staged.data_ptr(), *core, pool, mode, stream)
            if status:
                raise RuntimeError(f"CUDA launch for {arm} returned error {status}")

        def check(arm, wanted):
            image = updated if arm.startswith("fused_") else tail.staged
            words = image.cpu().numpy().astype("<i4", copy=False).tobytes()
            if words != fixture.image:
                reference = np.frombuffer(fixture.image, dtype="<i4")
                mismatch = np.flatnonzero(np.frombuffer(words, dtype="<i4") != reference)
                raise ArithmeticError(f"{fixture.name} {arm}: checkpoint words differ at {mismatch[:12].tolist()}")
            got = tuple(tuple(a) for a in out.cpu().tolist() if tuple(a) != PAD)
            if got != wanted:
                raise ArithmeticError(f"{fixture.name} {arm}: expected {wanted}, got {got}")

        return launch, check

    def benchmark_fused(self, fixture, expected, tail, observations, warmup, repeats, inner, real_delta=False):
        launch, check = self.stage_fused(fixture, tail, observations, real_delta=real_delta)
        arms = ("staged_fixed", "fused_live", "staged_live", "fused_fixed")
        contrasts = (
            ("staged_live", "staged_fixed"), ("fused_live", "fused_fixed"),
            ("fused_live", "staged_live"), ("fused_fixed", "staged_fixed"),
            ("fused_live", "staged_fixed"),
        )
        return {
            "includes_last_wave_exact_and_proxy_operand_contribution_kernel": real_delta,
            "last_wave_actions": tail.active,
            "last_wave_delta_input_bytes": tail.active * 774 * 8,
            "directed_auxiliary_input_bytes": 48 * 4,
            "refreshed_checkpoint_output_bytes": 1024 * 4,
        } | self.measure(arms, contrasts, launch, check, fixture, expected, warmup, repeats, inner)

    def benchmark_short(self, fixture, expected, tail, observations, warmup, repeats, inner):
        launch, check = self.stage_fused(fixture, tail, observations, prepare_short=True)
        arms = ("vector_fixed", "short_live", "vector_live", "short_fixed")
        contrasts = (
            ("vector_live", "vector_fixed"), ("short_live", "short_fixed"),
            ("short_live", "vector_live"), ("short_fixed", "vector_fixed"),
        )
        return {
            "scope": "resident decision only, with both primary inputs already prepared",
            "input_bytes_excluding_common_candidate_and_observation_tapes": {"vector": 4112, "short": 96},
            "short_input": "six FP32 tuples of mass, projected excess numerator, rounding slack, and cap",
        } | self.measure(arms, contrasts, launch, check, fixture, expected, warmup, repeats, inner)

    def measure(self, arms, contrasts, launch, check, fixture, expected, warmup, repeats, inner):
        torch = self.torch
        choices = {arm: expected if arm.endswith("_live") else fixture.fixed for arm in arms}
        for arm in arms:
            launch(arm)
            check(arm, choices[arm])

        graphs = {}
        for arm in arms:
            for _ in range(warmup):
                launch(arm)
            torch.cuda.synchronize()
            graphs[arm] = torch.cuda.CUDAGraph()
            with torch.cuda.graph(graphs[arm]):
                for _ in range(inner):
                    launch(arm)

        events = {arm: [] for arm in arms}
        walls = {arm: [] for arm in arms}
        begin, end = (torch.cuda.Event(enable_timing=True) for _ in range(2))
        for rep in range(-warmup, repeats):
            cycle = arms if rep % 8 < 4 else arms[::-1]
            shift = rep % len(arms)
            for arm in cycle[shift:] + cycle[:shift]:
                torch.cuda.synchronize()
                t0 = perf_counter_ns()
                begin.record()
                graphs[arm].replay()
                end.record()
                end.synchronize()
                t1 = perf_counter_ns()
                if rep >= 0:
                    events[arm].append(1000. * begin.elapsed_time(end) / inner)
                    walls[arm].append((t1 - t0) / (1000. * inner))
        for arm in arms:
            graphs[arm].replay()
            check(arm, choices[arm])
        return {
            "device_event_us_per_item": {arm: summary(events[arm]) for arm in arms},
            "synchronized_graph_wall_us_per_item": {arm: summary(walls[arm]) for arm in arms},
            "paired_device_us_per_item": {
                f"{a}_minus_{b}": summary([x - y for x, y in zip(events[a], events[b])]) for a, b in contrasts
            },
            "checkpoint_and_action_words_verified_before_and_after_timing": True,
        }
