#!/usr/bin/env python3
"""Audit and time fixed-copy and live late ReKV shortlist kernels."""
from __future__ import annotations
import argparse
import ctypes
from dataclasses import dataclass, replace
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path
import statistics
import struct
from time import perf_counter_ns


HEADS, WIDTH, IMAGE_WORDS = 6, 128, 1024
WORDS, OBSERVED_WORD, FIXED_WORD = 32, 27, 28
PAD = (-1, -1, -1)
TARGET = .05
PRICE = {(0, 1): 10880, (0, 2): 12800, (0, 3): 16384, (1, 3): 16384, (2, 3): 16384}
ZERO = (0.,) * HEADS


def f32(x):
    return struct.unpack("<f", struct.pack("<f", x))[0]


def bf16_center(x):
    b = struct.unpack("<I", struct.pack("<f", x))[0]
    b += 0x7fff + ((b >> 16) & 1)
    return struct.unpack("<f", struct.pack("<I", b & 0xffff0000))[0]


def coefficient_bits(x, compact):
    if not math.isfinite(x) or x < 0.:
        raise ValueError("a page coefficient must be nonnegative and finite")
    x = 0. if x == 0. else x
    word = struct.unpack("<Q", struct.pack("<d", x))[0]
    return word >> (42 if compact else 32)


def as_float64(word):
    return struct.unpack("<d", struct.pack("<Q", word))[0]


def as_float32(word):
    return struct.unpack("<f", struct.pack("<I", word))[0]


def as_int32(word):
    return struct.unpack("<i", struct.pack("<I", word))[0]


@dataclass(frozen=True)
class Candidate:
    page: int
    old: int = 0
    a: tuple = ZERO
    b: tuple = ZERO
    c: tuple = ZERO
    snap: tuple = ZERO
    dz: tuple = ZERO
    observation: int = -1


@dataclass(frozen=True)
class Fixture:
    name: str
    image: bytes
    tape: bytes
    observations: tuple
    caps: tuple
    fixed: tuple
    expected: tuple | None
    centered: bool = False


def make_image(z, n, a, b=ZERO, e=ZERO, d=ZERO, anchor=None, z0=None):
    primary = tuple(value for h in range(HEADS) for value in (z[h], *n[h]))
    payload = struct.pack("<774f24d", *primary, *a, *b, *e, *d)
    if anchor is not None:
        payload += struct.pack("<128f6d", *anchor, *z0)
    return payload.ljust(4 * IMAGE_WORDS, b"\xde")


def make_tape(candidates, fixed, centered=False):
    if not 1 <= len(candidates) <= 12 or len(fixed) > len(candidates):
        raise ValueError("a shortlist must contain between one and twelve pages")
    if len({p.page for p in candidates}) != len(candidates):
        raise ValueError("duplicate shortlist page")
    fixed = list(fixed) + [PAD] * (len(candidates) - len(fixed))
    by_page = {p.page: p for p in candidates}
    if len({a[0] for a in fixed if a != PAD}) != sum(a != PAD for a in fixed):
        raise ValueError("duplicate fixed action page")
    for page, old, new in fixed:
        if (page, old, new) == PAD:
            continue
        if page not in by_page or old != by_page[page].old or (old, new) not in PRICE:
            raise ValueError("fixed action did not match the staged mixed page")
        if centered and (old, new) != (0, 3):
            raise ValueError("centered comparison admits joint exact reads only")

    tape = bytearray()
    for p, action in zip(candidates, fixed):
        if p.old not in (0, 1, 2) or not 0 <= p.page < 2**31:
            raise ValueError("unsupported page identifier or mixed state")
        if p.observation >= 0 and p.old != 1:
            raise ValueError("a replacement V coefficient requires an exact-key page")
        if centered:
            if p.old != 0 or p.observation >= 0:
                raise ValueError("centered pages must be fully closed")
            tape += struct.pack("<12I12f", *(coefficient_bits(x, False) for x in (*p.a, *p.b)), *p.snap, *p.dz)
        else:
            packed = [
                coefficient_bits(a, True) | coefficient_bits(b, True) << 21 | coefficient_bits(c, True) << 42
                for a, b, c in zip(p.a, p.b, p.c)
            ]
            tape += struct.pack("<6Q12f", *packed, *p.snap, *p.dz)
        tape += struct.pack("<8i", p.page, p.old, 0, p.observation, *action, 0)
    return bytes(tape)


def read_tape(tape, centered=False):
    for words in struct.iter_unpack("<32I", tape):
        if centered:
            a = tuple(as_float64(word << 32) for word in words[:6])
            b = tuple(as_float64(word << 32) for word in words[6:12])
            c = ZERO
        else:
            decoded = [[], [], []]
            mask = (1 << 21) - 1
            for lo, hi in zip(words[:12:2], words[1:12:2]):
                combo = lo + (hi << 32)
                for i, dest in enumerate(decoded):
                    dest.append(as_float64(((combo >> (21 * i)) & mask) << 42))
            a, b, c = map(tuple, decoded)
        yield Candidate(
            words[24], words[25], a, b, c,
            tuple(map(as_float32, words[12:18])), tuple(map(as_float32, words[18:24])),
            as_int32(words[OBSERVED_WORD]),
        )


def independent_reference(fixture):
    """Enumerate subsets with the full projected numerator/denominator."""
    candidates = list(read_tape(fixture.tape, fixture.centered))
    values = struct.unpack_from("<774f24d", fixture.image)
    scale, upper = fixture.caps
    z = values[:774:129]
    rounded, caps, gaps = [], [], []
    for h, mass in enumerate(z):
        if not math.isfinite(mass) or mass <= 0.:
            return fixture.fixed, None
        center = [value / mass for value in values[129*h + 1:129*(h+1)]]
        y = [bf16_center(q) for q in center]
        rounded.append(y)
        caps.append(math.hypot(*y) + TARGET * scale)
        gaps.append(math.hypot(*(q - r for q, r in zip(center, y))) / scale)
    a, b, e, d = (values[774 + off:780 + off] for off in (0, 6, 12, 18))
    rad = [x + math.ldexp(y, -28) for x, y in zip(e, d)]
    anchor, initial_mass, distance = None, z, caps
    if fixture.centered:
        encoded = struct.unpack_from("<128f6d", fixture.image, 3288)
        anchor, initial_mass = encoded[:128], encoded[128:]
        distance = [math.dist(y, anchor) for y in rounded]

    moves = []
    for slot, p in enumerate(candidates):
        for new in (1, 2, 3):
            cost = PRICE.get((p.old, new))
            added = new ^ p.old
            if cost is None or (fixture.centered and new != 3):
                continue
            value = p.c
            if p.old == 1:
                value = fixture.observations[p.observation] if p.observation >= 0 else p.snap
            take_k = bool(added & 1)
            take_v = bool(added & 2)
            reduction = []
            for h in range(HEADS):
                key = p.a[h] + distance[h] * p.b[h] if take_k else 0.
                extra = value[h] if take_v else p.c[h] - p.snap[h] if p.old == 0 else 0.
                reduction.append(key + extra)
            option = 1 + 3 * slot + added - 1
            action = (p.page, p.old, new)
            change = p.dz if take_k and not fixture.centered else ZERO
            moves.append((option, cost, action, reduction, change))

    # The tie key is the row-major pair index. The empty subset is also legal.
    choices = [()] + [(move,) for move in moves]
    choices.extend(pair for pair in combinations(moves, 2) if pair[0][2][0] != pair[1][2][0])
    best_key, best_actions, best_gap = None, fixture.fixed, None
    for subset in choices:
        excesses = []
        for h in range(HEADS):
            mass = z[h] + math.fsum(p[4][h] for p in subset)
            if mass <= 0.:
                break
            remaining = a[h] + b[h] * distance[h] + rad[h] * (upper + caps[h])
            remain = remaining - math.fsum(p[3][h] for p in subset)
            excess = gaps[h] + remain / (scale * mass) - TARGET
            if fixture.centered:
                excess *= z[h] / initial_mass[h]
            if not math.isfinite(excess):
                break
            excesses.append(excess)
        if len(excesses) != HEADS:
            continue
        worst = max(excesses)
        bill = sum(p[1] for p in subset)
        tag = sum(p[0] * amount for p, amount in zip(subset, (1 + 3*len(candidates), 1)))
        key = (0, bill, worst, tag) if worst <= 0. else (1, worst, bill, tag)
        if best_key is None or key < best_key:
            best_key = key
            best_actions = tuple(p[2] for p in subset)
            best_gap = worst
    return best_actions, best_gap


def fixture_suite():
    def head(index, amount):
        return tuple(amount if h == index else 0. for h in range(HEADS))

    def make(name, candidates, a, expected, *, fixed=None, mass=(1.,)*HEADS,
             center=0., b=ZERO, obs=(), anchor=None, z0=None, caps=(1., 1.)):
        if fixed is None:
            p = candidates[0]
            fixed = ((p.page, p.old, 3),)
        n = tuple((center if h == 0 else 0.,) + (0.,)*(WIDTH - 1) for h in range(HEADS))
        centered = anchor is not None
        return Fixture(
            name, make_image(mass, n, a, b=b, anchor=anchor, z0=z0),
            make_tape(candidates, fixed, centered), obs, caps, fixed, expected, centered,
        )

    yield make("passing_price_first", [Candidate(20, a=head(0, .0018)),
               Candidate(10, c=head(0, .0035), snap=head(0, .0035))],
               (.051, .01, .01, .01, .01, .01), ((20, 0, 1),), fixed=((10, 0, 2),))
    twin = [Candidate(101, a=head(0, .002)), Candidate(102, c=head(1, .002), snap=head(1, .002))]
    twin_risk = (.051, .051, .01, .01, .01, .01)
    yield make("two_heads_two_actions", twin, twin_risk, ((101, 0, 1), (102, 0, 2)))
    yield make("same_tape_head_zero", twin, twin_risk, ((101, 0, 1),),
               mass=(1., 1.04, 1., 1., 1., 1.))
    yield make("same_tape_head_one", twin, twin_risk, ((102, 0, 2),),
               mass=(1.04, 1., 1., 1., 1., 1.))
    live_mass = [Candidate(301, a=head(0, .001), dz=head(0, .04))]
    yield make("signed_prospective_mass_helps", live_mass, head(0, .052), ((301, 0, 1),))
    yield make("nonpositive_prospective_mass_rejects", [replace(live_mass[0], dz=head(0, -2.))],
               head(0, .052), ())
    round_case = [Candidate(89, a=head(0, .0048))]
    yield make("exact_bf16_center", round_case, head(0, .0495), (), center=1., b=head(0, .0001))
    yield make("same_tape_bf16_midpoint", round_case, head(0, .0495), ((89, 0, 1),),
               center=1.00390625, b=head(0, .0001))
    obs_case = [Candidate(71, old=1, snap=head(0, .0001), observation=0),
                Candidate(82, old=2, a=head(0, .002))]
    yield make("same_tape_observed_c_high", obs_case, head(0, .0513), ((71, 1, 3),),
               obs=(head(0, .0032),))
    yield make("same_tape_observed_c_low", obs_case, head(0, .0513), ((82, 2, 3),),
               obs=(head(0, .0002),))
    yield make("equal_score_uses_tape_order", [Candidate(66, a=head(0, .002)),
               Candidate(33, a=head(0, .002))], head(0, .051), ((66, 0, 1),))
    pads = [Candidate(1000 + i) for i in range(10)]
    yield make("twelve_page_pool", twin + pads, twin_risk, ((101, 0, 1), (102, 0, 2)))
    q_case = [Candidate(44, a=head(0, .002)), Candidate(55, b=head(0, .003))]
    centered = dict(a=head(0, .051), b=head(0, .002), anchor=(0.,)*WIDTH,
                    z0=(.9, 1., 1., 1., 1., 1.))
    yield make("centered_q_anchor_exact", q_case, expected=((44, 0, 3),), **centered)
    yield make("centered_q_same_tape_anchor_distance", q_case, expected=((55, 0, 3),),
               center=2., **centered)


def validate_fixture(f):
    actions, excess = independent_reference(f)
    if f.expected is not None and actions != f.expected:
        raise ArithmeticError(f"{f.name}: expected {f.expected}, reference returned {actions}, excess={excess}")
    for p in read_tape(f.tape, f.centered):
        if p.observation >= len(f.observations):
            raise ValueError("observation index escaped the staged array")
    return actions, excess


def byte_bill(f):
    candidates = list(read_tape(f.tape, f.centered))
    slots = [p.observation for p in candidates if p.observation >= 0]
    return {
        "image_input": len(f.image),
        "candidate_input": len(f.tape),
        "scale_input": 16,
        "exact_k_observation_input": 48 * len(slots),
        "decision_input_total": len(f.image) + len(f.tape) + 16 + 48 * len(slots),
        "action_tape_output": len(candidates) * 12,
        "candidate_pages": len(candidates),
    }


def summary(samples):
    return {
        "p50": statistics.median(samples),
        "p95": sorted(samples)[math.ceil(.95 * len(samples)) - 1],
        "samples": samples,
    }


class Device:
    def __init__(self, torch, library):
        self.torch = torch
        self.library = ctypes.CDLL(str(library.resolve()))
        self.run = self.library.rekv_select
        v = ctypes.c_void_p
        self.run.argtypes = [v, v, v, v, v, ctypes.c_int, ctypes.c_int, v]
        self.run.restype = ctypes.c_int

    def upload_words(self, payload):
        words = tuple(row[0] for row in struct.iter_unpack("<i", payload))
        return self.torch.tensor(words, dtype=self.torch.int32, device="cuda")

    def stage(self, f, image=None, observation=None):
        torch = self.torch
        image = self.upload_words(f.image) if image is None else image
        tape = self.upload_words(f.tape)
        if observation is None:
            values = f.observations or ((0.,)*HEADS,)
            observation = torch.tensor(values, device="cuda", dtype=torch.float64)
        caps = torch.tensor(f.caps, device="cuda", dtype=torch.float64)
        count = len(f.tape) // (4*WORDS)
        out = torch.empty((count, 3), dtype=torch.int32, device="cuda")
        tensors = (image, tape, observation, caps, out)

        def launch(role):
            mode = (2 if f.centered else 1) if role == "live" else 0
            stream = torch.cuda.current_stream()
            pointers = tuple(a.data_ptr() for a in tensors)
            status = self.run(*pointers, count, mode, stream.cuda_stream)
            if status:
                raise RuntimeError(f"CUDA selector launch {role} returned error {status}")

        def actions():
            return tuple(tuple(row) for row in out.cpu().tolist() if tuple(row) != PAD)

        return launch, actions

    def benchmark(self, f, expected, warmup, repeats, inner, image=None, observation=None):
        torch = self.torch
        launch, actions = self.stage(f, image, observation)
        for arm, wanted in (("fixed", f.fixed), ("live", expected)):
            launch(arm)
            got = actions()
            if got != wanted:
                raise ArithmeticError(f"{f.name} {arm}: expected {wanted}, GPU returned {got}")

        arms = ("fixed", "live")
        graphs = {}
        for arm in arms:
            # Capture identical launch counts. One dependent CUDA stream serializes the kernels.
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
            for arm in arms if rep % 2 == 0 else arms[::-1]:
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
        for arm, wanted in (("fixed", f.fixed), ("live", expected)):
            graphs[arm].replay()
            if actions() != wanted:
                raise ArithmeticError(f"{f.name}: {arm} changed after timing")
        return {
            "device_event_us_per_item": {arm: summary(events[arm]) for arm in arms},
            "synchronized_graph_wall_us_per_item": {arm: summary(walls[arm]) for arm in arms},
            "paired_live_minus_fixed_device_us_per_item": summary([
                live - fixed for live, fixed in zip(events["live"], events["fixed"])
            ]),
            "fixed_and_live_outputs_verified_before_and_after_timing": True,
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--library", type=Path)
    parser.add_argument("--warmup", type=int, default=3)
    parser.add_argument("--repeats", type=int, default=20)
    parser.add_argument("--inner", type=int, default=128)
    args = parser.parse_args()
    if min(args.warmup, args.repeats, args.inner) < 1:
        parser.error("all timing count arguments must be positive")
    report = {
        "source_sha256": {
            name: sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
            for name in ("live_terminal.py", "live_terminal.cu")
        },
        "scope": "one resident compact-state decision, including matched input staging and action tape output",
        "exclusions": "K/V reads, guard, LP, pool construction, host/device transfer, initialization and graph capture",
        "traffic_scope": "logical addressed payload of this isolated kernel, not measured DRAM traffic",
        "numeric_scope": "ordinary FP64 shortlist forecast, no directed error enclosure or acceptance authority",
        "fixtures": {},
    }
    device = None
    if args.library:
        import torch
        if not torch.cuda.is_available():
            parser.error("CUDA is unavailable")
        torch.cuda.init()
        device = Device(torch, args.library)
        report["device"] = {
            "name": torch.cuda.get_device_name(), "capability": torch.cuda.get_device_capability(),
            "torch": str(torch.__version__), "cuda": torch.version.cuda,
            "library_sha256": sha256(args.library.read_bytes()).hexdigest(),
            "warmup": args.warmup, "repeats": args.repeats, "inner": args.inner,
        }
    for f in fixture_suite():
        selected, gap = validate_fixture(f)
        item = {
            "rule": "centered_Q" if f.centered else "split_K8_V4",
            "input_image_sha256": sha256(f.image).hexdigest(),
            "candidate_tape_sha256": sha256(f.tape).hexdigest(),
            "logical_bytes_each_arm": byte_bill(f),
            "fixed_actions": f.fixed, "independent_selected_actions": selected,
            "independent_projected_max_excess": gap,
            "selected_operand_bytes_outside_timing": sum(PRICE[old, new] for _, old, new in selected),
        }
        if device:
            item.update(device.benchmark(f, selected, args.warmup, args.repeats, args.inner))
        report["fixtures"][f.name] = item

    args.output.write_text(json.dumps(report, allow_nan=False, indent=2) + "\n")
    for name, item in report["fixtures"].items():
        delta = item.get("paired_live_minus_fixed_device_us_per_item")
        print(name, item["independent_selected_actions"], None if delta is None else round(delta["p50"], 3),
              flush=True)


if __name__ == "__main__":
    main()
