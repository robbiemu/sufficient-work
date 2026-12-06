"""Pair the frozen decoder schedules with the original directed exact stage."""

from argparse import ArgumentParser, Namespace
from dataclasses import dataclass, field
from hashlib import sha256
import json
from pathlib import Path
from struct import pack_into, unpack_from
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RESIDENT = HERE.parents[1] / "rekv-solve" / "directional" / "resident"
sys.path.insert(0, str(RESIDENT))

import batched
import risk_fixed
import stacked
import swap_replay

R = stacked.R
FREEZE = json.loads((HERE / "freeze.json").read_text())
ORIGINAL = json.loads((RESIDENT / "swap-freeze.json").read_text())
RISK_SPECS = {f"F_{name}": spec for name, spec in risk_fixed.specs()}


class FileWithProbe(stacked.ExactFile):
    """The offline diagnostic can request terms through the same verified file."""

    def bind(self, *args):
        self.read_moments = super().bind(*args)
        return self.read_moments


def shortened_live(ids, gain, need):
    order = swap_replay.proposal(ids, gain, need)
    need = need.astype(np.float32)
    if (need > 0).sum() <= 1:
        return order
    limit = len(swap_replay.build_seed(gain, need)) + 2
    head = order[:limit]
    return np.r_[head, ids[~np.isin(ids, head)]]


def encode_lists(ids, gains):
    """Pack six permutations of at most 16 entries in one 128-byte line."""
    count = len(ids)
    if not 0 < count <= 16:
        raise ValueError("unsupported switch shortlist size")
    ranking = np.argsort(-gains, axis=1, kind="stable").astype(np.uint8)
    nibbles = np.zeros((6, 16), dtype=np.uint8)
    nibbles[:, :count] = ranking
    words = nibbles[:, ::2] | (nibbles[:, 1::2] << 4)
    packet = bytearray(128)
    pack_into("<B", packet, 0, count)
    pack_into(f"<{count}H", packet, 1, *ids)
    packet[33:81] = words.tobytes()
    return bytes(packet)


def decode_lists(packet):
    count = packet[0]
    ids = unpack_from(f"<{count}H", packet, 1)
    words = np.frombuffer(packet, dtype=np.uint8, offset=33, count=48).reshape(6, 8)
    ranking = np.empty((6, 16), dtype=np.uint8)
    ranking[:, ::2] = words & 15
    ranking[:, 1::2] = words >> 4
    return ids, ranking[:, :count]


@dataclass
class Plans:
    prefix: object
    fixed: object
    live_packet: bytes
    switch_packet: bytes
    prefix_command_bytes: int
    candidates: tuple
    forecast_mass: object = None
    forecast_distance: object = None

    def packet_mode(self):
        if not self.live_packet:
            return "inactive"
        word = unpack_from("<Q", self.live_packet)[0]
        return "two_head" if word & (1 << 11) else "six_head"


def initial_plans(data, forecast):
    """Capture the existing planner's six forecast gains before quantization."""
    encode = batched.encode
    exposed = []

    def expose(ids, gain, *args):
        exposed.append((tuple(int(j) for j in ids), gain, args[-1]))
        return encode(ids, gain, *args)

    batched.encode = expose
    try:
        prefix, plan, use, charge = batched.initial(data, forecast, 8, True)
    finally:
        batched.encode = encode

    candidates, gains, near = exposed[0] if exposed else ((), None, None)
    if not use:
        return Plans(prefix, plan, b"", b"", charge, candidates)

    base, check, _, _, _, scale, *_ = data
    distance = check(base)[1]
    crisk, coherence, zdev = forecast[:3]
    estimated = scale * (np.sqrt((distance / scale)**2 + (.9 * crisk)**2) + .07 * coherence)
    forecast_mass = base[0] * np.exp(-1.5 * zdev)
    fixed = batched.order(*batched.decode(plan, forecast_mass, estimated, scale), near)
    return Plans(prefix, fixed, plan, encode_lists(candidates, gains), charge, candidates,
                 forecast_mass, estimated)


def switch_pages(packet, trial):
    ids, ranking = decode_lists(packet)
    used = 0
    cursor = [0] * 6
    for _ in ids:
        head = int(trial.pressure.argmax())
        while used & (1 << int(ranking[head, cursor[head]])):
            cursor[head] += 1
        selected = int(ranking[head, cursor[head]])
        used |= 1 << selected
        trial.heads.append(head)
        yield ids[selected]


@dataclass
class Trial:
    data: tuple
    state: tuple = field(init=False)
    output: object = field(init=False)
    distance: object = field(init=False)
    pressure: object = field(init=False)
    done: bool = field(init=False)
    pages: list = field(default_factory=list)
    stages: list = field(default_factory=list)
    heads: list = field(default_factory=list)

    def __post_init__(self):
        self.state = self.data[0]
        self.check()

    def check(self):
        self.output, self.distance, self.pressure, self.done = self.data[1](self.state)

    def stage(self, wave):
        count = len(self.pages)
        for next_page in wave:
            page = int(next_page)
            self.pages.append(page)
            self.state = next(self.data[2](self.state, (page,)))
            self.check()
            if self.done:
                break
        self.stages.append(len(self.pages) - count)

    def retire(self):
        if set(self.pages) != set(range(self.data[7].shape[1])):
            raise ArithmeticError("cannot retire unopened pages")
        self.state = (*self.state[:2], np.zeros(6), np.zeros(6), *self.state[4:])
        self.check()
        if not self.done:
            raise ArithmeticError("fully opened guard rejected")


def run_matched(data, plan, policy, complete, raw_bytes, common):
    spent = dict(cmd=0, write=0, read=0, broad=0)
    trial = None
    fallback_bytes = 0
    retired = False
    reason = None
    try:
        if data is None or plan is None:
            raise ArithmeticError("initial preparation rejected")
        with np.errstate(invalid="raise", over="raise", divide="raise"):
            trial = Trial(data)
            live = policy in ("live", "switch", "frozen_gain") and bool(plan.live_packet)
            if not trial.done:
                spent["cmd"] = plan.prefix_command_bytes
                spent["write"] = 128 if live else 0
                if not live and len(plan.fixed):
                    spent["cmd"] += 128
                trial.stage(plan.prefix)
                if not trial.done and len(plan.fixed):
                    if live:
                        spent["read"] = 128
                        spent["cmd"] += 256
                        if policy == "switch":
                            wave = switch_pages(plan.switch_packet, trial)
                        else:
                            mass, distance = trial.state[0], trial.distance
                            if policy == "frozen_gain":
                                mass, distance = plan.forecast_mass, plan.forecast_distance
                            gain = swap_replay.decode_live(plan.live_packet, mass, distance, data[5])
                            wave = shortened_live(*gain, trial.pressure - .05)
                    else:
                        spent["cmd"] += 128
                        wave = plan.fixed
                    trial.stage(wave)
                count = data[7].shape[1]
                if not trial.done and len(trial.pages) < count:
                    wave = np.setdiff1d(np.arange(count), trial.pages)
                    spent["broad"] = (2 * stacked.align(4 * len(wave)) +
                                      2 * stacked.align((count + 7) // 8) + 16384)
                    trial.stage(wave)
                if not trial.done:
                    trial.retire()
                    retired = True
            output, pressure = trial.output, float(trial.pressure.max())
    except (ArithmeticError, ValueError) as exc:
        output, caps = complete()
        pressure = float(caps.max())
        fallback_bytes = raw_bytes
        reason = str(exc)
    pages = trial.pages if trial else []
    if len(set(pages)) != len(pages) or pressure > .05:
        raise RuntimeError("invalid named-page issuance")
    fields = dict(spent, ids=pages)
    bill = batched.charge(common, fields, True) + fallback_bytes
    return dict(pages=pages, stages=trial.stages if trial else [], charged=bill,
                fallback_bytes=fallback_bytes, pressure=pressure, reason=reason,
                command=spent["cmd"], short_write=spent["write"], short_read=spent["read"],
                broad=spent["broad"], switch_heads=trial.heads if trial else [], retired=retired), output


def run_portfolio(data, forecast, name, complete, raw_bytes, common, pages, warm, rejected):
    if name in RISK_SPECS:
        record, output = batched.safe_replay(data, forecast, complete, raw_bytes, common, **RISK_SPECS[name])
        return dict(pages=record["ids"], stages=record["stages"],
                    charged=record["charged"], fallback_bytes=record["completion"],
                    pressure=record["pressure"], reason=record.get("reason"),
                    command=record["cmd"], short_write=record["write"],
                    short_read=record["read"], broad=record["broad"], switch_heads=[]), output

    record, output, event = stacked.plan(data, forecast, stacked.policies(warm)[name],
                                         complete, raw_bytes, common, pages, trace=True, rejected=rejected)
    stages = [part["ids"] for part in record[-1]]
    named = [p for part in stages for p in part]
    command = sum(2 * stacked.align(4 * len(part)) for part in stages)
    # The original fixed replay charges on-demand coefficients below its
    # nominal tape ledger. None of the frozen fixed optimizers rescan scores.
    if record[5]:
        raise RuntimeError("unexpected fixed portfolio coefficient rescan")
    billed = record[0] + 1536 + 256 * len(named) + command
    return dict(pages=named, stages=list(map(len, stages)), charged=billed,
                fallback_bytes=event["dense_bytes"], pressure=record[6],
                reason=event.get("reason"), command=command, short_write=record[3],
                short_read=record[4], broad=0, switch_heads=[], retired=event["retired"]), output


def diagnostic(data, plan, files, incumbent):
    """Test concrete sequences in a finite beam, preserving directed order."""
    if data is None or not len(plan.candidates):
        return {"tested": 0, "better": False}
    trial = Trial(data)
    if trial.done:
        return {"tested": 0, "better": False}
    trial.stage(plan.prefix)
    if trial.done:
        return {"tested": 0, "better": False}

    width = FREEZE["diagnostic"]["beam_width"]
    candidates = plan.candidates
    limit = min(len(candidates), FREEZE["diagnostic"]["max_tail_depth"],
                len(incumbent["pages"]) - len(trial.pages) - 1)
    if limit < 1:
        return {"tested": 0, "better": False}
    moments = {j: files.read_moments(j) for j in candidates}
    checked = 0
    beam = [(0., (), trial.state)]
    for _ in range(limit):
        next_beam = []
        for _, ids, state in beam:
            z, y, au, bu, extra, total = state
            for j in candidates:
                if j in ids:
                    continue
                dz, dy, da, db, de, du = moments[j]
                updated = (z + dz, y + dy, R.up(au - da), R.up(bu - db),
                           R.add(extra, de), R.add(total, du))
                output, _, pressure, passes = data[1](updated)
                checked += 1
                score = float(pressure.max())
                order = (*ids, j)
                if passes:
                    # Re-run the witness using the ordinary named-file path.
                    witness = Trial(data)
                    witness.stage(plan.prefix)
                    witness.stage(order)
                    if not witness.done or not np.array_equal(output, witness.output):
                        raise RuntimeError("offline witness did not reproduce")
                    return {"tested": checked, "better": True, "tail": list(order),
                            "pages": len(witness.pages), "pressure": score,
                            "saved_pages": len(incumbent["pages"]) - len(witness.pages)}
                next_beam.append((score, order, updated))
        beam = sorted(next_beam, key=lambda case: (case[0], case[1]))[:width]
    return {"tested": checked, "better": False}


def check_file(files, record):
    assert files.opens == record["pages"]
    assert files.directory_reads == 256 * len(files.opens)
    assert files.fallback == record["fallback_bytes"]


def indices_for(manifest, profile, max_rows):
    offsets = len(manifest["primary_offsets"])
    layer, group = map(int, profile.split("/"))
    first = (manifest["layers"].index(layer) * 2 + group) * offsets
    stride = len(manifest["layers"]) * 2 * offsets
    rows = [p * stride + first + i for p in range(len(manifest["prompts"])) for i in range(offsets)]
    return ",".join(map(str, rows[:max_rows]))


def setup_guard(q, keys, values, suffix_k, suffix_v, header, files, young_module):
    if young_module:
        return young_module.setup(q, keys, values, suffix_k, suffix_v, header, files)
    return stacked.setup(q, keys, values, suffix_k, suffix_v, header, files), None


def saved_young_indices(path, profile):
    with path.open() as source:
        rows = [json.loads(line) for line in source]
    if any(row["profile"] != profile for row in rows):
        raise ValueError("Young audit input must match the selected profile")
    selected = {row["i"] for row in rows
                if any(p.get("young_same_order", {}).get("saved_pages", 0) > 0
                       for p in row["policy"].values())}
    if not selected:
        raise ValueError("Young audit has no earlier issuances")
    return selected


def replay(args):
    manifest = (args.panel / "manifest.json").read_bytes()
    if sha256(manifest).hexdigest() != args.manifest:
        raise ValueError("wrong capture manifest")
    source = json.loads(manifest)
    regular, aperture, warm_last = ORIGINAL["layout"][args.profile]
    kb, vb = map(int, regular)
    coarse = 6
    warm = max(0, warm_last - aperture)
    size_per_page = (1664 if vb else 1408) + 512 * (kb + vb)
    warm_size = 1408 + 512 * coarse
    audit_rows = saved_young_indices(args.audit_young_saves, args.profile) if args.audit_young_saves else set()
    indices = ",".join(map(str, sorted(audit_rows))) if audit_rows else indices_for(source, args.profile, args.max_rows)
    selection = Namespace(captures=str(args.panel), manifest_sha256=args.manifest,
                          indices=indices, prices=args.prices or "", all_offsets=False)
    previous = None
    files = None
    active = args.profile == FREEZE["active_profile"]
    young_module = None
    if args.young or args.young_feedback or audit_rows:
        import young as young_module
    try:
        for row, q, k, v in R.inputs(selection):
            identity = row["id"][:3]
            workload = identity[0].split("-")[0]
            pages_raw = row["n"] // 32
            pages = pages_raw - aperture
            cut = pages * 32
            keys, values = (a[:cut].reshape(pages, 32, 128) for a in (k, v))
            suffix_k, suffix_v = k[cut:], v[cut:]
            data = forecast = alternate = rejected = None
            try:
                with np.errstate(invalid="raise", over="raise", divide="raise"):
                    if identity != previous:
                        if files is not None:
                            files.close()
                        files = FileWithProbe(R, keys, values, (pages - warm, kb, vb, coarse), True)
                        header = stacked.seal(keys, values, kb, vb, warm, coarse)
                        files.verify_proxy(keys, values, header)
                        previous = identity
                    data, alternate = setup_guard(q, keys, values, suffix_k, suffix_v,
                                                    header, files, young_module)
                    forecast = data[4]()
            except (ArithmeticError, ValueError, AssertionError) as exc:
                data = None
                rejected = repr(exc)
            tape = stacked.COEFFICIENT_BYTES
            common = (data[-1] if data is not None else
                      ((pages - warm) * size_per_page + warm * warm_size + 640 + 2048 +
                       512 * len(suffix_k) + 2 * stacked.align(tape * pages) +
                       16384 * ((pages + 31) // 32)))
            ref = None

            def complete():
                nonlocal ref
                exact = files.dense(suffix_k, suffix_v)
                if ref is None:
                    ref = stacked.dense_reference_bounds(q, *exact)
                return R.checked_dense(ref)

            if row["i"] in audit_rows or (args.audit and row["offset"] in (0, 36)):
                ref = stacked.dense_reference_bounds(q, k, v)

            raw_bytes = len(k) * 512
            prefill = (pages_raw - warm_last) * size_per_page + warm_last * warm_size + 640 + pages_raw * 16384
            seal = 16384 + 512 * (kb + vb) + (1664 if vb else 1408) + 256
            amortized = (prefill + 63) // 64 + (seal + 31) // 32
            plan = None
            if active and data is not None:
                try:
                    with np.errstate(invalid="raise", over="raise", divide="raise"):
                        plan = initial_plans(data, forecast)
                except (ArithmeticError, ValueError):
                    # A bad shortlist triggers the same directed dense completion.
                    plan = None
            alternate_data = (alternate.alternate(data) if args.young_feedback and
                              active and alternate is not None and data is not None else None)
            portfolio = FREEZE["portfolio_freeze"][f"{workload}/{args.profile}"]
            fallback = ORIGINAL["gate"][args.profile]
            results = {}
            names = ("portfolio", "same_prefix_fixed", "switch", "live") if active else ("portfolio", "shared_fixed")
            for name in names:
                files.reset()
                if name in ("portfolio", "shared_fixed"):
                    fixed_name = portfolio if name == "portfolio" else fallback
                    record, output = run_portfolio(data, forecast, fixed_name, complete, raw_bytes,
                                                   common, pages, warm, rejected)
                    record["method"] = fixed_name
                else:
                    record, output = run_matched(data, plan, name, complete, raw_bytes, common)
                check_file(files, record)
                record["charged"] += amortized
                if ref is not None:
                    upper = float(stacked.reference_error_bounds(output, ref)[1].max())
                    if upper > record["pressure"]:
                        raise RuntimeError(f"independent reference exceeded {name} guard")
                    record["reference_error"] = upper
                if alternate is not None and not record["fallback_bytes"]:
                    files.reset()
                    record["young_same_order"] = young_module.same_order(data, alternate, record, ref)
                    assert files.opens == record["pages"][:record["young_same_order"]["pages"]]
                if alternate_data is not None and name != "portfolio":
                    files.reset()
                    tightened, tighter_output = run_matched(alternate_data, plan, name, complete, raw_bytes, common)
                    check_file(files, tightened)
                    tightened["charged"] += amortized + (young_module.COMPACT_EXTRA if tightened["pages"] else 0)
                    if ref is not None:
                        upper = float(stacked.reference_error_bounds(tighter_output, ref)[1].max())
                        assert upper <= tightened["pressure"]
                        tightened["reference_error"] = upper
                    record["young_feedback"] = tightened
                if args.gain_ablation and name == "live":
                    files.reset()
                    frozen, _ = run_matched(data, plan, "frozen_gain", complete, raw_bytes, common)
                    check_file(files, frozen)
                    frozen["charged"] += amortized
                    mode = plan.packet_mode() if plan else "inactive"
                    frozen["packet_mode"] = mode
                    # A separate line retains 4 FP32 forecast operands in two-head mode.
                    frozen["retained_forecast_bytes"] = (
                        frozen["short_write"] + frozen["short_read"] if mode == "two_head" else 0)
                    if mode != "two_head":
                        assert (record["pages"], record["pressure"], record["charged"]) == (
                            frozen["pages"], frozen["pressure"], frozen["charged"])
                    record["gain_ablation"] = frozen
                results[name] = record
            search = None
            if active and plan is not None and args.diagnostic:
                files.reset()
                incumbent = min((results[n] for n in ("same_prefix_fixed", "switch", "live")),
                                key=lambda rec: (bool(rec["fallback_bytes"]), len(rec["pages"])))
                search = diagnostic(data, plan, files, incumbent)
            print(json.dumps(dict(row, profile=args.profile, aperture=aperture, exact_pages=pages,
                                  prefix=list(map(int, plan.prefix)) if plan else [],
                                  candidates=list(plan.candidates) if plan else [],
                                  diagnostic=search, policy=results),
                             allow_nan=False, separators=(",", ":")), flush=True)
    finally:
        if files is not None:
            files.close()


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--profile", choices=tuple(ORIGINAL["layout"]), default="0/0")
    parser.add_argument("--prices")
    parser.add_argument("--max-rows", type=int)
    parser.add_argument("--diagnostic", action="store_true")
    parser.add_argument("--gain-ablation", action="store_true",
                        help="run the same bounded cover on observed deficits and frozen gains")
    parser.add_argument("--young", action="store_true")
    parser.add_argument("--young-feedback", action="store_true",
                        help="repeat the matched active decisions with the tighter guard")
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--audit-young-saves", type=Path,
                        help="audit the earlier-issued rows from a prior same-profile replay")
    replay(parser.parse_args())


if __name__ == "__main__":
    main()
