"""Acquire the previous minimum second loss, in integer units of 2^-532."""
from time import perf_counter_ns as now, time_ns
START = now()
STARTED_UNIX_NS = time_ns()

import argparse
from hashlib import sha256
import json
from pathlib import Path
import resource
import sys

from cohort import HERE, key
from decisions import loss_sketch
from service import Service


PIN_SHA256 = "512a37bdf064d85d1c168c526cd4968d9980d2677dee76342cc0a853ec90f9ce"
SOURCES = ("previous.py", "oracle.py", "cohort.py", "sources.py", "decisions.py", "service.py",
           "loss_sketch.py", "frontier.py", "night_guard.py", "one_cpu16.sh", "run.sh",
           "plan.md", "controls.md", "larger.md", "memory.md")


def archived_map(path, expected, shape):
    start = now()
    maximum = loss_sketch.fixed_bytes(*shape)
    with path.open("rb") as file:
        packet = file.read(maximum + 1)
    loaded = now()
    digest = sha256(packet).hexdigest()
    assert len(packet) <= maximum and digest == expected, path.name
    m, k, offsets, changes = loss_sketch.unpack(packet)
    assert (m, k) == shape and len(changes) == 2*(m//64)
    checked = now()
    delta = changes[1::2]
    floor = offsets[1] + sum(min(0, v) for v in delta)
    witness = sum((v < 0) << i for i, v in enumerate(delta))
    assert floor >= 0 and loss_sketch.evaluate(offsets, changes, witness)[1] == floor
    return dict(shape=shape, packet=digest, packet_bytes=len(packet),
                second_offset=offsets[1], second_delta=delta, floor=floor, witness=witness,
                read_ns=loaded-start, checks_ns=checked-loaded, reduce_ns=now()-checked)


def exact_map(engine, weight, inputs, cache, group, tick, big):
    start = now()
    svc = Service("cost_first", engine, weight, inputs, cache, group, tick, big)
    formed = now()
    assert len(svc.second) == svc.g
    options, witness = [], 0
    for i, (((left, u),), ((right, v),)) in enumerate(svc.second):
        assert type(left) is type(right) is int and min(left, right) >= 0 and u == v == 0
        options.append((left, right))
        witness |= (right < left) << i
    assert sum(pair[witness >> i & 1] for i, pair in enumerate(options)) == svc.ceiling
    call, = svc.calls
    assert (call["mode"], call["side"], call["mask"]) == ("exact", "second", None)
    assert all((piece["n"], piece["choices"]) == (32, 2) for piece in call["pieces"])
    return dict(floor=svc.ceiling, witness=witness, second=options, cache_miss=svc.miss,
                call=call, state=svc.state(), form_ns=formed-start, checks_ns=now()-formed)


def from_packets(layout, pos, pins, tick):
    maps = {}
    for name, (_, _, m, k) in layout.items():
        tick()
        start = now()
        path = Path(f"inputs/sketches/projection-{pos:03d}.q4")
        row = archived_map(path, pins[pos], (m, k))
        row.update(pos=pos, elapsed_ns=now()-start,
                   peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        maps[name] = row
        pos += 1
    return dict(maps=maps, input_ns=0, x_cache={},
                packet_bytes=sum(row["packet_bytes"] for row in maps.values()))


def from_capture(layer, census, pos, engine, tick):
    xs, read_ns = census.inputs(layer)
    maps, cache = {}, {}
    for name, (_, group, m, k) in census.layout.items():
        tick()
        start = now()
        weight, load = census.weight(layer, name)
        row = exact_map(engine, weight, xs[group], cache, group, tick, census.model == "qwen7")
        del weight
        row.update(pos=pos, shape=(m, k), load=load, elapsed_ns=now()-start,
                   peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        maps[name] = row
        pos += 1
    assert set(xs) == set(cache)
    banks = {group: dict(sha256=census.meta["banks"][key(layer, group)],
                         bf16_bytes=x.size*2) for group, x in xs.items()}
    return dict(maps=maps, input_ns=read_ns, banks=banks,
                x_cache={group: x.nbytes for group, x in cache.items()})


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")

    from night_guard import poll
    poll(force=True)
    from oracle import hashes, layers, read, write
    from sources import MODELS, Census, info

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=MODELS)
    parser.add_argument("phase", choices=("dev", "hold"))
    parser.add_argument("route", choices=("compact", "repair"))
    args = parser.parse_args()
    assert sys.byteorder == "little" and resource.getrlimit(resource.RLIMIT_AS)[0] == 16 << 30

    depth, _, layout = MODELS[args.model]
    source = dict(previous=hashes(SOURCES), python=sys.version)
    identity = dict(model=args.model, cohort="prior", route=args.route, source=source)
    if args.model == "qwen":
        raw = (HERE/"qwen-pins.json").read_bytes()
        source["qwen_pins"] = sha256(raw).hexdigest()
        assert source["qwen_pins"] == PIN_SHA256
        pins = json.loads(raw)["sketches"]
        assert len(pins) == depth*len(layout)
        identity.update(acquisition="signed_packets", capture=None)
    else:
        from int_products import Kernels
        from products import Engine
        from study import validate

        source.update(validate())
        engine = Engine("bins/products.so", Kernels(), args.route)
        census = Census(args.model, "prior", poll)
        identity.update(acquisition="exact_second", capture=census.record, checkpoint=census.files)

    target = Path(f"receipts/previous-{args.model}")
    target.mkdir(exist_ok=True)
    startup = now()-START
    for layer in layers(args.model, args.phase):
        path = target/f"layer-{layer:02}.json.gz"
        if path.exists():
            old, _ = read(path)
            assert old["layer"] == layer and all(old[k] == v for k, v in identity.items())
            assert set(old["maps"]) == set(layout)
            continue

        start, poll_ns = now(), 0

        def tick(force=False):
            nonlocal poll_ns
            t = now()
            poll(force=force)
            poll_ns += now()-t

        tick(force=True)
        pos = info(args.model, layer)[0]
        if args.model == "qwen":
            result = from_packets(layout, pos, pins, tick)
        else:
            result = from_capture(layer, census, pos, engine, tick)
        tick(force=True)
        result.update(identity, layer=layer, startup_ns=startup, started_unix_ns=STARTED_UNIX_NS,
                      common_poll_ns=poll_ns,
                      total_ns=now()-start, peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        before_write = now()
        write(path, result)
        receipt_ns = now()-before_write
        print("previous", args.model, layer, len(result["maps"]), result["total_ns"],
              result["peak_kib"], receipt_ns, path.stat().st_size, now()-START, flush=True)


if __name__ == "__main__":
    main()
