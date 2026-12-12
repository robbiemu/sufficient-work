"""Exercise the paid pre-mark plan on repeated zero pages, with and without a tiny sink."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np


BANK_SHA256 = "faffe6d44870f29ae52a3e50f2e0f6afd1d80d7b5ae8911a44e8b3e4b855588f"
VISIBLE = 2**26 + 64
SEED = 97


def check_case(sink, wire, phase):
    from dyadic_index import Writer, layout, publish
    from inputs import decode
    from issue import K, LIMIT, Run, plan

    # Real short call. All eligible keys project to zero, including the
    # writer's duplicate of row 1 in the excluded sink slot.
    q = np.zeros((4, 128))
    q[:, 0] = 16
    keys = np.zeros((192, 128), dtype="<u2")
    keys[0, 0] = 0xc480 if sink else 0
    assert decode(keys)[0, 0] == sink
    values = np.zeros_like(keys)
    values[:, 0] = 1                # minimum positive BF16
    writer = Writer(len(keys), wire, (phase,))
    writer.append(keys, values)
    assert writer.disabled is None and writer.m == 128
    short = Run(writer, q, phase, seed=SEED)
    assert short.log["issued"] and short.retained.size == 65
    assert np.all(short.output[:, 0] == 2.**-133) and not short.output[:, 1:].any()
    assert np.all(short.rlo[:, 1:] == 1) and np.all(short.rhi[:, 1:] == 1)
    assert np.all(short.rlo[:, 0] == (0 if sink else 1))
    assert np.all(short.rhi[:, 0] == (2.**-1074 if sink else 1))

    # Rebuild two real pages at the target width. Only the first contains
    # the sink. Every subsequent page consists entirely of zero keys.
    n = VISIBLE
    m, width, page = layout(n)
    assert n > LIMIT and n - m == 64 and width == page == 512
    pages = np.zeros((2 * page, 128), dtype="<u2")
    pages[0] = keys[0]
    peak, rails, balls, _, nodes = publish(pages, 0, writer.base, writer.phases, width, page)
    assert peak == writer.max_k and np.all(rails == writer.rails[0])
    assert np.all(balls == writer.balls[0]) and np.all(nodes[phase] == writer.nodes[phase][0])
    assert np.all(short.b.lo == short.b.lo[0, 0]) and np.all(short.b.hi == short.b.hi[0, 0])

    # Only the planning step scales to the target length. The retained
    # weights remain those on the paid sink and 64 zero suffix keys.
    regions = m // width
    repeated = SimpleNamespace(
        access=SimpleNamespace(width=width),
        lo=np.broadcast_to(short.b.lo[0, 0], (4, regions)),
        hi=np.broadcast_to(short.b.hi[0, 0], (4, regions)))
    grid, divisors, info = plan(repeated, short.rlo, short.rhi, n)

    # Independent exact totals count the first node's sink only once.
    paid = F(64) + F(float(short.rlo[0, 0]))
    lower = paid + (m - 1) * F(float(repeated.lo[0, 0]))
    upper = F(64) + F(float(short.rhi[0, 0])) + (m - 1) * F(float(repeated.hi[0, 0]))
    start = max(paid, lower / 2)
    ratio = upper / lower
    assert ratio < F(11, 10) and start / K > F(float(repeated.hi[0, 0]))
    assert all(F(x) == start for x in info["start_fraction"])
    assert info["upper_over_lower"] == [float(ratio)] * 4
    assert info["all_light"] and info["narrow_retained"] == (sink == 0)
    assert divisors == (() if sink else (K,))
    assert grid == [[start / d for d in divisors]] * 4
    return dict(sink=sink, sink_weight_hex=[float(x[0, 0]).hex() for x in (short.rlo, short.rhi)],
                ratio_floor_1e4=int(10000 * ratio), all_light=info["all_light"],
                narrow_retained=info["narrow_retained"], divisors=list(divisors))


def main():
    if not __debug__:
        raise RuntimeError("use Python with assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("package", type=Path, help="the dyadic artifact directory")
    parser.add_argument("--check", action="store_true", help="compare with the adjacent boundary.json")
    args = parser.parse_args()
    sys.path.insert(0, str(args.package.resolve()))
    from calibrate import BANK, PHASES

    wire = BANK.read_bytes()
    assert sha256(wire).hexdigest() == BANK_SHA256
    phase = PHASES[-1]
    results = dict(bank_sha256=BANK_SHA256, short_visible=192, seed=SEED, phase=phase,
                   plan_visible=VISIBLE, cases=[check_case(sink, wire, phase) for sink in (0, -1024)])
    if args.check:
        assert results == json.loads(Path(__file__).with_suffix(".json").read_bytes())
    print(json.dumps(results, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
