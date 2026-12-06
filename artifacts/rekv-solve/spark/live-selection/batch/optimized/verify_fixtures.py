"""Check the frozen Python oracle and emit a synthetic single-shrink regression."""

from argparse import ArgumentParser
from pathlib import Path
from struct import pack, unpack
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / "directional/resident"))

import numpy as np
from batched import encode
from swap_replay import build_seed, decode_live, improve, proposal


def packet_heads(packet):
    words = unpack("<16Q", packet)
    header = sum(((word >> 11) & 31) << (5*j) for j, word in enumerate(words))
    return [(header >> 1) & 7, (header >> 4) & 7]


def snapshot(packet, pressure, mass, distance, scale):
    heads = packet_heads(packet)
    return pack("<11d", *pressure, *mass[heads], *distance[heads], scale)


def pack_order(ids):
    order = list(map(int, ids))
    return pack("<16I", *(order + [0xffffffff] * (16-len(order))))


def orders(ids, gain, need):
    full = proposal(ids, gain, need)
    active = need.astype(np.float32)
    if (active > 0).sum() <= 1:
        return full, full
    count = len(build_seed(gain, active))
    prefix = full[:count+2]
    return full, np.r_[prefix, ids[~np.isin(ids, prefix)]]


def verify_saved(path, shorter):
    data = path.read_bytes()
    cases, remainder = divmod(len(data), 344)
    if cases != 24 or remainder:
        raise ValueError(f"{path.name}: unexpected fixture length")
    for offset in range(0, len(data), 344):
        row = data[offset:offset+344]
        packet = row[:128]
        heads = packet_heads(packet)
        snap = unpack("<11d", row[128:216])
        mass, distance = np.ones(6), np.zeros(6)
        mass[heads], distance[heads] = snap[6:8], snap[8:10]
        ids, gain = decode_live(packet, mass, distance, snap[10])
        full, short = orders(ids, gain, np.array(snap[:6])-.05)
        want = short if shorter else full
        if pack_order(ids) != row[216:280] or pack_order(want) != row[280:]:
            raise ValueError(f"{path.name}: Python order differs on fixture {offset//344}")
    print(f"{path.name}: verified all {cases} orders")


def regression():
    # Six-head gain codes for the production shortlist encoder. After the
    # first accepted shrink the nine-page cover can be shrunk again.
    codes = np.array([
        [0,199,192,199,231,219,201,231,199,0,214,237,187,181,185,207],
        [180,0,0,220,233,179,0,213,0,0,0,216,212,178,222,198],
        [206,229,176,186,187,0,0,0,0,0,0,0,225,233,230,0],
        [196,0,231,227,0,199,228,207,199,238,215,193,0,229,180,235],
        [188,191,186,228,228,0,217,214,0,0,0,237,217,0,226,206],
        [220,235,223,215,0,219,213,179,0,218,0,0,181,0,0,229],
    ])
    need = np.array([.219536, .3132359, .1648649, .452345, .4118748, .170055])
    gains = np.where(codes != 0, np.exp2((codes-285)/16), 0.)
    ids = np.arange(16)
    packet = encode(ids, gains, gains, np.zeros_like(gains), need)
    mass, distance = np.ones(6), np.zeros(6)
    decoded_ids, gain = decode_live(packet, mass, distance, 1.)
    if not np.array_equal(ids, decoded_ids):
        raise AssertionError("regression encoder changed the candidate IDs")

    active = need.astype(np.float32)
    seed = build_seed(gain, active)
    scale = gain.max(axis=1)
    normalized, target = gain/scale[:, None], active/scale
    after_drop = normalized[:,seed].sum(1)[:,None] - normalized[:,seed]
    drop = (after_drop-target[:,None]).min(axis=0).argmax()
    smaller = improve(normalized, target, np.delete(seed, drop))
    if len(seed) != 9 or len(smaller) != 8 or np.any(normalized[:,smaller].sum(1) < target):
        raise AssertionError("regression no longer has a feasible second shrink")

    full, short = orders(ids, gain, need)
    if full.tolist() != [11,3,4,15,14,7,13,2,6,12,9,0,5,1,8,10]:
        raise AssertionError("the frozen Python regression order changed")
    common = packet + snapshot(packet, need+.05, mass, distance, 1.) + pack_order(ids)
    return common+pack_order(full), common+pack_order(short)


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--regression-dir", type=Path)
    args = cli.parse_args()
    verify_saved(HERE / "synthetic-swap-python.bin", shorter=False)
    verify_saved(HERE / "synthetic-two-tail-python.bin", shorter=True)
    full, short = regression()
    if args.regression_dir is not None:
        args.regression_dir.mkdir(parents=True, exist_ok=True)
        (args.regression_dir / "single-shrink-full.bin").write_bytes(full)
        (args.regression_dir / "single-shrink-two-tail.bin").write_bytes(short)
    print("Verified the nine-page cover and feasible second shrink")


if __name__ == "__main__":
    main()
