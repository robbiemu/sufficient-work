"""Check the saved synthetic swap orders against the Python FP32 proposals."""

from pathlib import Path
from struct import pack, unpack
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[3]/"directional/resident"))

import numpy as np
from swap_replay import decode_live, proposal


def main():
    data = (HERE/"synthetic-swap-python.bin").read_bytes()
    cases, remainder = divmod(len(data),344)
    if cases!=24 or remainder:
        raise ValueError("unexpected fixture length")
    for i in range(cases):
        row = data[i*344:(i+1)*344]
        packet = row[:128]
        words = unpack("<16Q",packet)
        header = sum(((word >> 11) & 31) << (5*j) for j,word in enumerate(words))
        heads = [(header >> 1) & 7,(header >> 4) & 7]
        snap = unpack("<11d",row[128:216])
        z, dist = np.ones(6),np.zeros(6)
        z[heads],dist[heads] = snap[6:8],snap[8:10]
        ids, gain = decode_live(packet,z,dist,snap[10])
        order = list(map(int,proposal(ids,gain,np.array(snap[:6])-.05)))
        raw = pack("<16I",*(order+[0xffffffff]*(16-len(order))))
        if raw != row[280:]:
            raise ValueError(f"Python order differs on synthetic fixture {i}")
    print("Verified all 24 synthetic FP32 orders")


if __name__=="__main__":
    main()
