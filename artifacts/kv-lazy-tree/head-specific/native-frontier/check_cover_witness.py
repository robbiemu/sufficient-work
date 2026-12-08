"""Certify selected score-cover separations directly from BF16 words."""

from argparse import ArgumentParser
import itertools
import json
from pathlib import Path

import numpy as np


def bf16_integer(word):
    """Return the integer coefficient at scale 2**(-133)."""
    bits = int(word)
    exponent, fraction = (bits >> 7) & 255, bits & 127
    if exponent == 255:
        raise ValueError("finite BF16 words required")
    value = fraction if exponent == 0 else (128 + fraction) << (exponent - 1)
    return -value if bits >> 15 else value


def value(words):
    return (words.astype("<u4") << 16).view("<f4").astype(float)


def check(captures, receipt, layer, prompt, head):
    data = json.loads(receipt.read_bytes())
    row, = [r for r in data["rows"] if (r["prompt"], r["layer"], r["head"]) == (prompt,layer,head)]
    with np.load(captures / prompt / f"layer_{layer:02d}.npz") as tape:
        q = tape["q"][:row["q_count"],head]
        pool = ((int(tape["query_positions"][0])+1-64)//128)*128
        sample = np.linspace(0,pool-1,data["key_witness_positions"],dtype=int)
        k = tape["k"][sample,head//6]
    approximate = value(q) @ value(k).T
    queries = [[bf16_integer(x) for x in words] for words in q]
    keys = [[bf16_integer(x) for x in words] for words in k]
    # 7/5 > 2 log 2. A rational lower bound on exp(7/5) from the
    # degree-five Taylor polynomial is greater than four.
    # Every accepted supporting pair then separates two queries by > 2 log 2.
    tests = 0
    for first, second in itertools.combinations(row["packing_indices"],2):
        difference = approximate[first] - approximate[second]
        lo, hi = keys[int(difference.argmin())], keys[int(difference.argmax())]
        width = sum((x-y)*(p-q) for x,y,p,q in zip(queries[first],queries[second],hi,lo))
        assert width > 0 and (5*width)**2 > (7*(1<<266))**2 * k.shape[-1], (first,second)
        tests += 1
    print(prompt, layer, head, len(row["packing_indices"]), tests)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("captures",type=Path)
    parser.add_argument("receipt",type=Path)
    parser.add_argument("layer",type=int)
    parser.add_argument("prompt")
    parser.add_argument("head",type=int)
    args=parser.parse_args()
    check(args.captures,args.receipt,args.layer,args.prompt,args.head)


if __name__ == "__main__":
    main()
