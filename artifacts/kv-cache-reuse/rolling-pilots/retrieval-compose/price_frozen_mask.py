"""Price committed sample addresses against committed serialized V-tile extents."""

from base64 import b64decode
from collections import Counter
from hashlib import sha256
from pathlib import Path
import gzip
import json
import sys


def unpack_mask(blob, n):
    raw = b64decode(blob, validate=True)
    assert len(raw) == (n + 7) // 8
    return bytes((raw[i // 8] >> (i % 8)) & 1 for i in range(n))


def lines(start, length):
    return range(start // 128, (start + length + 127) // 128)


def main():
    repo = Path(sys.argv[1])
    base = repo / "artifacts/kv-cache-reuse"
    proj = base / "rolling-pilots/projection"
    projection = json.loads((proj / "projection-receipt.json").read_bytes())
    blob = (proj / "address-masks.json.gz").read_bytes()
    assert sha256(blob).hexdigest() == projection["address_masks_sha256"]
    masks = json.loads(gzip.decompress(blob))
    tape_file = base / "rolling-generalization/holdout/smollm3-pg19-65536-L17.json.gz"
    priced = json.loads(gzip.decompress(tape_file.read_bytes()))
    assert priced["capture_sha256"] == projection["raw_sha256"]
    group = next(w for w in priced["wire"] if w["group"] == 0)
    result = []
    for q in projection["queries"]:
        m, tail = q["pool"], q["tail"]
        bits = unpack_mask(masks[str(q["offset"])]["true_rows"], m)
        assert sha256(bits).hexdigest() == q["transcript"]["union_sha256"]
        counts = Counter(i // 128 for i in range(m) if bits[i])
        assert sum(counts.values()) == q["exact_rows"]
        prefix = {t: group["values"][t][1] for t in counts}
        cold_dir = set(lines(0, 32))
        cert = set()
        # Candidate model fetches a selected tile's 784-B certificate and
        # both 16-B offset records for its independently stored V streams.
        for t in counts:
            cold_dir.update(lines(32 + 16 * t, 32))
            cert.update(lines(t * 784, 784))
        raw_pool = 256 * sum(counts.values())
        low = sum(prefix.values())
        raw_v = raw_pool + 256 * tail
        assert raw_v == q["common_hit_and_tail_values_B"]
        joint_v = low + 256 * tail + 128 * (len(cold_dir) + len(cert))
        signed = q["paid_signed"]["total_K_B"]
        result.append(dict(offset=q["offset"], stop_levels=q["stops"],
                           sampled_rows=q["exact_rows"], touched_seals=len(counts), seals=m//128,
                           largest_seal_occupancy=max(counts.values()),
                           raw_sample_V_B=raw_pool, compressed_prefix_only_B=low,
                           plus_prefix_only_B=low-raw_pool, directory_B=128*len(cold_dir),
                           certificate_B=128*len(cert), full_candidate_V_floor_B=joint_v,
                           raw_sample_and_suffix_V_B=raw_v, signed_K_B=signed,
                           target_K_below_B=signed-(joint_v-raw_v),
                           seals_where_prefix_alone_beats_raw=sum(prefix[t]<256*counts[t] for t in counts),
                           free_aux_hybrid_max_V_saving_B=sum(max(0,256*counts[t]-prefix[t]) for t in counts),
                           largest_sampled_over_prefix_B=max(256*counts[t]-prefix[t] for t in counts)))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
