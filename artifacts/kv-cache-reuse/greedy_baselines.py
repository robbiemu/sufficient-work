"""Price deterministic value-code and exact-retention comparators on the same greedy calls."""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np

import kv_cert_intervals as ci
from replay_kv_coded_value_scan import pack, quantize, unpack
from replay_join import read_operands, sha, stats, write_gzip
from replay_paired_mass import Call, PackedIndex, describe, index_rows, li
from retained_rms import TOL
from refine_rms import candidate


LINE = 128
D = 128
CODE_BUDGET = 0.045


def align(x):
    return (x + LINE - 1) // LINE * LINE


def read_json_gzip(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def encode(values, tolerance):
    """Assign one four-, six-, eight-bit or verbatim record per value row."""
    out = values.copy()
    bits = np.full(len(values), 16, dtype=np.uint8)
    lo = ci.norm_bounds(values)[0]
    peak = np.abs(values).max(1)
    target = np.maximum(0, ci.down(ci.down(tolerance) * lo))
    for width in (4, 6, 8):
        ix = np.flatnonzero(bits == 16)
        code, scale = quantize(values[ix], peak[ix], width)
        assert np.array_equal(code, unpack(pack(code, width), width))
        restored = code.astype(np.float64) * scale.astype(np.float64)[:, None]
        valid = (ci.distance_upper(restored, values[ix]) <= target[ix]) | (peak[ix] == 0)
        bits[ix[valid]] = width
        out[ix[valid]] = restored[valid]
    return bits, out


def coded_bytes(bits):
    """Each 128-row record packs 2-bit tags and each encoded row's FP32 scale."""
    assert len(bits) % LINE == 0
    row_bytes = (D // 8) * bits.astype(np.int64) + 4 * (bits < 16)
    record_bytes = row_bytes.reshape(-1, LINE).sum(1) + LINE // 4
    return int(align(record_bytes).sum() + align(32 + 8 * (len(record_bytes) + 1)))


def certified_code_output(q, keys, coded, raw, tolerance):
    """Return the arithmetic certificate plus the row-relative coding bound.

    Raw inputs are used after the decision to check the observed error.
    """
    lo, hi = ci.scores(q, keys)
    shift = hi.max(1)[:, None]
    w, wh = ci.exp_bounds(ci.down(lo - shift), ci.up(hi - shift))
    z = w.sum(1)
    zl, _ = ci.positive_sum_bounds(w)
    _, zh = ci.positive_sum_bounds(wh)
    slo = ci.norm_bounds(coded)[0]
    vcap = ci.norm_bounds(coded)[1].max()
    if vcap == 0:
        return np.zeros(len(q)), np.zeros(len(q))
    qlo = ci.positive_sum_bounds(np.maximum(0., ci.down(w * np.maximum(0., ci.down(slo * slo)))))[0]
    scale_sq = np.maximum(0., ci.down(zl * qlo))
    root = np.maximum(0., ci.down(ci.down(np.sqrt(scale_sq))))
    root = np.where(ci.up(root * root) <= scale_sq, root, 0.)
    num = w @ coded
    output = num / z[:, None]
    eweight = ci.up(ci.positive_sum_bounds(np.maximum(0., ci.up(wh - w)))[1] * vcap)
    rr = ci.up(ci.up(ci._slack(4 * len(keys) + 2048) * ci.up(zh * vcap)) +
               ci.up(2.**-620 * max(1., vcap)))
    resid = ci.norm_bounds(np.maximum(np.abs(ci.down(num - ci.up(z[:, None] * output))),
                                      np.abs(ci.up(num - ci.down(z[:, None] * output)))))[1]
    error = ci.up(ci.up(ci.up(eweight + rr) + resid) +
                  ci.up(np.maximum(ci.up(z - zl), ci.up(zh - z)) * ci.norm_bounds(output)[1]))
    # RMS(coded) <= (1+eta) RMS(raw) by the row-relative construction.
    pressure = ci.up(ci.up(ci.up(1. + tolerance) * ci.up(error / root)) + tolerance)
    assert np.all(np.isfinite(pressure) & (pressure <= TOL))
    nominal = q @ keys.T / np.sqrt(q.shape[1])
    wref = np.exp(nominal - nominal.max(1, keepdims=True))
    d = wref.sum(1)
    target = (wref @ raw) / d[:, None]
    rms = np.sqrt((wref @ np.einsum("ij,ij->i", raw, raw)) / d)
    observed = np.divide(np.linalg.norm(output - target, axis=1), rms,
                         out=np.zeros_like(rms), where=rms > 0)
    assert np.all(observed <= pressure)
    return pressure, observed


def retained(q, keys, values, vlo, vhi, packed, stages, n, pool, seed, use_sample):
    call = Call(q, keys[pool:n], packed)
    if use_sample:
        initial, _ = call.sample_mask(seed, stages)
    else:
        initial = packed.raw
    opened, turns = call.ordinary(initial, 40)
    info = describe(call, opened, turns, initial)
    baseline = {"n": n, "pool": pool, "packed_bytes": packed.reader.exact_bytes + (n - pool) * 256,
                "arms": {"40": {"joint": info}}}
    return candidate(q, keys, values, vlo, vhi, packed, baseline, seed, stages["levels"])


def replay(args):
    manifest = json.loads(args.manifest.read_bytes())
    encoded = read_json_gzip(args.formats)
    assert encoded.get("manifest_sha256", encoded.get("sha256", {}).get("manifest")) == sha(args.manifest)
    fmt = {(r["prompt"], r["layer"], r["group"], r["pool"]): r["layouts"]["deflate"]
           for r in encoded["layouts"]}
    archive = read_json_gzip(args.stops)
    stages = index_rows(archive)
    results = []
    for pi, prompt in enumerate(manifest["prompts"]):
        if args.prompt and prompt["id"] not in args.prompt:
            continue
        for fn, digest in prompt["layer_file_sha256"].items():
            qraw, kraw, vraw = read_operands(args.captures, prompt, fn, digest)
            layer = int(Path(fn).stem.rsplit("_", 1)[1])
            for group in range(2):
                keys, values = li.decode(kraw[:, group]), li.decode(vraw[:, group])
                queries = li.decode(qraw[:, group * 6:group * 6 + 6])
                first = (prompt["query_positions"][0] + 1 - 64) // LINE * LINE
                code_bits, restoration = encode(values[:first], CODE_BUDGET)
                coded = np.concatenate((restoration, values[first:]))
                stored = coded_bytes(code_bits)
                packed_keys = fmt[prompt["id"], layer, group, first]["packed"]
                vlo, vhi = ci.norm_bounds(values)
                vhi = np.maximum.accumulate(vhi)
                indexes = {}
                for offset in args.offset or manifest["primary_offsets"]:
                    pos = prompt["query_positions"][offset]
                    n = pos + 1
                    pool = (n - 64) // LINE * LINE
                    q = queries[offset]
                    exact = packed_keys + 256 * (n - first)
                    pressure, observed = certified_code_output(q, keys[:n], coded[:n], values[:n], CODE_BUDGET)
                    row = dict(prompt=prompt["id"], workload=prompt["workload"], layer=layer, group=group,
                               position=pos, n=n, pool=pool, coded_pool=first, code_budget=CODE_BUDGET,
                               packed_exact_key=exact, value_code=stored + 256 * (n - first),
                               coded_total=exact + stored + 256 * (n - first),
                               code_error_bound=max(pressure), code_observed_error=max(observed),
                               code_widths={str(b): int((code_bits == b).sum()) for b in (4, 6, 8, 16)})
                    if args.retained:
                        stage = stages[prompt["id"], layer, group, pos]["methods"]["first_entry"]
                        assert not stage["fallback"]
                        if pool not in indexes:
                            indexes[pool] = PackedIndex(kraw[:pool, group])
                        index = indexes[pool]
                        seed = 1 - np.random.default_rng(np.random.SeedSequence([7, pi, layer, group, pos])).random(pool)
                        packed = fmt[prompt["id"], layer, group, pool]
                        pre = index.fixed + 256 * (n - pool)
                        deflate_pre = sum(packed[k] for k in ("fixed", "raw", "prefix")) + 256 * (n - pool)
                        for use_sample in (True, False):
                            receipt = retained(q, keys, values, vlo, vhi, index, stage, n, pool,
                                               seed, use_sample)
                            key_traffic = receipt["paid_key_bytes"] - pre + deflate_pre
                            rows_retained = receipt["retained_value_rows"]
                            extra = receipt["extra_sampled_value_rows"] if use_sample else 0
                            row["paired" if use_sample else "retention_only"] = dict(
                                rows_retained=rows_retained, extra_sampled_rows=extra,
                                key_bytes=key_traffic, total_bytes=key_traffic + 256 * (rows_retained + extra) + LINE,
                                fallback=receipt["exact_fallback"], max_bound=max(receipt["pressure"]),
                                max_observed_error=max(receipt["true_error"]))
                    results.append(row)
            print(prompt["id"], layer, flush=True)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("captures", "manifest", "formats", "stops", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--retained", action="store_true")
    parser.add_argument("--prompt", nargs="+")
    parser.add_argument("--offset", nargs="+", type=int)
    args = parser.parse_args()
    rows = replay(args)
    write_gzip(args.output, dict(source_sha256=sha(Path(__file__)), formats_sha256=sha(args.formats),
                                manifest_sha256=sha(args.manifest), stops_sha256=sha(args.stops), rows=rows))


if __name__ == "__main__":
    main()
