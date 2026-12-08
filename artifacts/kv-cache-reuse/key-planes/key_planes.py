#!/usr/bin/env python3
"""Development replay of paid selective low-BF16 planes for exact layer-zero value classes."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import struct
import sys

import numpy as np


def load_modules(repo):
    sys.path[:0] = [str(repo / name) for name in (
        "artifacts/kv-cache-reuse/prototype-regions",
        "artifacts/kv-cache-reuse/layer0",
        "scripts",
    )]
    global rg, ci, packed, sparse, physical
    import replay as rg
    import kv_cert_intervals as ci
    import packed
    import sparse_values as sparse
    import physical
    from replay_kv_decoder_certificates import rounded_residual
    rg.ci = ci
    rg.physical = physical
    rg.rounded_residual = rounded_residual


def wire_bytes(packet):
    return packet.directory + packet.payload


def pack_columns(words, width):
    indices = np.arange(width, dtype="u1")
    return np.packbits(
        ((words[:, :, None] >> indices) & 1).reshape(len(words), words.shape[1] * width),
        axis=1, bitorder="little",
    )


def unpack_columns(bits, width, columns):
    indices = np.arange(width, dtype="u1")
    planes = np.unpackbits(bits, axis=1, bitorder="little")[:, :columns*width]
    return np.sum(planes.reshape(len(bits), columns, width) << indices, axis=2, dtype="<u2")


class SplitKeys:
    """One aligned coarse scan and independent cache-line groups of exact low bits."""

    def __init__(self, words, drop, ranked_planes, protect):
        self.classes = len(words)
        self.drop = drop
        self.protect = protect
        protect_planes = np.zeros(64, dtype=bool)
        protect_planes[ranked_planes[:protect]] = True
        self.known = np.tile(protect_planes, 2)
        self.omitted = ~self.known
        mask = (1 << drop) - 1
        self.mask = np.where(self.omitted, mask, 0).astype("<u2")
        coarse = words & (0xffff ^ self.mask)
        high = packed.Packed((words >> 8).astype("u1"))
        low = ((coarse & 255) >> (self.omitted * drop)).astype("u1")
        # The variable-width low byte stream is separated by the paid 64-bit
        # protected plane mask. The exact protected bytes are still part of
        # the mandatory scan even when none of the refinement lines are read.
        low_dense = np.concatenate((pack_columns(low[:, self.omitted], 8 - drop),
                                    low[:, self.known]), axis=1).tobytes()
        low_aligned = low_dense.ljust(rg.align(len(low_dense)), b"\0")
        low_packed = packed.Packed(low)
        coarse_u16 = packed.Packed(coarse)
        choices = [
            (coarse_u16.bill(), 0, (coarse_u16,)),
            (high.bill() + len(low_aligned), 1, (high, low_aligned)),
            (high.bill() + low_packed.bill(), 2, (high, low_packed)),
        ]
        self.coarse_bytes, self.mode, self.streams = min(choices)
        self.record_bytes = len(np.flatnonzero(self.omitted)) * drop // 8
        assert len(np.flatnonzero(self.omitted)) * drop % 8 == 0
        # Use one line per independent page unless the equal-width records
        # can fill a few lines exactly with >= 1 record per line on average.
        # A fixed 128-byte line keeps the outlier layouts selectively readable.
        self.page_bytes = math.lcm(128, self.record_bytes) if not protect else 128
        self.page_classes = self.page_bytes // self.record_bytes
        self.pages = (self.classes + self.page_classes - 1) // self.page_classes
        records = pack_columns(words[:, self.omitted] & mask, drop)
        chunks = []
        for start in range(0, self.classes, self.page_classes):
            payload = records[start:start + self.page_classes].tobytes()
            chunks.append(payload.ljust(rg.align(len(payload)), b"\0"))
        self.residual = b"".join(chunks)
        mask_word = int.from_bytes(np.packbits(protect_planes, bitorder="little").tobytes(), "little")
        self.stage_header = struct.pack("<BBHIIIIQ", self.mode, drop, self.record_bytes,
            self.classes, self.coarse_bytes, len(self.residual), self.page_bytes, mask_word)
        self.coarse_digest = hashlib.sha256(self.stage_header + b"".join(
            item if isinstance(item, bytes) else wire_bytes(item) for item in self.streams
        )).hexdigest()
        decoded = self.decode_coarse()
        assert np.array_equal(decoded, coarse)
        for page in range(self.pages):
            indices, exact = self.open_page(decoded, page)
            assert np.array_equal(exact, words[indices])

    def decode_coarse(self):
        mode, drop, record_bytes, count, _, _, _, mask_word = struct.unpack("<BBHIIIIQ", self.stage_header)
        known_planes = np.unpackbits(np.frombuffer(mask_word.to_bytes(8, "little"), dtype="u1"), bitorder="little")
        known = np.tile(known_planes.astype(bool), 2)
        omitted = ~known
        unseen = int(omitted.sum())
        assert record_bytes * 8 == unseen * drop
        if mode == 0:
            return self.streams[0].decode()
        high, low = self.streams
        if mode == 1:
            dense_low = (128 * 8 - unseen * drop) // 8
            kept = unseen * (8 - drop) // 8
            low_words = np.frombuffer(low, dtype="u1", count=count * dense_low).reshape(count, dense_low)
            small = np.empty((count, 128), dtype="<u2")
            small[:, omitted] = unpack_columns(low_words[:, :kept], 8 - drop, unseen)
            small[:, known] = low_words[:, kept:]
        else:
            small = low.decode().astype("<u2")
        return (high.decode().astype("<u2") << 8) | (small << (omitted * drop)).astype("<u2")

    def page_price(self, page):
        start = int(page) * self.page_bytes
        return min(self.page_bytes, len(self.residual) - start)

    def open_page(self, coarse, page):
        index = np.arange(page * self.page_classes,
                          min(self.classes, (page + 1) * self.page_classes))
        byte_start = page * self.page_bytes
        wire = self.residual[byte_start:byte_start + self.page_price(page)]
        residual = np.frombuffer(wire, dtype="u1", count=len(index) * self.record_bytes)
        low = unpack_columns(residual.reshape(len(index), self.record_bytes), self.drop, int(self.omitted.sum()))
        restored = coarse[index].copy()
        restored[:, self.omitted] |= low
        return index, restored


class Positions:
    """Class routing from the same chronological ID stream already bought by the control."""

    def __init__(self, ids):
        self.ids = ids
        self.order = np.argsort(ids, kind="stable")
        self.cut = np.r_[0, 1 + np.flatnonzero(np.diff(ids[self.order]) != 0), len(ids)]
        assert np.array_equal(ids[self.order[self.cut[:-1]]], np.arange(len(self.cut) - 1))
        exponents = np.arange(0, 128, 2, dtype=np.float32) / 128
        inv_freq = np.float32(1.0) / np.float32(physical.THETA) ** exponents
        phase = np.arange(len(ids), dtype=np.float32)[:, None] * inv_freq
        self.cos = physical.unpack(physical.round_bf16(np.cos(phase)))
        self.sin = physical.unpack(physical.round_bf16(np.sin(phase)))

    def rows(self, classes):
        return np.concatenate([self.order[self.cut[i]:self.cut[i+1]] for i in classes])

    def bounds(self, coarse, mask):
        first = physical.unpack(coarse)[self.ids]
        last = physical.unpack(coarse | mask)[self.ids]
        low0, low1 = np.split(np.minimum(first, last), 2, axis=-1)
        high0, high1 = np.split(np.maximum(first, last), 2, axis=-1)

        def product_interval(low, high, factor):
            # The same Float32 multiply and BF16 rounding as physical.rotate.
            before = np.where(factor >= 0, low, high) * factor
            after = np.where(factor >= 0, high, low) * factor
            return (physical.unpack(physical.round_bf16(before)),
                    physical.unpack(physical.round_bf16(after)))

        def rounded_sum(x, y):
            return physical.unpack(physical.round_bf16(x + y))

        ac = product_interval(low0, high0, self.cos)
        ns = product_interval(low1, high1, -self.sin)
        bc = product_interval(low1, high1, self.cos)
        a_sin = product_interval(low0, high0, self.sin)
        left = np.concatenate((rounded_sum(ac[0], ns[0]), rounded_sum(bc[0], a_sin[0])), axis=1)
        right = np.concatenate((rounded_sum(ac[1], ns[1]), rounded_sum(bc[1], a_sin[1])), axis=1)
        assert np.isfinite(left).all() and np.isfinite(right).all()
        return left.astype("f8"), right.astype("f8")

    def weights(self, q, box, shift):
        lower, upper = ci.box_scores(q, *box)
        return ci.exp_bounds(ci.down(lower[0] - shift[:, None]), ci.up(upper[1] - shift[:, None]))

    def refine(self, q, shift, classes, reconstructed):
        pos = self.rows(classes)
        local_ids = np.repeat(np.arange(len(classes)), np.diff(self.cut)[classes])
        pre = reconstructed[local_ids, None, :]
        keys = rg.decode(physical.rotate(pre, pos)[:, 0])
        low, high = rg.score_weights(q, keys, shift)
        # The selected classes are consecutive and the gathered rows are already
        # sorted by those IDs, with positions in monotonically increasing order.
        return sparse.mass_per_class(low, high, local_ids)


def key_pressure(qtail, ztail, lo, hi, energy, weight):
    zl = np.maximum(0., ci.down(ztail + rg.pl(lo)))
    ql = np.maximum(0., ci.down(qtail + rg.pl(rg.lower_product(lo, energy))))
    half_width = rg.multiply(ci.up(hi - lo), .5)
    with np.errstate(over="ignore"):
        span = rg.multiply(half_width, weight)
        return ci.up(rg.ps(span) / rg.lower_scale(zl, ql))


def refine_frontier(layout, coarse, pos, q, shift, lo, hi, tw, tvn, norms, budgets, batch):
    """Yield a nested set of actual low-bit page reads, with the same prefix as independent runs."""
    lo, hi = lo.copy(), hi.copy()
    energy = rg.lower_product(norms[0], norms[0])
    actual_tail_energy = rg.lower_product(tvn[0], tvn[0])
    ztail = rg.pl(tw[0])
    qtail = rg.pl(rg.lower_product(tw[0], actual_tail_energy))
    vcap = max(float(norms[1].max()), float(tvn[1].max()))
    weight = rg.add(norms[1], vcap)
    with np.errstate(over="ignore"):
        risks = rg.multiply(ci.up(hi - lo), weight)
    pad = -len(norms[0]) % layout.page_classes
    risks = np.pad(risks, ((0, 0), (0, pad))).reshape(6, layout.pages, layout.page_classes)
    with np.errstate(over="ignore"):
        risk_by_page = np.max(risks.sum(axis=2) / ztail[:, None], axis=0)
    order = np.argsort(-risk_by_page, kind="stable")
    opened_count = residual_bytes = 0
    pressure = key_pressure(qtail, ztail, lo, hi, energy, weight)
    initial_pressure = pressure.copy()
    for budget in sorted(budgets, reverse=True):
        while np.max(pressure) > budget and opened_count < layout.pages:
            selected = np.sort(order[opened_count:opened_count+batch])
            decoded = [layout.open_page(coarse, page) for page in selected]
            classes = np.concatenate([indices for indices, _ in decoded])
            reconstructed = np.concatenate([rows for _, rows in decoded])
            lo[:, classes], hi[:, classes] = pos.refine(q, shift, classes, reconstructed)
            residual_bytes += sum(layout.page_price(page) for page in selected)
            opened_count = min(opened_count + batch, layout.pages)
            pressure = key_pressure(qtail, ztail, lo, hi, energy, weight)
        yield budget, lo, hi, residual_bytes, order[:opened_count], pressure, initial_pressure


def audit_value(q, tw, tv, lo, hi, norms, words, vp, truth, rms):
    y, detail = sparse.output(q, tw, tv, lo, hi, norms, words, vp, False)
    observed = np.linalg.norm(y - truth, axis=1) / rms
    assert np.all(observed <= np.asarray(detail["bound"]) + 1e-13)
    detail["observed"] = observed.tolist()
    detail["output_sha256"] = rg.digest(y.astype("<f8"))
    return detail


def replay_group(g, args, m, ids_wire, bank, tail, qw, kw, vw, offsets, row, published):
    words = bank[:, 0, g]
    vwords = bank[:, 1, g]
    norm_wire = np.asarray(ci.norm_bounds(rg.decode(vwords)), dtype="<f8").tobytes()
    norms = np.frombuffer(norm_wire, dtype="<f8").reshape(2, -1)
    norms_bytes = 2 * rg.align(8 * len(words))
    vk = packed.Packed(vwords)
    kk = packed.Packed(words)
    pre_planes = rg.decode(words).reshape(len(words), 2, 64)
    magnitude = np.max(np.linalg.norm(pre_planes, axis=1), axis=0)
    ranked = np.argsort(-magnitude, kind="stable")
    formats = args.layout or [(drop, protect) for drop in args.drop for protect in args.protect]
    control_formats = list(dict.fromkeys(formats + args.control_layout))
    all_layouts = {(drop, protect): SplitKeys(words, drop, ranked, protect)
                   for drop, protect in control_formats}
    layouts = {f"drop{drop}-keep{protect}": all_layouts[drop, protect] for drop, protect in formats}
    complete_keys = min(kk.bill(), *(layout.coarse_bytes + len(layout.residual)
                                    for layout in all_layouts.values()))
    if complete_keys == kk.bill():
        control_words = kk.decode()
    else:
        control = next(layout for layout in all_layouts.values()
                       if layout.coarse_bytes + len(layout.residual) == complete_keys)
        coded = control.decode_coarse()
        control_words = np.concatenate([control.open_page(coded, page)[1] for page in range(control.pages)])
    assert np.array_equal(control_words, words)
    pos = Positions(ids_wire.decode()[:, 0])
    full_key = rg.decode(physical.rotate(control_words[pos.ids, None, :], np.arange(m))[:, 0])
    assert np.array_equal(full_key, rg.decode(kw[:m, g]))
    native_k = rg.decode(kw[:, g])
    native_v = rg.decode(vw[:, g])
    offsets_inputs = {}
    output = {}
    exported = {}
    for off in offsets:
        n = row["query_positions"][off] + 1
        q = rg.decode(qw[off, g*6:(g+1)*6])
        tk = rg.decode(tail[:n-m, 0, g])
        tv = rg.decode(tail[:n-m, 1, g])
        tl, th = ci.scores(q, tk)
        shift = th.max(1)
        tw = ci.exp_bounds(ci.down(tl - shift[:, None]), ci.up(th - shift[:, None]))
        tail_norm = ci.norm_bounds(tv)
        exact_pos_mass = rg.score_weights(q, full_key, shift)
        exact_mass = sparse.mass_per_class(*exact_pos_mass, pos.ids)
        truth, rms, _ = rg.truth(q, native_k[:n], native_v[:n])
        full = audit_value(q, tw, tv, *exact_mass, norms, vwords, vk, truth, rms)
        old = published[off]["methods"]["full"]["groups"][g]
        for field in ("output_sha256", "value_mask", "value_policy", "read_value_bytes", "bound"):
            assert full[field] == old[field], (row["id"], g, off, field)
        assert old["components"]["keys"] == kk.bill()
        fixed = dict(header=128, ids=ids_wire.bill(), value_norms=norms_bytes, exact_tail=512 * (n-m))
        full.update(components=dict(fixed, keys=complete_keys, values=full["read_value_bytes"]),
                    published_key_bytes=kk.bill())
        output[off] = {"full": full}
        if args.mass_out:
            exported[f"full/{off}/lower"] = exact_mass[0]
            exported[f"full/{off}/upper"] = exact_mass[1]
        offsets_inputs[off] = q, shift, tw, tv, tail_norm, truth, rms, exact_pos_mass, fixed

    for name, layout in layouts.items():
        coarse = layout.decode_coarse()
        box = pos.bounds(coarse, layout.mask)
        assert np.all(box[0] <= full_key) and np.all(full_key <= box[1])
        for off, data in offsets_inputs.items():
            q, shift, tw, tv, tail_norm, truth, rms, exact_pos_mass, fixed = data
            lo, hi = pos.weights(q, box, shift)
            assert np.all(lo <= exact_pos_mass[1]) and np.all(exact_pos_mass[0] <= hi)
            with np.errstate(over="ignore"):
                lo, hi = sparse.mass_per_class(lo, hi, pos.ids)
            for budget, l0, u0, bits, pages, pressure, initial in refine_frontier(
                layout, coarse, pos, q, shift, lo, hi, tw, tail_norm, norms, args.budgets, args.batch
            ):
                method = f"{name}-budget{budget:g}"
                detail = audit_value(q, tw, tv, l0, u0, norms, vwords, vk, truth, rms)
                if args.mass_out and method in args.export_method:
                    exported[f"{method}/{off}/lower"] = l0.copy()
                    exported[f"{method}/{off}/upper"] = u0.copy()
                opened_classes = min(len(words), len(pages) * layout.page_classes)
                if len(words) % layout.page_classes and layout.pages-1 in pages:
                    opened_classes = (len(pages)-1) * layout.page_classes + len(words) % layout.page_classes
                detail.update(components=dict(fixed, coarse_keys=layout.coarse_bytes, residual_keys=bits,
                                              values=detail["read_value_bytes"]),
                    opened_pages=len(pages), all_pages=layout.pages, unopened_classes=len(words)-opened_classes,
                    unopened_repeating_classes=int(np.count_nonzero((np.diff(pos.cut)>1)
                        & ~np.isin(np.arange(len(words)) // layout.page_classes, pages))),
                    oracle_headroom_before_low_bit_reads=complete_keys-layout.coarse_bytes,
                    oracle_headroom_at_this_key_price=complete_keys-layout.coarse_bytes-bits,
                    paid_residual_page_digest=rg.digest(np.sort(pages).astype("<u4")),
                    opened_page_mask=rg.mask_hex(np.isin(np.arange(layout.pages), pages)),
                    initial_key_pressure=[float(x) if np.isfinite(x) else None for x in initial],
                    final_key_pressure=pressure.tolist())
                output[off][method] = detail
    if args.mass_out:
        args.mass_out.mkdir(exist_ok=True, parents=True)
        np.savez_compressed(args.mass_out / f"{row['id']}-g{g}.npz", **exported)
    fields = dict(published_keys=kk.bill(), full_comparator_keys=complete_keys, classes=len(words),
        control_layout_keys={f"drop{d}-keep{p}": ly.coarse_bytes + len(ly.residual)
                             for (d,p), ly in all_layouts.items()},
        norms_bytes=norms_bytes, norms_sha256=hashlib.sha256(norm_wire).hexdigest(),
        value_bank_bytes=vk.bill(), staged={
        name: dict(coarse_bytes=ly.coarse_bytes, complete_residual_bytes=len(ly.residual),
                     protected_planes=[int(x) for x in np.flatnonzero(ly.known[:64])],
                     mode=ly.mode, page_bytes=ly.page_bytes, page_classes=ly.page_classes,
                     coarse_sha256=ly.coarse_digest, residual_sha256=hashlib.sha256(ly.residual).hexdigest())
        for name, ly in layouts.items()})
    return output, fields


def run(args):
    load_modules(args.repo)
    manifest = args.repo / "artifacts/kv-cache-reuse/greedy-manifest.json"
    published_path = args.repo / "artifacts/kv-cache-reuse/prototype-regions/sparse-values.json.gz"
    published = json.loads(gzip.decompress(published_path.read_bytes()))
    assert published["manifest_sha256"] == rg.sha(manifest)
    rows = json.loads(manifest.read_bytes())
    all_offsets = args.offset or rows["primary_offsets"]
    report = dict(source_sha256=rg.sha(__file__), manifest_sha256=rg.sha(manifest),
                  published_sparse_development_sha256=rg.sha(published_path),
                  deps={Path(module.__file__).name:rg.sha(module.__file__)
                        for module in (rg, sparse, physical, packed, ci)}, drop=args.drop,
                  python=sys.version.split()[0], numpy=np.__version__, zlib=packed.zlib.ZLIB_RUNTIME_VERSION,
                  protect=args.protect, layout=args.layout, control_layout=args.control_layout,
                  budgets=args.budgets, batch_pages=args.batch, offsets=all_offsets, histories=[])
    for row in rows["prompts"]:
        if args.prompt and row["id"] not in args.prompt:
            continue
        m, ids, bank, tail, qw, kw, vw, hashes = rg.load_inputs(args.repo, row, args.captures, args.stores)
        idp = packed.Packed(ids[:, None])
        pub = next(p for p in published["histories"] if p["id"] == row["id"])
        assert pub["store_sha256"] == hashes
        pub_calls = {c["offset"]: c for c in pub["calls"]}
        cover = (args, m, idp, bank, tail, qw, kw, vw, all_offsets, row, pub_calls)
        left, lk = replay_group(0, *cover)
        print(row["id"], 0, flush=True)
        right, rk = replay_group(1, *cover)
        print(row["id"], 1, flush=True)
        results = []
        for off in all_offsets:
            n = row["query_positions"][off]+1
            methods = {}
            for name in left[off]:
                arms = [left[off][name], right[off][name]]
                bill = sum(sum(arm["components"].values()) for arm in arms) - 128 - idp.bill()
                value_bytes = sum(arm["read_value_bytes"] for arm in arms)
                key_bytes = sum(arm["components"].get("keys",
                    arm["components"].get("coarse_keys", 0) + arm["components"].get("residual_keys", 0))
                    for arm in arms)
                methods[name] = dict(layer_bytes=bill, key_bytes=key_bytes, value_bytes=value_bytes, groups=arms)
            results.append(dict(offset=off, n=n, dense_bytes=n*1024,
                published_full_bytes=pub_calls[off]["methods"]["full"]["layer_bytes"], methods=methods))
        report["histories"].append(dict(id=row["id"], workload=row["workload"], pool=m,
            store_sha256=hashes, operand_sha256=row["operand_sha256_le_u16"]["0"],
            id_stream_bytes=idp.bill(), keys_by_group=[lk,rk], calls=results))
        rg.write(args.output, report)


def format_pair(value):
    try:
        drop, protect = map(int, value.split(":"))
    except ValueError as exc:
        raise argparse.ArgumentTypeError("expected mantissa bits:protected planes") from exc
    if not 1 <= drop <= 7 or not 0 <= protect <= 60 or protect % 4:
        raise argparse.ArgumentTypeError("drop 1 to 7 bits and protect a multiple of 4 (0 through 60)")
    return drop, protect


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "captures", "stores", "output"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--drop", nargs="+", type=int, default=[1, 2, 3, 4], choices=range(1,5))
    parser.add_argument("--protect", nargs="+", type=int, default=[0], choices=range(0, 61, 4))
    parser.add_argument("--layout", nargs="+", type=format_pair)
    parser.add_argument("--control-layout", nargs="+", type=format_pair, default=[])
    parser.add_argument("--budgets", nargs="+", type=float, default=[.005, .015, .03])
    parser.add_argument("--batch", type=int, default=8)
    parser.add_argument("--prompt", nargs="+")
    parser.add_argument("--offset", nargs="+", type=int)
    parser.add_argument("--mass-out", type=Path)
    parser.add_argument("--export-method", nargs="+", default=[])
    args = parser.parse_args()
    assert 1 <= args.batch and all(0 < value < .048 for value in args.budgets)
    run(args)
