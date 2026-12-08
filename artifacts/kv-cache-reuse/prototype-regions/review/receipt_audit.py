"""Reconstruct the frozen regional byte bills, read sets and native mass checks independently."""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import struct
import sys
import zlib

import numpy as np


def sha(data):
    return hashlib.sha256(data).hexdigest()


def align(n):
    return 128 * ((n + 127) // 128)


def pad(data):
    return data + bytes(align(len(data)) - len(data))


def pack(rows):
    """Implement the published 512-row codec independently from packed.py."""
    offsets = [0]
    pages = []
    for at in range(0, len(rows), 512):
        page = rows[at:at + 512]
        raw = page.tobytes()
        if page.itemsize == 1:
            planes = (page.T // 16).astype('u1').tobytes() + (page.T % 16).astype('u1').tobytes()
        else:
            planes = (page.T % 256).astype('u1').tobytes() + (page.T // 256).astype('u1').tobytes()
        variants = [raw] + [zlib.compress(t, 6) for t in (raw, page.T.tobytes(), planes)]
        # The page with fewest bytes also has least aligned length.
        mode = min(range(4), key=lambda i: (len(variants[i]), i))
        block = pad(bytes([mode]) + variants[mode])
        pages.append(block)
        offsets.append(offsets[-1] + len(block) // 128)
    directory = pad(b''.join(struct.pack('<Q', v) for v in offsets))
    wire = directory + b''.join(pages)
    return len(wire), sha(wire)


def bf16(bits):
    return (bits.astype(np.uint32) << 16).view(np.float32).astype(np.float64)


def groups_by_class(ids, c):
    counts = np.bincount(ids, minlength=c)
    assert np.all(counts > 0)
    pos = np.lexsort((np.arange(len(ids)), ids))
    labels, lengths = [], []
    for label, total in enumerate(counts):
        for start in range(0, total, 128):
            labels.append(label)
            lengths.append(min(total - start, 128))
    lengths = np.asarray(lengths)
    labels = np.asarray(labels)
    starts = np.r_[0, np.cumsum(lengths[:-1])]
    assert np.array_equal(np.repeat(labels, lengths), ids[pos])
    return counts, pos, labels, lengths, starts


def grid(lo, hi, levels):
    minimum = lo.min(axis=0)
    origin32 = minimum.astype(np.float32)
    origin32[origin32 > minimum] = np.nextafter(origin32[origin32 > minimum], np.float32(-np.inf))
    origin = origin32.astype(float)
    extent = np.maximum(hi.max(axis=0) - origin, np.finfo('f4').tiny)
    step = np.exp2(np.ceil(np.log2(extent / levels))).astype('f4').astype(float)
    codes = np.clip(np.floor(((lo / 2 + hi / 2) - origin) / step), 0, levels - 1).astype('u1')
    margin = np.nextafter(np.maximum(1., abs(origin) + levels * step) * 2.**-40, np.inf)
    low = np.nextafter(np.nextafter(origin + codes.astype(float) * step, -np.inf) - margin, -np.inf)
    high = np.nextafter(np.nextafter(origin + (codes.astype(float) + 1) * step, np.inf) + margin, np.inf)
    assert np.all(low <= lo) and np.all(high >= hi)
    return codes, (low, high), np.concatenate([origin32, step.astype('f4')]).astype('<f4').tobytes()


def positive_pair_grid(a, b):
    grids = []
    for signed in (a + b, a - b):
        lo = np.nextafter(np.nextafter(signed, -np.inf) * .5, -np.inf)
        hi = np.nextafter(np.nextafter(signed, np.inf) * .5, np.inf)
        grids.append(grid(lo, hi, 16))
    return grids


def scalar_single(q, shift, box, ci):
    near, far = ci.box_scores(q, *box)
    return ci.exp_bounds(ci.down(near[0] - shift), ci.up(far[1] - shift))


def scalar_pair(q, shift, cbox, dbox, ci):
    low, high = ci.box_scores(q, *cbox)
    cl, cu = ci.down(low[0] - shift), ci.up(high[1] - shift)
    left, right = ci.box_scores(q, *dbox)
    dl, du = left[0], right[1]
    d_min = np.maximum(0., np.maximum(dl, -du))
    d_max = np.maximum(abs(dl), abs(du))
    # Evaluate the two ends independently. Across the two monotone sums,
    # the second summand can individually decrease.
    def exp_at(point, upper):
        bound = (ci.up if upper else ci.down)(point)
        return ci.exp_bounds(bound, bound)[int(upper)]
    floor = ci.down(exp_at(cl + d_min, False) + exp_at(cl - d_min, False))
    ceiling = ci.up(exp_at(cu + d_max, True) + exp_at(cu - d_max, True))
    return np.maximum(0., floor), ceiling


def native_interval(q, keys, shift, ci):
    sl, su = ci.scores(q, keys)
    return ci.exp_bounds(ci.down(sl - shift), ci.up(su - shift))


def nr(values):
    return sorted(values)[math.ceil(.95 * len(values)) - 1]


def main(args):
    sys.path.insert(0, str(args.repo / 'scripts'))
    import kv_cert_intervals as ci
    report = json.loads(gzip.decompress(args.transfer.read_bytes()))
    native_manifest = json.loads(args.manifest.read_bytes())
    native_rows = {r['id']: r for r in native_manifest['prompts']}
    baseline = json.loads(args.baseline.read_bytes())
    assert sha(args.manifest.read_bytes()) == report['manifest_sha256']
    assert sha(args.baseline.read_bytes()) == report['baseline_sha256']
    assert sha(Path(ci.__file__).read_bytes()) == report['interval_sha256']
    histories, rows, enclosure_counts = [], [], {'single_head_masses': 0, 'pair_head_masses': 0}
    for h in report['histories']:
        name = h['id']
        raw = args.captures / name / 'layer_00.npz'
        native = native_rows[name]
        assert sha(raw.read_bytes()) == native['layer_file_sha256']['layer_00.npz'] == h['npz_sha256']
        with np.load(raw) as f:
            qw, kw, vw = f['q'], f['k'], f['v']
            assert np.array_equal(f['query_positions'], native['query_positions'])
        assert {k: sha(a.tobytes()) for k, a in zip(('q', 'k', 'v'), (qw,kw,vw))} == h['operand_sha256']
        folder = args.stores / name
        for file, digest in h['store_sha256'].items():
            assert sha((folder / file).read_bytes()) == digest
        magic, m, c, stride = struct.unpack_from('<8sIII', (folder / 'header.bin').read_bytes())
        assert magic == b'JOINTKV2' and stride == 1024
        assert m == (native['query_positions'][0] + 1 - 64) // 128 * 128 == h['pool']
        assert c == h['classes']
        ids = np.fromfile(folder / 'indices.bin', '<u2', count=m)
        bank = np.fromfile(folder / 'prototypes.bin', '<u2').reshape(c, 2, 2, 128)
        assert np.array_equal(bank[ids, 1], vw[:m])
        raw_tail = np.fromfile(folder / 'tail.bin','<u2').reshape(-1,2,2,128)
        assert np.array_equal(raw_tail[:,0], kw[m:]) and np.array_equal(raw_tail[:,1], vw[m:])
        totals, pos, labels, counts, starts = groups_by_class(ids, c)
        complete = h['complete_streams']
        packed_ids, ids_sig = pack(ids[:, None])
        assert ids_sig == complete['ids']
        directory = pad(counts.astype('<u2').tobytes()) + pad(labels.astype('<u2').tobytes())
        positions = pad(pos.astype('<u2').tobytes())
        metadata = len(directory)
        keys_bytes, values_bytes = 0, 0
        methods = {which: {} for which in ('singletons', 'near_pairs')}
        storages = {which: 128 + metadata + len(positions) for which in methods}
        distinct_exact, eligible_total, closed_positions = [], [], {}
        group_summaries = []
        native_aliases = []
        for group in range(2):
            key_bank = bank[:, 0, group]
            value_bank = bank[:, 1, group]
            exact_k_bytes, exact_k_sha = pack(key_bank)
            all_v, all_v_sha = pack(value_bank)
            assert (exact_k_sha, all_v_sha) == (complete['keys'][group], complete['values'][group])
            keys_bytes += exact_k_bytes
            values_bytes += all_v
            key_rows = np.ascontiguousarray(key_bank).view(np.dtype((np.void, 256))).ravel()
            native_aliases.append(c - len(np.unique(key_rows)))
            one = totals[labels] == 1
            single_pos = pos[starts[one]]
            native_k = bf16(kw[:, group])
            code, box, raw_grid = grid(native_k[single_pos], native_k[single_pos], 256)
            singles_size, single_sig = pack(code)
            two = totals[labels] == 2
            valid = np.flatnonzero(two)
            near = np.zeros_like(two)
            if group == 1:
                distances = pos[starts[valid] + 1] - pos[starts[valid]]
                near[valid[distances <= 128]] = True
            a, b = pos[starts[near]], pos[starts[near] + 1]
            # Every eligible pair has a common real value and distinct post-RoPE keys.
            assert np.array_equal(vw[a, group], vw[b, group])
            assert np.all(np.any(kw[a, group] != kw[b, group], axis=1))
            distinct_exact.append(int(len(a)))
            eligible_total.append(int(one.sum()))
            pcodes, ppayload, psig, pgrid = [], 0, None, b''
            if len(a):
                pcodes = positive_pair_grid(native_k[a], native_k[b])
                ppayload, psig = pack(pcodes[0][0] | (pcodes[1][0] << 4))
                pgrid = pcodes[0][2] + pcodes[1][2]
            group_data = {}
            for policy in methods:
                active_near = near if policy == 'near_pairs' else np.zeros_like(near)
                pair_active = bool(np.any(active_near))
                class_raw = np.zeros(c, dtype=bool)
                class_raw[labels[one | active_near]] = True
                bulk, bulk_sig = pack(key_bank[~class_raw])
                orig = h['layouts'][str(group)][policy]
                f = np.packbits(active_near, bitorder='little').tobytes()
                flags = len(pad(f)) if group == 1 and policy == 'near_pairs' else 0
                code_bytes = singles_size + (ppayload if pair_active else 0)
                grid_bytes = len(raw_grid) + (len(pgrid) if pair_active else 0)
                eligible_bytes = int(class_raw.sum()) * 256
                reconstructed = dict(singletons=int(one.sum()), near_pairs=int(active_near.sum()),
                    grid=grid_bytes, code_bytes=code_bytes, directory_bytes=metadata,
                    flags_bytes=flags, position_storage=len(positions), bulk_keys=bulk,
                    fallback_eligible_keys=eligible_bytes, all_values=all_v,
                    singleton_packet_sha256=single_sig, bulk_key_sha256=bulk_sig,
                    eligible_key_sha256=sha(key_bank[class_raw].tobytes()), value_sha256=all_v_sha,
                    pair_packet_sha256=psig if pair_active else None, flag_sha256=sha(f))
                assert reconstructed == orig
                group_data[policy] = class_raw, active_near, bulk, flags, code_bytes, grid_bytes
                storages[policy] += sum((eligible_bytes, bulk, flags, code_bytes, grid_bytes, all_v))
            for call in h['calls']:
                off, n = call['offset'], call['n']
                q = bf16(qw[off, group * 6:(group + 1) * 6])
                assert n == native['query_positions'][off] + 1
                ref = next(z for z in baseline['traces'][name]['calls'] if z['offset'] == off)
                assert n * 1024 == ref['dense_bf16_bytes'] == call['dense_bf16_bytes']
                pairgroup = call['methods']['near_pairs']['groups'][group]
                assert not pairgroup['fallback']
                shift = np.asarray(pairgroup['upper_q_shift'])[:, None]
                sl, su = scalar_single(q, shift, box, ci)
                nl, nu = native_interval(q, native_k[single_pos], shift, ci)
                assert np.all(sl <= nl) and np.all(su >= nu)
                enclosure_counts['single_head_masses'] += int(nl.size)
                if len(a):
                    pl, pu = scalar_pair(q, shift, pcodes[0][1], pcodes[1][1], ci)
                    al, au = native_interval(q, native_k[a], shift, ci)
                    bl, bu = native_interval(q, native_k[b], shift, ci)
                    assert np.all(pl <= ci.down(al + bl)) and np.all(pu >= ci.up(au + bu))
                    enclosure_counts['pair_head_masses'] += int(al.size)
                scores = q @ native_k[:n].T / math.sqrt(128)
                weight = np.exp(scores - scores.max(1)[:,None])
                probability = weight / weight.sum(1)[:,None]
                for policy in methods:
                    z = call['methods'][policy]['groups'][group]
                    class_raw, active_near, bulk, flags, code_bytes, grid_bytes = group_data[policy]
                    packed_mask = bytes.fromhex(z['closed_mask_lsb_hex'])
                    closed = np.unpackbits(np.frombuffer(packed_mask, dtype='u1'), bitorder='little')
                    assert not np.any(closed[len(counts):])
                    closed = closed[:len(counts)].astype(bool)
                    assert np.all(~closed | one | active_near)
                    assert int(np.dot(closed, counts)) == z['closed_rows'] == m - z['opened_exact_rows']
                    assert int((closed & active_near).sum()) == z['closed_multirow_regions']
                    paid = np.repeat(~closed, counts)
                    pair_rows = pos[np.repeat(closed & active_near, counts)]
                    masked_rows = pos[~paid]
                    ordinary = probability[:, masked_rows].sum(1)
                    pair_mass = probability[:, pair_rows].sum(1)
                    assert np.allclose(ordinary, z['ordinary_unread_mass'], rtol=1e-13, atol=1e-15)
                    assert np.allclose(pair_mass, z['ordinary_unread_pair_mass'], rtol=1e-13, atol=1e-15)
                    slot_lines = set((np.flatnonzero(paid) // 64).tolist())
                    raw_touched = int(np.count_nonzero(class_raw[np.unique(labels[~closed])]))
                    independently_billed = dict(header=128, region_directory=metadata, value_fields=0,
                        grid=grid_bytes, codes=code_bytes, eligibility=flags, all_value_prototypes=all_v,
                        bulk_key_prototypes=bulk, refined_key_prototypes=256 * raw_touched,
                        position_lines=len(slot_lines) * 128, exact_tail=512 * (n - m), fallback=0)
                    assert independently_billed == z['components']
                    assert sum(independently_billed.values()) == z['group_bytes']
                    methods[policy][group,off] = (slot_lines, z['group_bytes'], closed)
            group_summaries.append({'group':group, 'pre_key_aliases': native_aliases[-1],
                                    'singleton_classes': int(one.sum()), 'distinct_postrope_pair_classes': len(a)})
        complete_publication = 128 + packed_ids + keys_bytes + values_bytes
        savings = 0
        for call in h['calls']:
            n, off = call['n'], call['offset']
            assert (call['complete_ids'], call['complete_keys'], call['complete_values']) == (packed_ids, keys_bytes, values_bytes)
            full = complete_publication + (n - m) * 1024
            assert full == call['complete_compressed_bytes']
            assert call['cold_joint_bytes'] == 128 + align(2*m) + c*1024 + (n-m)*1024
            billed = {}
            for policy in methods:
                l0, b0, c0 = methods[policy][0, off]
                l1, b1, c1 = methods[policy][1, off]
                unique_lines = len(l0 | l1)
                bill = b0 + b1 - len(l0 & l1) * 128 - metadata - 128
                assert unique_lines == call['methods'][policy]['shared_position_lines']
                assert bill == call['methods'][policy]['layer_bytes']
                assert ((c0 & c1) & (counts > 1)).sum() == 0
                billed[policy] = bill
            savings += full - billed['near_pairs']
            rows.append(dict(id=name, workload=h['workload'], offset=off, dense=n*1024, full=full,
                candidate=billed['near_pairs'], singletons=billed['singletons'],
                pair_classes=int((methods['near_pairs'][1, off][2] & (counts > 1)).sum()),
                both_key_closed_rows=int(np.dot(c0 & c1, counts)),
                all_position_lines=len(l0|l1)==len(positions)//128))
        extra = storages['near_pairs'] - complete_publication
        histories.append(dict(id=name, pool=m, classes=c, groups=group_summaries,
            common_dictionary_source=128 + align(2*m) + 1024*c, full_publication=complete_publication,
            candidate_publication=storages['near_pairs'], extra_publication=extra,
            query_savings=savings, net_resident=savings-extra, net_native_reread=savings-extra-512*m))
    p95 = {}
    for w in ('pg19', 'ruler'):
        items = [r for r in rows if r['workload'] == w]
        for control in ('full', 'singletons'):
            p95[w+'-'+control] = dict(
                wins=sum(r['candidate'] < r[control] for r in items),
                paired_p95_pp=nr([100*(r['candidate']-r[control])/r['dense'] for r in items]),
                marginal_candidate=nr([100*r['candidate']/r['dense'] for r in items]),
                marginal_control=nr([100*r[control]/r['dense'] for r in items]))
    result = dict(source_sha256=sha(Path(__file__).read_bytes()), receipt_sha256=sha(args.transfer.read_bytes()),
        manifest_sha256=sha(args.manifest.read_bytes()), baseline_sha256=sha(args.baseline.read_bytes()),
        interval_sha256=sha(Path(ci.__file__).read_bytes()), numpy=np.__version__, zlib=zlib.ZLIB_RUNTIME_VERSION,
        enclosure_counts=enclosure_counts, p95=p95, histories=histories, calls=rows)
    args.output.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    for arg in ['repo','captures','stores','manifest','baseline','transfer','output']:
        ap.add_argument(arg, type=Path)
    main(ap.parse_args())
