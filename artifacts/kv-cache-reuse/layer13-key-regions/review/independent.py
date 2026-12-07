"""Audit the frozen layer-13 reference reader from its native BF16 files and per-call receipts.

python independent.py REPO PACKET GROWING_BF16 TRANSFER_BF16 OUTPUT_JSON
The two representative baseline replays run separately. No producer code is imported.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
import gzip
import hashlib
import json
from pathlib import Path
import sys
import zlib

import numpy as np


def sha(path):
    with path.open('rb') as fp:
        return hashlib.file_digest(fp, 'sha256').hexdigest()


def line(n):
    return ((n + 127) // 128) * 128


def exact_key_sizes(words):
    """Independent serialization of the compressed prefix; low mantissas cost 8192 B."""
    count = np.bincount(((words[:128] >> 7) & 255).ravel(), minlength=256)
    symbols = sorted(range(256), key=lambda sym: (-int(count[sym]), sym))[:16]
    codes = np.full(256, 255, np.uint8)
    codes[symbols] = np.arange(16)
    sizes = []
    for page in words.reshape(-1, 128, 128):
        exponent = ((page >> 7) & 255).astype('u1')
        nibble = codes[exponent].ravel()
        hole = np.flatnonzero(nibble == 255).astype('<u2')
        if 24576 + 3 * len(hole) >= 32768:
            sizes.append(32896)
            continue
        nibble[hole] = 0
        packed = (nibble[::2] + 16 * nibble[1::2]).tobytes()
        peak = exponent.max(axis=0)
        preference = sorted((2 * int(peak[j]) + b, j, b) for j in range(128) for b in range(7))
        numbered = np.ones((128, 8), bool)
        for _, j, b in preference[:512]:
            numbered[j, b] = False
        sign_mantissa = ((page & 127) | ((page >> 8) & 128)).astype('u1')
        bits = ((sign_mantissa[:, :, None] >> np.arange(8, dtype='u1')) & 1)[:, numbered]
        high = np.packbits(bits, axis=1, bitorder='little').tobytes()
        prefix = packed + high + b'\x01' + hole.tobytes() + exponent.ravel()[hole].tobytes()
        restricted_size = 8192 + line(len(zlib.compress(prefix, 1)))
        sizes.append(restricted_size if restricted_size <= 32768 else 32896)
    return sizes


def rank95(values):
    values = sorted(values)
    return values[(95 * len(values) - 1) // 100]


def metrics(rows):
    return dict(calls=len(rows), static_B=sum(r[1] for r in rows), paid_B=sum(r[0] for r in rows),
                wins=sum(r[0] < r[1] for r in rows),
                paired_p95_pp=float(100 * rank95(F(r[0]-r[1], 1024*r[2]) for r in rows)),
                key_side_p95_pct=float(100 * rank95(F(r[3], 512*r[2]) for r in rows)),
                packed_key_p95_pct=float(100 * rank95(F(r[4], 512*r[2]) for r in rows)))


def verify(repo, case_dir, static_dir, manifest, captures):
    spec = {s['id']: s for s in json.loads(manifest.read_bytes())['prompts']}
    cells = defaultdict(list)
    subgroup = defaultdict(int)
    phases = Counter()
    counts = Counter()
    bounds = defaultdict(float)
    history_delta = {}
    for path in sorted(case_dir.glob('*.json')):
        if path.name == 'run.json':
            continue
        data = json.loads(path.read_bytes())
        name = data['id']
        s = spec[name]
        src = data['source']
        archive = static_dir / (name + '.json.gz')
        assert sha(archive) == src['published_receipt_sha256']
        control = json.loads(gzip.decompress(archive.read_bytes()))
        assert control['manifest_sha256'] == sha(manifest)
        assert control['source_sha256'] == src['published_source_sha256']
        for file, digest in src['published_source_sha256'].items():
            location = (case_dir / 'hybrid_engine.py') if file == 'rebuilt hybrid' else (repo / file)
            assert sha(location) == digest
        static = {(r['offset'], r['group']): r for r in control['rows']}
        capture = captures / name / 'layer_13.npz'
        assert sha(capture) == src['capture_npz_sha256'] == s['layer_file_sha256']['layer_13.npz']
        with np.load(capture, allow_pickle=False) as f:
            assert f['query_positions'].tolist() == s['query_positions']
            assert {k: hashlib.sha256(f[k].astype('<u2', copy=False).tobytes()).hexdigest()
                    for k in ('q', 'k', 'v')} == src['operand_sha256_le_u16'] == s['operand_sha256_le_u16']['13']
            keys = f['k']
        issued = {(r['offset'], r['group']): r for r in data['rows']}
        assert set(issued) == set(static) == {(i, g) for i in range(len(s['query_positions'])) for g in range(2)}
        sealed_final = issued[len(s['query_positions'])-1, 1]['sealed']
        lengths = [exact_key_sizes(keys[:sealed_final, g]) for g in range(2)]
        previous = 0
        total_delta = 0
        for i, pos in enumerate(s['query_positions']):
            n = pos + 1
            tiles = (n - 64) // 128
            fixed = line(32 + 8*(tiles+1))
            suffix = 256*(n-128*tiles)
            phase = 'cold' if i == 0 else ('seal' if tiles > previous else 'warm')
            phases[phase] += 1
            paid = baseline = key_side = exact_side = 0
            for g in range(2):
                r = issued[i, g]
                cp = static[i, g]
                a = r['paid']
                b = cp['arms']['static']
                bill = a['bill']
                assert r['phase'] == cp['phase'] == phase
                assert r['rows'] == n and r['sealed'] == 128*tiles
                assert r['base_output_sha256'] == b['output_sha256'] and r['base_mask_sha256'] == b['mask_sha256']
                assert r['static_bytes'] == b['bytes'] == sum(b['bill'].values())
                assert a['bytes'] == sum(bill.values()) and all(v % 128 == 0 for v in bill.values())
                assert not a['fallback'] and not b['fallback']
                assert 0 <= a['observed_max'] <= a['bound_max'] <= .05
                bounds['output'] = max(bounds['output'], a['bound_max'])
                bounds['observed_output'] = max(bounds['observed_output'], a['observed_max'])
                exact = fixed + suffix + sum(lengths[g][:tiles])
                assert exact == b['bill']['key_read'] == r['static_key_bytes']
                exact_side += exact
                if g == 0 or phase != 'warm':
                    assert a['used_static'] and not a['closed_pages']
                    assert not any(a['missed_mass_upper'])
                    assert all(bill[k] == v for k, v in b['bill'].items())
                    write = (tiles-previous) * 9088 + (256 if i == 0 else 0) if g == 1 else 0
                    assert bill.get('synopsis_write', 0) == write
                    rank_write = line(2*tiles) if g == 1 else 0
                    assert bill.get('router_order', 0) == rank_write
                    assert a['bytes'] == b['bytes'] + write + rank_write
                    key_side += exact + rank_write
                    counts['synopsis_write'] += write
                else:
                    closed = int.from_bytes(bytes.fromhex(a['closed_mask_hex']), 'little')
                    assert closed >> tiles == 0 and closed.bit_count() == a['closed_pages']
                    avoided = sum(k for t, k in enumerate(lengths[g][:tiles]) if closed & (1 << t))
                    nominations = (tiles + 7) // 8
                    assert avoided == a['key_avoided'] and a['candidates'] == nominations
                    assert bill['key_read'] == exact - avoided
                    assert bill['synopsis_read'] == 256 + nominations*9088
                    assert bill['router_order'] == 2*line(2*tiles)
                    assert bill['regional_aggregates'] == 3*line(6*5*8*tiles)
                    assert bill['regional_priority_and_mask'] == 2*line(2*tiles) + 2*line((tiles+7)//8)
                    assert bill['static_read'] == line(256*tiles)+2*line(4*tiles)+line(4*128*tiles)+128
                    key_side += sum(bill[k] for k in ('key_read', 'synopsis_read', 'static_read', 'router_order',
                                                     'regional_priority_and_mask', 'regional_aggregates'))
                    for L,U,upper,obs in zip(a['open_shifted_mass_lower'], a['closed_shifted_mass_upper'],
                                             a['missed_mass_upper'], a['ignored_mass'], strict=True):
                        assert F(L) > 0 and 0 <= F(U)/(F(L)+F(U)) <= F(upper) <= F(1,40)
                        assert 0 <= obs <= upper
                        bounds['ordinary'] = max(bounds['ordinary'], upper)
                        bounds['observed_mass'] = max(bounds['observed_mass'], obs)
                        counts['checked_shifted_pairs'] += 1
                    counts['closed_tiles'] += closed.bit_count()
                paid += a['bytes']
                baseline += b['bytes']
                subgroup[f'group{g}_paid'] += a['bytes']
                subgroup[f'group{g}_static'] += b['bytes']
            total_delta += paid - baseline
            entry = (paid, baseline, n, key_side, exact_side)
            for cell in ('all', f"{s['workload']}/{s['nominal_context']}"):
                cells[cell].append(entry)
            previous = tiles
        history_delta[name] = total_delta
    return {'cells': {k: metrics(v) for k,v in sorted(cells.items())}, 'counts': dict(counts),
            'histories': history_delta, 'phases': dict(phases), 'bounds': dict(bounds), 'group_bytes': dict(subgroup)}


if __name__ == '__main__':
    repo, packet, growing, transfer, output = map(Path, sys.argv[1:])
    old = repo / 'artifacts/kv-cache-reuse'
    result = {'source': verify(repo, packet/'mass-full', old/'growing-layer13/calls',
                               old/'growing-layer13/manifest.json', growing),
              'transfer': verify(repo, packet/'mass-transfer', packet/'transfer-static',
                                 old/'layer13-holdout/manifest.json', transfer)}
    output.write_text(json.dumps(result, indent=2, sort_keys=True)+'\n')
    print(json.dumps({k: {'all':v['cells']['all'], **{n:v[n] for n in ('bounds','counts','phases')}}
                      for k,v in result.items()}, indent=2))
