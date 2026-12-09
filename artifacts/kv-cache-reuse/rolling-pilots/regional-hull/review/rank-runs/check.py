from hashlib import sha256
from pathlib import Path
import json
import math
import sys

import numpy as np

if len(sys.argv) != 4:
    raise SystemExit("usage: check.py PACKET RAW CFG")
packet, raw, cfg = map(Path, sys.argv[1:])
sys.path.insert(0, str(packet))
from rank_runs import RankRuns, ROW
from scaled_audit import ranked
from screen import native, rotate

WIDTH = 128
HEADS = 8
LINE = 128
ENTRY = 16

def publication_cumulative(m):
    widths = [WIDTH << j for j in range((m//WIDTH).bit_length())]
    written = sum((m//w)*(LINE+HEADS*ENTRY*w) for w in widths)
    child_read = sum((m//w)*(2*LINE+HEADS*ENTRY*w) for w in widths[1:])
    return written, child_read

def log_normalizer(scores):
    top = float(max(scores))
    return top + math.log(math.fsum(math.exp(float(s)-top) for s in scores))

def test_exact_and_rounded_ties():
    m, k = 4224, 4096
    templates = np.zeros((4, 128))
    templates[:, 0] = 1
    words = np.zeros((m, 128), dtype='<u2')
    words[[4095, 4097], 0] = 0x3f80
    db = RankRuns((templates, templates))
    db.append(words, 4096)
    db.append(words, m)
    got, bill = db.read(0)
    expected = np.asarray([*range(4094), 4095, 4097], dtype='<u4').tobytes()
    assert got == ranked(words, m, (templates,))[0] == expected
    assert bill['pops'] == 4*(k-1)+1

    templates *= 2**-52
    words.fill(0)
    words[4096, 0] = 0x3f80
    db = RankRuns((templates, templates))
    db.append(words, 4096)
    db.append(words, m)
    got, _ = db.read(0)
    assert got == np.arange(k, dtype='<u4').tobytes()
    dense = ranked(words, m, (templates,))[0]
    assert dense == np.asarray([*range(4095), 4096], dtype='<u4').tobytes()
    print('Exact tie/overlap passes. Rounded near tie swaps IDs 4095 and 4096.')

def check_native():
    reference = json.loads((packet/'fractional-final.json').read_text())
    receipt = json.loads((packet/'rank-runs.json').read_text())
    reference_by_case = {r['nominal']: r for r in reference['results']}
    theta = np.float32(json.loads(cfg.read_text())['rope_theta'])
    freq = (np.float32(1) / theta ** (np.arange(0, 128, 2, dtype='f4')/128)).astype('f8')
    train = []
    for nominal in (16384, 32768, 65536):
        with np.load(raw/f'ruler-{nominal}'/'layer_17.npz', allow_pickle=False) as f:
            train.append((native(f['q'][:, :4]), f['query_positions']))

    for case in receipt['results']:
        nominal = case['nominal']
        casefile = raw/f'pg19-{nominal}'/'layer_17.npz'
        assert sha256(casefile.read_bytes()).hexdigest() == case['archive_sha256']
        with np.load(casefile, allow_pickle=False) as f:
            words = f['k'][:, 0]
            positions = f['query_positions'][[0, 383]]
        templates = [np.concatenate([rotate(t, (phase-p)[:, None, None], freq)
                                     for t,p in train]).mean(0)/math.sqrt(128)
                     for phase in positions]
        db = RankRuns(templates)
        publications = iter(case['publication'])
        previous_m = 0
        for phase, (row, old) in enumerate(zip(case['rows'], reference_by_case[nominal]['rows'], strict=True)):
            m = row['pool']
            assert row['visible'] == positions[phase]+1
            while previous_m < m:
                pub = next(publications)
                new_m = pub['pool']
                assert db.append(words, new_m) == pub
                total_wrote, total_read = publication_cumulative(new_m)
                old_wrote, old_read = publication_cumulative(previous_m)
                assert pub['new_K_input_B'] == 256*(new_m-previous_m)
                assert pub['immutable_merge_input_B'] == total_read-old_read
                assert pub['new_records_write_B'] == total_wrote-old_wrote
                assert pub['all_immutable_records_B'] == total_wrote
                assert pub['active_records_B'] == 128*new_m+128*(new_m//128).bit_count()
                assert pub['rank_directory_write_B'] == LINE
                assert pub['fixed_template_B'] == 8*128*8
                previous_m = new_m

            head_range = range(4*phase, 4*phase+4)
            logits = np.empty((4,m))
            physical_roots = np.empty(m, dtype=int)
            physical_offsets = np.empty((4,m), dtype=int)
            runs = list(db.roots())
            for run_index, root in enumerate(runs):
                for head_index, col in enumerate(head_range):
                    records = np.frombuffer(db.data[root][col], dtype=ROW)
                    ids, scores = records['id'], records['score']
                    assert np.array_equal(np.lexsort((ids, -scores)), np.arange(len(ids)))
                    logits[head_index, ids] = scores
                    physical_roots[ids] = run_index
                    physical_offsets[head_index, ids] = np.arange(len(ids))
            independent_logs = np.asarray([log_normalizer(s) for s in logits])
            active_logs = np.logaddexp.reduce([db.logs(root) for root in runs], axis=0)[list(head_range)]
            assert np.allclose(active_logs, independent_logs, atol=8e-15, rtol=0)
            score_keys = -(logits-active_logs[:,None]).ravel()
            ids = np.tile(np.arange(m), 4)
            heads = np.repeat(np.arange(4), m)
            order = np.lexsort((heads, ids, score_keys))
            distinct, first = np.unique(ids[order], return_index=True)
            k = row['rank']['requested_rows']
            cutoff = np.partition(first, k-1)[k-1]
            selected = np.sort(distinct[first <= cutoff]).astype('<u4').tobytes()
            assert selected == ranked(words, m, (templates[phase],))[0]
            assert sha256(selected).hexdigest() == row['rank_list_sha256']
            assert cutoff+1 == row['rank']['pops'] <= 4*(k-1)+1
            stream_lines = {(head, i, 0) for head in range(4) for i in range(len(runs))}
            for j, entry in enumerate(order[:cutoff+1]):
                head, idx = divmod(int(entry), m)
                run = physical_roots[idx]
                offset = physical_offsets[head, idx]
                stream_lines.add((head, run, offset//8))
                if j != cutoff and offset+1 < runs[run][1]:
                    stream_lines.add((head, run, (offset+1)//8))
            assert row['rank']['stream_lines'] == len(stream_lines)
            reads = LINE*(len(stream_lines)+len(runs)+1)
            assert row['rank']['rank_reads_B'] == reads
            assert row['rank']['rank_list_staging_write_B'] == row['rank']['rank_list_staging_read_B'] == old['rank_list_B'] == 4*k
            assert row['paid_K_B'] == old['paid_K_B'] + reads + 4*k
            assert row['paid_V_B'] == old['paid_V_B']
            assert row['norm_B'] == old['norm_B'] == 128
            assert row['paid_K_B']+row['paid_V_B'] > row['matched_split_joint_KV_B']
            print(nominal, row['offset'], 'logZ max abs difference', np.max(abs(active_logs-independent_logs)),
                  'lines', len(stream_lines), 'joint', row['paid_K_B']+row['paid_V_B'])
        assert next(publications, None) is None

if __name__ == '__main__':
    test_exact_and_rounded_ties()
    check_native()
