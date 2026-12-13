"""Repeat a complete traced Alice layer and an untraced complete layer in fresh processes."""
import argparse
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
SUBJECT = HERE.parents[1]/'small-scratch'
g = 'a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686'


def load(p):
    return json.loads(p.read_text())


def run(layer):
    tag = f'{layer:02}'
    localenv = dict(os.environ, PYTHONDONTWRITEBYTECODE='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    with tempfile.TemporaryDirectory(prefix='compact-alloc-review-') as t:
        out = Path(t)
        subprocess.run([sys.executable,'-B',str(SUBJECT/'screen.py'),'--capture',str(SUBJECT.parent/'native-screen/capture'),
                        '--manifest-sha256',g,'--baseline-dir',str(SUBJECT.parent/'local-envelope'),
                        '--output-dir',str(out),'--layer',str(layer),'--trace'],env=localenv,check=True)
        traced = load(out/f'profile-{tag}.json')
        base = load(SUBJECT/f'receipt-{tag}.json')
        original = {(r['rows'],r['arm'],r['criterion']):r for r in load(SUBJECT/'memory-profiles.json')['cold_calls']
                    if r['layer'] == layer}
        reports = []
        for call in traced['calls']:
            for r in call['results']:
                key = (call['rows'],r['arm'],r['criterion'])
                prior = original[key]
                live, peak = r['whole_cold_query_tracemalloc_live_peak_B']
                r['whole_cold_query_tracemalloc_live_peak_B'] = None
                assert 0 < live <= peak and 0 < prior['live_at_issue_B'] <= prior['peak_through_issue_B']
                assert r['common_scratch']['sum_named_common_buffers_B'] == prior['named_common_buffers_B']
                reports.append({'rows':key[0],'arm':key[1],'criterion':key[2],
                                'observed_live_B':live,'observed_peak_B':peak,'subject_peak_B':prior['peak_through_issue_B']})
        assert traced == base and len(reports) == 24
        path = out/'rss.json'
        subprocess.run([sys.executable,'-B',str(SUBJECT/'measure_rss.py'),'--layer',str(layer),'--output',str(path)],
                       env=localenv,check=True)
        whole = load(path)
        original_rss = load(SUBJECT/f'rss-{tag}.json')
        assert whole['layer'] == original_rss['layer'] == layer
        assert whole['reproduces_complete_receipt'] and original_rss['reproduces_complete_receipt']
    return {'layer':layer,'python':platform.python_version(),'numpy_allocation_rows':reports,
            'observed_fresh_process_peak_RSS_KiB':whole['linux_whole_process_peak_RSS_KiB'],
            'subject_fresh_process_peak_RSS_KiB':original_rss['linux_whole_process_peak_RSS_KiB'],
            'all_traced_and_untraced_decisions_byte_identical':True}


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--layer',type=int,choices=(0,13,27),required=True)
    p.add_argument('--output',type=Path,required=True)
    a = p.parse_args()
    a.output.write_text(json.dumps(run(a.layer),sort_keys=True,indent=2)+'\n')
