"""Run one complete Alice layer in a fresh interpreter and retain full-process peak RSS."""
import argparse
import json
from pathlib import Path
import platform
import resource
import tempfile

from screen import ALICE, HERE, run, save


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--layer',required=True,type=int,choices=(0,13,27))
    parser.add_argument('--output',required=True,type=Path)
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='compact-rss-') as directory:
        request=argparse.Namespace(layer=args.layer,capture=HERE.parent/'native-screen'/'capture',manifest_sha256=ALICE,
                  output_dir=Path(directory),baseline_dir=HERE.parent/'local-envelope',only_rows=None,trace=False)
        outcomes=run(request)
        peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        expected=json.loads((HERE/f'receipt-{args.layer:02}.json').read_text())
        assert outcomes==expected
    save(args.output,{'layer':args.layer,'python':platform.python_version(),'linux_release':platform.release(),
                      'linux_whole_process_peak_RSS_KiB':peak,'reproduces_complete_receipt':True,
                      'includes_capture_comparators_writer_all_six_cold_readers_and_postdecision_dense_observers':True})
