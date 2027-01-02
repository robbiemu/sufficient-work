"""Build the private note from LaTeX, check page and link counts, then render."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
from xml.sax.saxutils import escape

from pypdf import PdfReader

base = Path(__file__).resolve().parent
os.chdir(base)
tmp = base / 'tmp' / 'pdfs'
out = base / 'output' / 'pdf'
tmp.mkdir(parents=True, exist_ok=True)
out.mkdir(parents=True, exist_ok=True)
pdf = tmp / 'bridge.pdf'
subprocess.run([sys.executable, '-B', 'figures.py'], check=True)
subprocess.run(['tectonic', '--only-cached', '--keep-logs', '--outdir', str(tmp), 'bridge.tex'], check=True)
log = (tmp/'bridge.log').read_text()
if any(err in log for err in ('Overfull', 'Missing character:', 'undefined references')):
    raise RuntimeError('Check tmp/pdfs/bridge.log')
reader = PdfReader(pdf)
if len(reader.pages) != 4 or reader.metadata.title != 'A Bridge from Machine Learning to Matroid Theory':
    raise ValueError('Unexpected length or metadata.')
targets = {f'src{i}' for i in range(1, 8)}
uris, refs = set(), set()
for page in reader.pages:
    for annotation in page.get('/Annots', []):
        action = annotation.get_object().get('/A', {})
        if '/URI' in action:
            uris.add(str(action['/URI']))
        elif '/D' in action:
            refs.add(str(action['/D']))
if refs != targets or not targets.issubset(reader.named_destinations):
    raise ValueError('Missing bibliography anchors.')
if (len(uris) != 17 or not all(url.startswith('https://') for url in uris)
        or 'https://doi.org/10.5281/zenodo.25009393' not in uris):
    raise ValueError('Unexpected external reference list.')
(tmp/'links.txt').write_text('\n'.join(sorted(uris))+'\n')
env = os.environ.copy()
if sys.platform == 'darwin' and 'FONTCONFIG_FILE' not in env:
    (tmp/'fontcache').mkdir(exist_ok=True)
    f = tmp/'fonts.conf'
    f.write_text('<?xml version="1.0"?>\n<fontconfig><dir>/System/Library/Fonts/Supplemental</dir>'
                 '<cachedir>'+escape(str(tmp/'fontcache'))+'</cachedir></fontconfig>\n')
    env['FONTCONFIG_FILE'] = str(f)
subprocess.run(['pdftoppm', '-scale-to', '1000', '-png', str(pdf), str(tmp/'page')],
               env=env, check=True)
destination = out / 'a-bridge-from-machine-learning-to-matroid-theory.pdf'
shutil.copyfile(pdf, destination)
print(f'{destination.name} passed: 4 pages, 7 bibliography entries, {len(uris)} distinct HTTPS links.')
