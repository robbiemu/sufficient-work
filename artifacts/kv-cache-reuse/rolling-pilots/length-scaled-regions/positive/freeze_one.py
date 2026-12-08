"""Rebuild the fixed profiles. Run from the evidence checkout with one-thread BLAS."""
import argparse,os,sys,subprocess
from pathlib import Path
home=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('cal',choices=('all','ruler'));p.add_argument('--jobs',choices=('every','compact','raw'),default='every');a=p.parse_args()
jobs=[]
if a.jobs in ('every','raw'):
    jobs.extend(('run_positive.py',('--kind',name)) for name in ('global','angular','expanded'))
if a.jobs in ('every','compact'):
    jobs.extend(('compact.py',('--kind',name,'--bits','8')) for name in ('global','angular'))
for file,extra in jobs:
    subprocess.run([sys.executable,'-B',str(home/file),'--cal',a.cal,*extra],check=True)

