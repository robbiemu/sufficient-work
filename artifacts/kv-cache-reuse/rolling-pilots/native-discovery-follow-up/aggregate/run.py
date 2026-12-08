"""Reproduce publication and the two scheduled queries or four paid seal-boundary queries."""
import argparse, os, subprocess, sys
from pathlib import Path
p=Path(__file__).resolve().parent
a=argparse.ArgumentParser()
a.add_argument('--length',type=int,default=65536)
a.add_argument('--cal',choices=('all','ruler'),default='all')
a.add_argument('--out',required=True,type=Path)
a.add_argument('--four-calls',action='store_true')
opt=a.parse_args();dest=opt.out;dest.mkdir(exist_ok=True,parents=True)
env=dict(os.environ,K_ROOT_LENGTH=str(opt.length),K_ROOT_CAL=opt.cal,K_ROOT_OUTPUT=str(dest))
subprocess.run(['clang','-O3','-march=armv8-a+crypto','-shared',str(p/'seed.c'),'-o',str(dest/'seed.dylib')],check=True,env=env)
def call(name,*args):
 subprocess.run([sys.executable,'-B','-u',str(p/name),*args],env=env,check=True,cwd=env['K_ROOT_REPO'])
call('serve_root.py','--publish-norms')
for phase in ['0','1']:
 call('finite_root.py','--phase',phase)
for off in ([0,127,255,383] if opt.four_calls else [0,383]):
 phase=str(int(off>191))
 call('serve_root.py','--phase',phase,'--offset',str(off),'--counts',*['65536']*4,'--out',str(dest/f'paid-{off}.json'))
if opt.cal=='all' and opt.length==65536:
 call('serve_root.py','--phase','0','--counts',*['65536']*4,'--coarsen','--out',str(dest/'fallback.json'))
