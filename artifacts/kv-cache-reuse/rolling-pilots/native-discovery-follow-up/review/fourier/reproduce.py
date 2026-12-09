"""Rebuild the pinned native writers, compare all receipts, then run independent checks."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys

BUNDLE=Path(__file__).resolve().parent


def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    ap=argparse.ArgumentParser()
    for name in ('repo','raw','config','work'):ap.add_argument('--'+name,type=Path,required=True)
    ap.add_argument('--cc',default='clang')
    ap.add_argument('--mpfr-prefix',type=Path,default=Path('/opt/homebrew/opt/mpfr'))
    ap.add_argument('--gmp-prefix',type=Path,default=Path('/opt/homebrew/opt/gmp'))
    ap.add_argument('--jobs',type=int,default=1)
    a=ap.parse_args()
    repo,raw,config,work=[p.resolve() for p in (a.repo,a.raw,a.config,a.work)]
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    if work.exists() and any(work.iterdir()):raise FileExistsError('choose an empty output directory')
    work.mkdir(parents=True,exist_ok=True)
    pins=json.loads((BUNDLE/'input-pins.json').read_bytes())
    for base,files in ((repo,pins['repo_files']),(raw,pins['raw_files'])):
        for path,expected in files.items():assert digest(base/path)==expected,path
    assert digest(config)==pins['checkpoint_config_sha256']
    assert digest(BUNDLE/'frozen/SHA256SUMS')==pins['producer_manifest_sha256']
    assert digest(BUNDLE/'domain/guarded.py')==pins['guarded_sha256']
    assert digest(BUNDLE/'domain/disabled.json')==pins['disabled_sha256']
    for line in (BUNDLE/'frozen/SHA256SUMS').read_text().splitlines():
        expected,path=line.split(maxsplit=1)
        assert digest(BUNDLE/'frozen'/path)==expected,path
    for path in ('frozen','domain'):shutil.copytree(BUNDLE/path,work/path)
    for pattern in ('*.py','*.c'):
        for x in BUNDLE.glob(pattern):shutil.copy2(x,work/x.name)
    flags=[]
    for p in (a.mpfr_prefix,a.gmp_prefix):
        if p.exists():flags.extend(['-I'+str(p/'include'),'-L'+str(p/'lib')])
    for src,dest in [('signed_weight.c','weights.dylib'),('fourier_phase.c','phase.dylib')]:
        subprocess.run([a.cc,'-O2','-shared',*flags,str(work/src),'-lmpfr','-lgmp','-o',str(work/dest)],check=True)
    base=dict(os.environ,VECLIB_MAXIMUM_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',
              K_ROOT_REPO=str(repo),K_ROOT_RAW=str(raw),K_ROOT_CONFIG=str(config),K_SMOLLM3_CONFIG=str(config))
    frozen=work/'frozen'
    def call(env,src,*argv):
        subprocess.run([sys.executable,'-B',str(src),*map(str,argv)],env=env,cwd=repo,check=True)
    def policy(case):
        length,cal=case
        dest=work/('replay' if cal=='all' else 'ruler-'+str(length))
        dest.mkdir()
        env=dict(base,K_ROOT_OUTPUT=str(dest),K_ROOT_LENGTH=str(length),K_ROOT_CAL=cal)
        arch=['-march=armv8-a+crypto'] if platform.machine().lower() in ('arm64','aarch64') else []
        subprocess.run([a.cc,'-O3',*arch,'-shared',str(frozen/'seed.c'),'-o',str(dest/'seed.dylib')],check=True)
        call(env,frozen/'serve_root.py','--publish-norms')
        for phase in range(2):call(env,frozen/'finite_root.py','--phase',phase)
        for off in (0,127,255,383):
            filename=({0:'cold.json',383:'seal.json'}.get(off,f'paid-{off}.json')
                      if cal=='all' else f'paid-{off}.json')
            call(env,frozen/'serve_root.py','--phase',int(off>=192),'--offset',off,'--counts',
                 65536,65536,65536,65536,'--out',dest/filename)
            assert digest(dest/filename)==digest(frozen/'receipts'/f'{length}-{cal}'/f'paid-{off}.json')
        if cal=='all':
            call(env,frozen/'serve_root.py','--phase',0,'--counts',65536,65536,65536,65536,
                 '--coarsen','--out',dest/'fallback.json')
            assert digest(dest/'fallback.json')==digest(frozen/'receipts/65536-all/fallback.json')
    cases=[(65536,'all'),(16384,'ruler'),(32768,'ruler'),(65536,'ruler')]
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:list(pool.map(policy,cases))
    env=dict(base,K_ROOT_OUTPUT=str(work/'replay'),K_ROOT_LENGTH='65536',K_ROOT_CAL='all')
    call(env,frozen/'matched_ladder.py',raw.parent,work/'matched.json','--workload','pg19')
    call(env,frozen/'growth_fixture.py',work/'growth.json')
    for new,old in [('matched.json','matched-seals.json'),('growth.json','growth.json')]:
        assert digest(work/new)==digest(frozen/'receipts'/old)
    for name,out,args in [('dense_audit','native',[repo,raw,work/'replay']),
                          ('fourier_audit','fourier',[repo,raw,work/'replay']),
                          ('ledger_audit','ledger',[work,repo]),
                          ('growth_audit','growth-check',[work/'growth.json']),
                          ('boundary','seed-boundary',[]),('domain_audit','domain-check',[work/'replay'])]:
        call(env,work/(name+'.py'),*args,work/(out+'.json'))
        assert digest(work/(out+'.json'))==digest(BUNDLE/'evidence'/(out+'.json')),out
    print('All candidate receipts and independent review evidence matched.')

if __name__=='__main__':
    main()
