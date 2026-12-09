"""Rebuild the reviewed positive profiles and check three separately derived receipts."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys


def digest(path):
    with path.open('rb') as file:
        return hashlib.file_digest(file, 'sha256').hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('repo','raw','config','aligned','producer','work'):
        p.add_argument('--'+name, type=Path, required=True)
    p.add_argument('--mpfr-prefix',type=Path,default=Path('/opt/homebrew/opt/mpfr'))
    p.add_argument('--gmp-prefix',type=Path,default=Path('/opt/homebrew/opt/gmp'))
    a=p.parse_args()
    here=Path(__file__).resolve().parent
    repo,raw,config,aligned,producer,work=[p.resolve() for p in (a.repo,a.raw,a.config,a.aligned,a.producer,a.work)]
    if not __debug__: raise RuntimeError('run with assertions enabled')
    work.mkdir(parents=True,exist_ok=True)
    if any(work.iterdir()): raise FileExistsError('use an empty working directory')
    pins=json.loads((here/'pins.json').read_text())
    assert digest(producer/'SHA256SUMS')==pins['producer_manifest']
    for roots,entries in ((repo,pins['repo_files']),(aligned,pins['aligned_files'])):
        for name,expected in entries.items(): assert digest(roots/name)==expected,name
    assert digest(config)==pins['config']
    upstream=json.loads((repo/pins['external_input_manifest_path']).read_text())
    for file,expected in upstream['raw_files'].items(): assert digest(raw/file)==expected,file
    dst=work/'positive';dst.mkdir()
    for line in (producer/'SHA256SUMS').read_text().splitlines():
        expected,name=line.split(maxsplit=1)
        assert digest(producer/name)==expected,name
        if name.endswith('.py'): shutil.copy2(producer/name,dst/name)
    env=dict(os.environ, VECLIB_MAXIMUM_THREADS='1', OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',
             K_ROOT_REPO=str(repo),K_ROOT_RAW=str(raw),K_ROOT_CONFIG=str(config),K_POSITIVE_ALIGNED=str(aligned))
    def call(*args):
        subprocess.run([sys.executable, '-B', *map(str,args)],cwd=repo,env=env,check=True)
    with ThreadPoolExecutor(2) as pool: list(pool.map(lambda cal:call(dst/'freeze_one.py',cal),('all','ruler')))
    for line in (producer/'SHA256SUMS').read_text().splitlines():
        expected,name=line.split(maxsplit=1)
        assert digest(dst/name)==expected,name
    lib=work/'oracle';lib.mkdir()
    source=repo/pins['oracle_source_directory']
    for name in ('signed_weight.c','dense_support.py','prior_verify.py','finite_field_review.py'):
        shutil.copy2(source/name,lib/name)
    flags=['-I'+str(a.mpfr_prefix/'include'),'-I'+str(a.gmp_prefix/'include'),
           '-L'+str(a.mpfr_prefix/'lib'),'-L'+str(a.gmp_prefix/'lib')]
    subprocess.run(['clang','-O2','-shared',*flags,str(lib/'signed_weight.c'),
                    '-lmpfr','-lgmp','-o',str(lib/'weights.dylib')],check=True)
    common=['--repo',repo,'--raw',raw,'--aligned',aligned,'--profiles',dst,'--oracle',lib]
    for script,out,params in [('wire_check.py','wire.json',common),('native_check.py','native.json',common),
                              ('boundary_check.py','boundary.json',['--profiles',dst])]:
        call(here/script,*params,'--out',work/out)
        assert digest(work/out)==digest(here/out),out
    print('Verified all ten profiles and the three independent review receipts.')


if __name__=='__main__':
    main()
