"""Exercise the original and corrected publication wrappers against a disposable, symlinked interpreter."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import subprocess
import tempfile
import venv

from boundary_common import HERE, SUBJECT, file_hash, write

OLD_HASH='3bbfdd73269da08d1e82cc3c7333c99cab81e642663a89eb2f844624233fc6ff'
MODULE='boundary_review_virtualenv_marker'


def invoke(stored, work, py, env):
    # Only the model capture call is reached. Its deliberate exit distinguishes a successful import from a fallback interpreter.
    work.mkdir()
    script=work/'reproduce.sh'
    script.write_bytes(stored.read_bytes())
    capture=work/'capture_boundary.py'
    capture.write_text(f'import {MODULE}\nprint({MODULE}.VALUE,flush=True)\nraise SystemExit(37)\n')
    listing=f'{sha256(capture.read_bytes()).hexdigest()}  capture_boundary.py\n'
    (work/'policy.sha256').write_text(listing)
    (work/'dependencies.sha256').write_text(listing)
    out=work/'new-output'
    run=subprocess.run(['sh',str(script),str(out)],cwd=work,env={**env,'PY':str(py),'SNAPSHOT':str(work)},
                       text=True,capture_output=True,check=False)
    return run,(out/'capture'/'execution.log').read_text()


def test():
    old=SUBJECT/'archive'/'wrapper-initial'/'reproduce.sh'
    assert file_hash(old)==OLD_HASH
    env={**os.environ,'PYTHONNOUSERSITE':'1','PYTHONPATH':'','PYTHONDONTWRITEBYTECODE':'1'}
    with tempfile.TemporaryDirectory(prefix='native-wrapper-regression-') as tmp:
        root=Path(tmp)
        venv.EnvBuilder(with_pip=False,symlinks=True).create(root/'venv')
        python=root/'venv'/'bin'/'python'
        assert python.is_symlink() and python.resolve()!=python
        site=Path(subprocess.check_output([str(python),'-I','-c','import sysconfig;print(sysconfig.get_path("purelib"))'],env=env,text=True).strip())
        assert site.is_relative_to(root/'venv')
        (site/f'{MODULE}.py').write_text('VALUE="isolated environment selected"\n')
        before,log_before=invoke(old,root/'before',python,env)
        after,log_after=invoke(SUBJECT/'reproduce.sh',root/'after',python,env)
        assert before.returncode==1 and f"No module named '{MODULE}'" in before.stderr and not log_before
        assert after.returncode==37 and log_after.strip()=='isolated environment selected'
        return dict(historical_wrapper_sha256=file_hash(old),corrected_wrapper_sha256=file_hash(SUBJECT/'reproduce.sh'),
            original_return_code=before.returncode,original_virtualenv_only_module_imported=False,
            corrected_return_code=after.returncode,corrected_virtualenv_only_module_imported=True,
            expected_controlled_exit_after_successful_capture_import=37)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=HERE/'wrapper-regression.json')
    a=p.parse_args()
    write(a.output,test())
