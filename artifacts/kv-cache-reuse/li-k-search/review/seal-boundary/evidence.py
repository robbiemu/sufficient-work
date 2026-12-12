"""Pin the author revision and the transitive research premises. All output paths are repository-root relative."""
import argparse
from pathlib import Path
from boundary_common import CAP_SHA,HERE,REG_SHA,SEARCH,SUBJECT,file_hash,read

REPO=HERE.parents[4]
AUTHOR='7508784ed50cc88f0a0492e59e1867b89ac2202d7486aa19aedb986adb6d951e'
INITIAL_AUTHOR='ea60dc0f0c63bfef502cfb3640c27fbc06f388a0443ce6c4f69bf24759598edf'
PINNED={
    'seal-boundary/SHA256SUMS':AUTHOR,
    'seal-boundary/archive/wrapper-initial/SHA256SUMS':INITIAL_AUTHOR,
    'seal-boundary/archive/wrapper-initial/reproduce.sh':'3bbfdd73269da08d1e82cc3c7333c99cab81e642663a89eb2f844624233fc6ff',
    'seal-boundary/reproduce.sh':'f301c9e73ca51f28b32723995d81f63822e1c84dc009dedfade1f9184018241d',
    'seal-boundary/registration.json':REG_SHA,
    'seal-boundary/policy.sha256':'639733edf66cb177baa5219bc9b84e11c9ee6e9089131bd8bfd3e6251e6cd2c8',
    'seal-boundary/dependencies.sha256':'a44198e0c7d07c1ec42c8b520319f750c2db6fd1f1838c37c7a6f190da7cdd14',
    'seal-boundary/capture.sha256':'ba28287e32f25d20dd82c62499d79aa7c4400b373ab1c05208d0348af28a2693',
    'seal-boundary/capture/manifest.json':CAP_SHA,
    'seal-boundary/evidence.sha256':'d917d6c1c30ed81b8a09f2e5183bc4069ecd7e1ae7417deff1a545eb5f4dddf1',
    'seal-boundary/overlap.json':'b26f8afdf6110da71762faa281dd92703319ec08e6a622063254ef884b089bca',
    'seal-boundary/summary.json':'b1d28b9995c29627bd5f1df963f6d7008ef7fcd90ad27b2883a3950ceeb769f9',
    'seal-boundary/frame_bundle.py':'50cd08529d0e8c7db686817905d5e3968774603731e8e48ee00f7c5a0a60e7b3',
    'review/finer-cap/SHA256SUMS':'c62e6599bc706263380a0cb2eaea73cc98decf16b3b5007be917dfc1ebdfa2f5',
    'review/append-fine/SHA256SUMS':'a2c0b28a2a539b38834b8b017ad308a24e081935f89d64bb818a7da6556e4bbf',
    'review/decode-workload/SHA256SUMS':'66397108b341a7e9db4f1a30605d7318a8f22f0d1be2e90cefd66e2b2c69e21e',
}


def inputs():
    assert __debug__
    paths={}
    def add(path,expected=None):
        path=path.resolve()
        assert path.is_relative_to(REPO) and not path.is_relative_to(HERE)
        if path not in paths:
            paths[path]=file_hash(path)
        assert expected is None or expected==paths[path],path
    def manifest(path,base):
        add(path)
        names=set()
        for row in path.read_text().splitlines():
            value,name=row.split('  ',1)
            assert name not in names and len(value)==64
            names.add(name)
            add(base/name,value)
        return len(names)
    for name,h in PINNED.items():
        add(SEARCH/name,h)
    counts={k:manifest(SUBJECT/k,SUBJECT) for k in ('SHA256SUMS','evidence.sha256','capture.sha256','policy.sha256','dependencies.sha256')}
    assert counts=={'SHA256SUMS':157,'evidence.sha256':146,'capture.sha256':5,'policy.sha256':10,'dependencies.sha256':92}
    archive=SUBJECT/'archive'/'wrapper-initial'
    def listed(path):
        return {name:sha for sha,name in (line.split('  ',1) for line in path.read_text().splitlines())}
    earlier=listed(archive/'SHA256SUMS')
    current=listed(SUBJECT/'SHA256SUMS')
    assert len(earlier)==152 and not set(earlier)-set(current)
    changed={name for name in earlier if earlier[name]!=current[name]}
    assert changed=={'reproduce.sh','README.md'}
    assert set(current)-set(earlier)=={'wrapper-check.json',*(f'archive/wrapper-initial/{name}' for name in ('README.md','reproduce.sh','SHA256SUMS','failure.log'))}
    for name,sha in earlier.items():
        add((archive if name in changed else SUBJECT)/name,sha)
    for name in ('finer-cap','append-fine','decode-workload'):
        older=HERE.parent/name
        for m in ('inputs.sha256','SHA256SUMS'):
            manifest(older/m,REPO)
    for name in ('AGENTS.md','CONTRIBUTING.md'):
        add(REPO/name)
    for directory,names in (
        ('review/decode-workload',('decisions.py','native.py','sources.py')),
        ('review/aggregate-mass',('arithmetic.py','reader.py','panel_check.py')),
        ('review/small-scratch',('bounds.py','panel.py','traffic.py')),
        ('review/root-aggregate-controls',('full_key_codecs.py',)),
        ('local-envelope',('all_keys.py','closure.py','replay.py','geometry.py','adaptive_closure.py','progressive.py')),
        ('norm-sampling',('weights.py',)),('finer-cap',('heterogeneous.csv',))):
        for name in names:
            add(SEARCH/directory/name)
    m,reg=read(SUBJECT/'capture'/'manifest.json'),read(SUBJECT/'registration.json')
    assert reg['registered_at_utc']=='2026-12-12T10:26:07.901202+00:00'
    assert m['registration_sha256']==REG_SHA
    assert reg['policy_sha256']==PINNED['seal-boundary/policy.sha256'] and reg['dependencies_sha256']==PINNED['seal-boundary/dependencies.sha256']
    assert set(reg['old_smoke_sha256'])=={'fine','full'}
    assert all(file_hash(SUBJECT/f'smoke-{n}.json')==h for n,h in reg['old_smoke_sha256'].items())
    return ''.join(f'{h}  {p.relative_to(REPO).as_posix()}\n' for p,h in sorted(paths.items()))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    a.output.write_text(inputs())
