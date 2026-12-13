"""Check the public wrapper's actual complete native run and quantify nondeterministic allocation samples separately."""
import argparse
import filecmp
from pathlib import Path

from boundary_common import CAP_SHA, HERE, LAYERS, NEW, SUBJECT, file_hash, read, write

FIXED_WRAPPER='f301c9e73ca51f28b32723995d81f63822e1c84dc009dedfade1f9184018241d'


def check(output):
    assert file_hash(SUBJECT/'reproduce.sh')==FIXED_WRAPPER
    capture=output/'capture'
    native_names=['manifest.json','input-ids.npy',*(f'layer-{l:02}.npz' for l in LAYERS)]
    capture_sha={n:file_hash(capture/n) for n in native_names}
    assert capture_sha=={n:file_hash(SUBJECT/'capture'/n) for n in native_names}
    assert all(filecmp.cmp(capture/n,SUBJECT/'capture'/n,shallow=False) for n in native_names)
    assert capture_sha['manifest.json']==CAP_SHA
    fixed=['overlap.json','calls.csv','lifecycle.csv','cumulative.csv','resources.csv','summary.json','boundaries.json','build-ledgers.json']
    deterministic={n:file_hash(output/n) for n in fixed}
    folder=SUBJECT/'results'
    deterministic_files=sorted(p.relative_to(SUBJECT) for p in folder.rglob('*') if p.is_file() and p.name!='allocations.json')
    assert all(deterministic[n]==file_hash(SUBJECT/n) for n in fixed)
    assert all(filecmp.cmp(output/n,SUBJECT/n,shallow=False) for n in fixed)
    for relative in deterministic_files:
        assert filecmp.cmp(output/relative,SUBJECT/relative,shallow=False),relative
    physical=[]
    for layer in LAYERS:
        loc=output/'results'/f'layer-{layer:02}'/'full'
        book=read(loc/'writer.json')
        for pos,claim in zip(NEW,book['whole_prefixes'],strict=True):
            p=loc/f'whole-{pos}.kz'
            assert claim['position']==pos and file_hash(p)==claim['winner']['frame_sha256']
            assert p.stat().st_size==claim['winner']['frame_B']
            physical.append(p.stat().st_size)
    assert len(physical)==96 and sum(physical)==271308160
    samples={}
    for layer in LAYERS:
        path=Path('results')/f'layer-{layer:02}'/'fine'/'allocations.json'
        old,current=read(SUBJECT/path),read(output/path)
        assert set(old)==set(current) and len(old)==12
        changes={}
        for name,now in current.items():
            before=old[name]
            assert set(now)==set(before)=={'traced_live_B','traced_peak_B'}
            assert 0<=now['traced_live_B']<=now['traced_peak_B']
            if now!=before:
                changes[name]={k:now[k]-before[k] for k in before}
        samples[str(layer)]=dict(measured_sections=len(current),different_sections=len(changes),observed_differences_B=changes)
    return dict(corrected_wrapper_sha256=FIXED_WRAPPER,checked_author_outer_tables=deterministic,
        returned_native_capture_files=capture_sha,deterministic_result_files_compared=len(deterministic_files),
        verified_individual_whole_files=len(physical),verified_whole_original_frame_B=sum(physical),
        original_capture_matched_in_corrected_public_command=True,observed_allocation_samples=samples)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('subject_run',type=Path,help='Completed output of the corrected subject reproduce.sh with SNAPSHOT set')
    p.add_argument('--output',type=Path,default=HERE/'entry-replay.json')
    p.add_argument('--compare',type=Path,help='Compare deterministic receipt fields with a prior review run')
    a=p.parse_args()
    result=check(a.subject_run)
    if a.compare:
        reference=read(a.compare)
        assert set(reference)==set(result)
        assert all(result[k]==v for k,v in reference.items() if k!='observed_allocation_samples')
    write(a.output,result)
