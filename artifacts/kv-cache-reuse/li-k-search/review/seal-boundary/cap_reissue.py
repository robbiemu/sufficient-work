"""File-restricted independent 8-bit reader, followed by an original-word observer over each new causal prefix."""
import argparse
from fractions import Fraction
from pathlib import Path
import sys
import tempfile

import numpy as np

from boundary_common import CAP_SHA, HERE, KINDS, LAYERS, NEW, POSITIONS, SUBJECT, arrays, digest, read, write
from address import open_lists

sys.path.insert(0,str(HERE.parent/'finer-cap'))
from decision_review import cold
from archive_review import decoded_words, grid
from arithmetic import ExpFloors, ids_digest, scalar_norms
from reader import Observer


def run(layer):
    folder = SUBJECT/'results'/f'layer-{layer:02}'/'fine'
    report = read(folder/'receipt.json')
    wire = (folder/'addresses.zstreams').read_bytes()
    src = arrays(layer)
    results = []
    with tempfile.TemporaryDirectory(prefix='boundary-cap-review-') as tmp:
        home = Path(tmp)
        (home/'frames.bin').symlink_to(folder/'cap8-frames.bin')
        for g in (127,128,129):
            for kind in ('root','ends'):
                (home/f'{kind}-{g:03}.bin').symlink_to(folder/f'cap8-{kind}-{g}.bin')
        all_norms = (folder/'norms.bin').read_bytes()
        for pos,call in zip(NEW,report['calls'],strict=True):
            n,g = pos+1,(pos+1-64)//128
            pool = 128*g
            assert (call['position'],call['rows'],call['fine_blocks'],call['tail_rows']) == (pos,n,g,n-pool)
            q = src['query_words'][POSITIONS.index(pos)].copy()
            for k, filename in (('key_words','causal_K'),('value_words','causal_V')):
                (home/filename).write_bytes(src[k][:n].tobytes())
            (home/'norms.bin').write_bytes(all_norms[:2*pool])
            # Both cold calls finish before the reviewer grants its observer access to original arrays.
            made = [cold(home,kind,n,q) for kind in KINDS]
            keys,values = src['key_words'][:n],src['value_words'][:n]
            kg,qg = grid(keys),grid(q)
            observer = Observer(keys,decoded_words(q,qg),qg,kg,values,ExpFloors(kg+qg))
            codes, original_norms, divisor = scalar_norms(values)
            assert codes[:pool].tobytes() == (home/'norms.bin').read_bytes()
            cases=[]
            for kind,(fields,common,orders,outputs,upper,norm) in zip(KINDS,made,strict=True):
                expect = next(r for r in call['decisions'] if (r['method'],r['criterion']) == ('cap8',kind))
                for k,v in fields.items():
                    assert expect[k] == v,(pos,k)
                assert expect['common_scratch']['named_common_buffers_B'] == common
                assert sum(common.values()) == expect['common_scratch']['sum_named_common_buffers_B']
                actual = open_lists(expect,wire,n)
                assert all(actual[k] == list(v) for k,v in orders.items())
                assert fields['opening']['actual_max_dot'] == observer.maximum.tolist() and np.all(upper >= observer.dots[:pool])
                dense = expect['dense_support_check']
                slack = upper-observer.dots[:pool]
                assert dense == dict(checked_original_dots=int(upper.size),upper_equals_exact=int(np.count_nonzero(slack==0)),
                    minimum_slack_grid_units=int(slack.min()),maximum_slack_grid_units=int(slack.max()),
                    exact_pool_dots_sha256=digest(observer.dots[:pool].astype('<i8').tobytes()),support_dots_sha256=digest(upper.tobytes()),
                    found_maxima_equal_dense=True)
                if kind == KINDS[1]:
                    assert np.array_equal(norm,original_norms) and fields['norm_common_divisor'] == divisor
                heads = []
                for h,(ids,words,result) in enumerate(outputs):
                    head = expect['heads'][h]
                    assert all(head[k] == v for k,v in result.items())
                    missed,rms = observer.original(h,ids,words)
                    assert head['dense_omitted_upper_ticks'] == missed <= result['unopened_upper_ticks']
                    assert rms <= head['dense_original_RMS_error_upper_times_1e8']
                    assert result['retained_lower_ticks'] == sum(map(int,observer.lo[ids,h]))
                    assert words.tobytes().hex() == head['FP32_words_little_endian_hex']
                    if kind == KINDS[1]:
                        omit = np.ones(n,dtype=bool)
                        omit[ids] = False
                        weight = int(observer.hi[omit,h].astype(object) @ norm[omit].astype(object))
                        assert weight == head['dense_omitted_upper_weight_times_norm'] <= result['unopened_upper_weight_times_norm']
                        assert rms <= 5_000_000
                    else:
                        assert 39*missed <= result['retained_lower_ticks']
                    heads.append(dict(checkpoints=1+result['additional_K_probes'],retained=len(ids),
                        order_sha256=ids_digest(ids),FP32_sha256=digest(words.tobytes()),original_RMS_upper_x1e8=rms,
                        ordinary_fraction=str(Fraction(missed,missed+result['retained_lower_ticks']))))
                cases.append(dict(criterion=kind,cold_B=fields['cold_B'],K_rows=fields['bought_original_K_rows'],
                    V_rows=fields['bought_original_V_rows'],original_port_cache_B=fields['source_port_cache_payload_B'],
                    common_scratch_B=sum(common.values()),heads=heads))
            results.append(dict(position=pos,maximum=observer.maximum.tolist(),checked_8bit_supports=upper.size,
                                supports=digest(upper.tobytes()),cases=cases))
            ExpFloors.factor.cache_clear()
            print(f'Independent 8-bit file ports and observer checked at layer {layer} position {pos}',flush=True)
    return dict(layer=layer,capture_sha256=CAP_SHA,calls=results)


if __name__ == '__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('layer',type=int,choices=LAYERS)
    p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    write(a.output,run(a.layer))
