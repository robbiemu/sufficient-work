"""Fixed inputs and deterministic receipts for the boundary review."""
from hashlib import file_digest, sha256
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SEARCH = HERE.parents[1]
SUBJECT = SEARCH / 'seal-boundary'
CAPTURE = SUBJECT / 'capture'
PREVIOUS = SEARCH / 'decode-workload' / 'capture'
TEXT = SEARCH / 'aggregate-native' / 'capture'
LAYERS = (0, 13, 27)
OLD = (4096, 4097, *range(16384, 16400))
NEW = (*range(16439, 16455), *range(16567, 16583))
POSITIONS = OLD + NEW
KINDS = ('mass_1_over_40', 'RMS_value')
METHODS = ('cap8', 'quadratic', 'append_complete_blocks', 'whole_prefix_seven', 'raw_K')
ROUTE = dict(zip(LAYERS, (METHODS[0], METHODS[2], METHODS[1]), strict=True))
REV = 'c1899de289a04d12100db370d81485cdf75e47ca'
CAP_SHA = '1d75880afb69f848094363f57565158ab692f499b2847da0ef247bfc4a5aa0a7'
OLD_SHA = '8b16d2e291fb81ec6e10e9b795b9ab45882dd073ce3962b88758b3e58aff5913'
REG_SHA = '5dccce010d2e2d347737124cf267de8a2a6c6b070aa0d399abdba7ef27f8012e'


def digest(data):
    return sha256(data).hexdigest()


def file_hash(path):
    with Path(path).open('rb') as source:
        return file_digest(source, 'sha256').hexdigest()


def read(path):
    return json.loads(Path(path).read_bytes())


def write(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + '\n')


def arrays(layer, prior=False):
    assert __debug__ and layer in LAYERS
    folder, seal, pos = (PREVIOUS, OLD_SHA, OLD) if prior else (CAPTURE, CAP_SHA, POSITIONS)
    manifest = folder / 'manifest.json'
    assert file_hash(manifest) == seal
    name = f'layer-{layer:02}.npz'
    entry = read(manifest)['captures'][name]
    path = folder / name
    assert file_hash(path) == entry['file_sha256'] and path.stat().st_size == entry['bytes']
    shapes = dict(query_positions=(len(pos),), query_words=(len(pos), 2, 128),
                  key_words=(pos[-1]+1, 128), value_words=(pos[-1]+1, 128))
    with np.load(path, allow_pickle=False) as source:
        assert set(source.files) == set(shapes) == set(entry['arrays'])
        data = {k: source[k] for k in shapes}
    for k, a in data.items():
        desc = entry['arrays'][k]
        assert a.shape == shapes[k] == tuple(desc['shape']) and str(a.dtype) == desc['dtype']
        assert a.dtype.str == ('<u4' if k == 'query_positions' else '<u2')
        assert a.flags.c_contiguous and digest(a.tobytes()) == desc['sha256']
        if k != 'query_positions':
            assert not np.any((a & 0x7f80) == 0x7f80)
    assert tuple(data['query_positions']) == pos
    return data
