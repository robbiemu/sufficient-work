"""Clean replay and a separate check of each input and decision. Standard library only."""
from collections import Counter
import gzip
from hashlib import sha256
import json
from math import ldexp
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
X = HERE.parents[1]
ROOT = X.parents[1]
SOURCE = X / 'cutoff/lean'
LEAN = ['lake', 'env', 'lean', '-j1', '-DwarningAsError=true']
PIN = 'bef0215e7d96bf55e3643e37533dc3850e840398c53b70e85232001fb227bfa9'


def verify_manifest(p, root):
    for entry in p.read_text().splitlines():
        digest, name = entry.split('  ')
        assert sha256((root / name).read_bytes()).hexdigest() == digest, name


def build():
    assert sha256((SOURCE / 'SHA256SUMS').read_bytes()).hexdigest() == PIN
    verify_manifest(SOURCE / 'SHA256SUMS', SOURCE)
    verify_manifest(HERE / 'inputs.sha256', ROOT)
    result = subprocess.run(['bash', str(SOURCE / 'verify.sh')], cwd=ROOT, text=True,
                            capture_output=True)
    if result.returncode:
        raise RuntimeError(result.stdout + result.stderr)
    tmp = Path(result.stderr.splitlines()[0].removeprefix('Local build directory retained at '))
    assert tmp.is_dir() and tmp.parent == Path('/private/tmp') and tmp.name.startswith('tc-angle.')
    print(f'Clean build retained at {tmp}', file=sys.stderr)
    lines = result.stdout.splitlines()
    assert 'version 4.36.0,' in lines[0] and '611c117bfaf7b7ae1cfcf246ce6fba31e8f509e9' in lines[0]
    assert lines[-11:] == (SOURCE / 'verified.txt').read_text().splitlines()[-11:]
    names = []
    for path in sorted(SOURCE.rglob('*.lean')) + [SOURCE / 'lean-toolchain', SOURCE / 'lakefile.toml']:
        assert (tmp / path.relative_to(SOURCE)).read_bytes() == path.read_bytes()
        names.extend(re.findall(r'^theorem (\w+)', path.read_text(), re.M))
    assert len(names) == len(set(names)) == 16
    source = (HERE / 'Checks.lean').read_text() + ''.join(
        f'\n#print axioms AngleGate.{name}' for name in names)
    out = subprocess.run(LEAN + ['--stdin'], cwd=tmp, input=source + '\n',
                         text=True, check=True, stdout=subprocess.PIPE).stdout
    assert len(out.splitlines()) == 20
    for line in out.splitlines():
        assert line.endswith(('does not depend on any axioms', '[propext, Quot.sound]',
                              '[propext, Classical.choice, Quot.sound]')), line
    print('Lean 4.36.0 clean build, 16 public theorems and 4 boundary checks passed')
    print(*lines[-4:], sep='\n')
    return tmp


def panels():
    for title in ('challenge', 'easy', 'hellaswag', 'openbook'):
        for j in range(8):
            for loss in ('letter', 'text'):
                yield 'primary', 'grams', f'{title}{j}-{loss}', 6
    families = ('common', 'quartz', 'wiki', 'program')
    for tag, layers in (('70', 6), ('160', 12)):
        for task in families:
            yield 'extra', 'transfer', f'{tag}-{task}0', layers
    for tag, layers in (('70', 6), ('160', 12)):
        for task in ('bool', 'math', 'extract', 'same'):
            yield 'paired', 'fresh', f'{tag}-{task}-reference-reference', layers
        for j in (1, 2, 3):
            for task in families:
                yield 'paired', 'transfer', f'{tag}-{task}{j}', layers


def pair(block, i):
    # Packed upper triangle in row order. Only the i and 64 principal pair is needed.
    def entry(row, col):
        value = ldexp(block[row * (135 - row) // 2 + col], 192)
        assert value.is_integer()
        return int(value)
    a, d, q = entry(i, 64), entry(i, i), entry(64, 64)
    assert d >= 0 and q >= 0 and a*a <= d*q
    return a, d, q


def rows():
    for group, folder, name, layers in panels():
        path = X / 'selection' / folder / (name + '.json.gz')
        obj = json.loads(gzip.decompress(path.read_bytes()))
        if group == 'primary':
            assert obj['stop'] is None and name == obj['key'] + '-' + obj['loss']
        else:
            assert name.removesuffix('-reference-reference') == obj['model'] + '-' + obj['key']
        assert obj['ids'] == list(range(68))
        blocks = dict(zip(obj['groups'], obj['grams'], strict=True))
        assert len(blocks) == len(obj['grams']) == 3 + 2*layers
        assert all(len(b) == 2346 for b in blocks.values())
        # A named partition in order of access, ending with layer zero and embedding.
        steps = [['head']] + [[f'attn{j}', f'mlp{j}'] for j in reversed(range(layers))]
        steps[1].append('final')
        steps[-1].append('embedding')
        assert {key for step in steps for key in step} == blocks.keys()
        for i in range(64):
            data = {key: pair(b, i) for key, b in blocks.items()}
            a, d, q = map(sum, zip(*data.values()))
            assert d > 0 and q > 0 and a*a <= d*q
            report = []
            unseen = set(blocks)
            for step in steps[:-1]:
                unseen.difference_update(step)
                z, r, v = map(sum, zip(*(data[k] for k in unseen)))
                assert 0 < r < d and 0 < v < q and z*z <= r*v
                assert (a-z)**2 <= (d-r)*(q-v)
                report.append((a-z, d-r, v))
            yield group, (16, q, a, d), report


def oracle(spec, report):
    b, t, a, d = spec
    truth = a > 0 and b*a*a > t*d
    for j, (e, f, v) in enumerate(report, start=1):
        budget = t - b*v
        if budget >= 0 and (e <= 0 or b*e*e <= budget*f):
            assert not truth
            return 'false false ' + str(j)
    return str(truth).lower() + ' true ' + str(len(report))


def check_replies(tmp):
    counts = Counter()
    with tempfile.TemporaryFile(mode='w+t', dir=tmp) as stream, (tmp / 'reply.txt').open() as replies:
        subprocess.run(['python3.11', '-B', str(SOURCE / 'cases.py'), 'emit'], check=True, stdout=stream)
        stream.seek(0)
        for answer in ('F1', 'P1', 'P1', 'P0', 'F1', 'Y1', 'P1', 'F2', 'F1', 'F1', 'F1', 'Y1'):
            next(stream)
            expected = {'F': 'false false ', 'P': 'false true ', 'Y': 'true true '}[answer[0]]
            assert next(replies).strip() == expected + answer[1]
        for (group, spec, report), line, actual in zip(rows(), stream, replies, strict=True):
            assert tuple(map(int, line.split())) == (*spec, *(x for triple in report for x in triple))
            assert actual.strip() == oracle(spec, report)
            value, paid, visited = actual.split()
            counts.update(rows=1, stages=len(report), visited=int(visited), saved=paid == 'false',
                          positive=value == 'true', resumed=int(visited)-1 + (paid == 'true'))
            counts[group] += 1
    assert counts == dict(primary=4096, extra=512, paired=2048, rows=6656, stages=47616,
                          visited=33772, saved=5576, positive=912, resumed=28196)
    print('Independent packed-Gram reconstruction', dict(counts))


def bad_input(tmp):
    for row, error in [('16 16 4 1 0 1 0', 'invalid Gram'),
                       ('16 16 1 1 1 1 0 0 1 0', 'invalid Gram'),
                       ('16 16 1 1 1 1', 'incomplete triple'),
                       ('16 16 1 0', 'invalid target')]:
        p = subprocess.run(LEAN + ['--run', 'Replay.lean'], cwd=tmp, input=row + '\n',
                           text=True, capture_output=True)
        assert p.returncode and error in p.stderr and not p.stdout
    print('Replay blocked 4 malformed fixtures, including an invalid report after a logical stop')


if __name__ == '__main__':
    assert __debug__
    os.environ.update(TMPDIR='/private/tmp', LEAN_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
                      VECLIB_MAXIMUM_THREADS='1', OMP_NUM_THREADS='1')
    scratch = build()
    check_replies(scratch)
    bad_input(scratch)
