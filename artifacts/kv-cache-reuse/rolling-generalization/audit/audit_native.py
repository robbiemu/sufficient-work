"""Exercise archived streaming readers on a frozen receipt, with an independent complete value tape."""
import argparse
from collections import Counter
from decimal import Decimal, localcontext
import gzip
from hashlib import file_digest, sha256
import json
from pathlib import Path
import os
import struct
import sys
import zlib

sys.dont_write_bytecode = True
for variable in ('OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[variable] = '1'
import numpy as np


T = 128
D = Decimal
ZERO = D(0)
WRITER = '57d92864a54d64185f29349df3547bbc98d3e1357ac6284597de70a84d163867'
FREEZE = 'c3ef534fc8033d6fe04f1911cf248d9dcb48d1437a748bc1c5c9f0b992fff162'


def digest(path):
    with path.open('rb') as f:
        return file_digest(f, 'sha256').hexdigest()


def pad(x):
    return x + bytes(-len(x) % T)


def align(n):
    return ((n+T-1)//T)*T


def frame(data):
    zipped = zlib.compress(data, 1)
    if align(2+len(zipped)) < len(data):
        return pad(struct.pack('<H', len(zipped)) + zipped), 1
    return data, 0


def unframe(data, compressed):
    if not compressed:
        return bytes(data)
    n, = struct.unpack_from('<H', data)
    assert not any(data[n+2:])
    return zlib.decompress(data[2:n+2])


def split_size(header):
    widths = [(4,6,8,16)[(code >> shift) & 3] for code in header[:32] for shift in (0,2,4,6)]
    p = 32 + sum(256 if width == 16 else 68 for width in widths)
    s = sum(16*(width-4) for width in widths if width != 16)
    return p,s


def setup(repo, work):
    compact = repo/'artifacts/kv-cache-reuse/cross-layer-rolling'
    packet = compact.parent/'rolling-generalization'
    assert digest(packet/'freeze.json') == FREEZE and digest(packet/'replay.py') == WRITER
    assert all(digest(repo/path) == value for path,value in json.loads((packet/'freeze.json').read_bytes())['dependencies'].items())
    assert digest(compact/'review/verify_rolling.py') == '55c548687b1e5a72639ae82b2f8b8785c68dd5614af1786d45a71d412a30217a'
    sys.path[:0] = [str(compact/'compact/program'), str(compact/'review')]
    import rolling_replay
    rolling_replay.modules(repo, work)


class ActualComplete:
    """One persisted tagged-byte-offset index. Decode each selected physical representation on read."""

    def __init__(self, keys, old, tailk, tailv):
        import oracle_control
        self.keys, self.tailk, self.tailv = keys, tailk, tailv
        self.pool = old.pool
        self.payload = bytearray()
        self.prices, self.modes = [], []
        entries = []
        for left, right in zip(old.entries, old.entries[1:]):
            record = bytes(old.stream[left:right])
            p, s, joined = oracle_control.recode(record)
            a, ac = frame(record)
            b, bc = frame(p)
            c, cc = frame(s)
            d, dc = frame(joined)
            choices = [(a, ac<<2), (b+c, 1 | bc<<2 | cc<<3), (d, 2 | dc<<2)]
            blob, tag = min(choices, key=lambda v:len(v[0]))
            entries.append(len(self.payload) | tag)
            self.payload.extend(blob)
            self.modes.append(tag&3)
            self.prices.append([len(a),len(b),len(c),len(d)])
        entries.append(len(self.payload))
        self.dir = pad(struct.pack('<8sQQQ', b'AUDIT001', self.pool, T, 1) + np.asarray(entries, dtype='<u8').tobytes())
        self.vdir = len(self.dir)

    def begin(self):
        import check_mass_formats as fmt
        self.reader = fmt.DeflateReader(self.keys)
        assert struct.unpack_from('<8sQQQ', self.dir) == (b'AUDIT001',self.pool,T,1)
        self.indices = np.frombuffer(self.dir, dtype='<u8', offset=32, count=self.pool//T+1)
        self.tail_read, self.key_dir_extra, self.value_read = 0, 0, self.vdir
        self.before_retry = None

    def charge_retry_directories(self):
        self.before_retry = self.traffic()
        self.key_dir_extra += 2*self.reader.fixed
        self.value_read += self.vdir

    def key(self, i, j):
        import check_mass_formats as fmt
        from rolling_replay import decode
        if i >= self.pool:
            a = self.tailk[i-self.pool:j-self.pool]
            self.tail_read += a.nbytes
            return decode(a)
        hi, widths = self.reader.peek(i//T)
        return decode(self.reader.reveal(i//T, hi, widths, fmt.packed.REGIONS))

    def value(self, i, j):
        import coded_value_stream as stream
        from rolling_replay import decode
        from split_values import _decode
        if i >= self.pool:
            a = self.tailv[i-self.pool:j-self.pool]
            self.value_read += a.nbytes
            return decode(a)
        left, right = map(int, self.indices[i//T:i//T+2])
        tag = left % T
        data = memoryview(self.payload)[left & -T:right & -T]
        self.value_read += len(data)
        if tag&3 == 0:
            raw = unframe(data,tag&4)
            reader = stream.WireCache.__new__(stream.WireCache)
            reader.values,reader.offsets,reader.pool,reader.vread = raw,(0,len(raw)),T,0
            return reader.value(0,T)
        if tag&3 == 1:
            first = align(2+struct.unpack_from('<H',data)[0]) if tag&4 else align(split_size(data)[0])
            return _decode(unframe(data[:first],tag&4),unframe(data[first:],tag&8))
        assert tag&3 == 2
        joined = unframe(data,tag&4)
        prefix, suffix = split_size(joined)
        return _decode(pad(joined[:prefix]), pad(joined[prefix:prefix+suffix]))

    def traffic(self):
        r = self.reader
        return r.fixed+r.prefix+r.suffix+r.raw+self.tail_read+self.key_dir_extra, self.value_read


def words(values):
    return (np.asarray(values, dtype='<f4').view('<u4') >> 16).astype('<u2')


def number(value):
    return D.from_float(float(value))


def ceiling_half(x):
    h = np.asarray(x, dtype='<f2')
    return np.where(h.astype(float) < x, np.nextafter(h, np.float16(np.inf)), h).astype(float)


def direct_masks(weights, norms, tape, vwords, arms):
    """Use Decimal weights and exact-real budget arithmetic; all six require the group's unanimous vote."""
    import kv_cert_intervals as ci
    from rolling_replay import decode
    from verify_rolling import exact_caps, intunits
    from fractions import Fraction
    pages = tape.pool//T
    labels = list(arms)
    z = [sum(wh[tape.pool:]) for wh in weights]
    q = [sum(w*n for w,n in zip(wh[tape.pool:],norms[tape.pool:])) for wh in weights]
    masks = {arm:np.zeros(pages, dtype=bool) for arm in labels}
    used = {arm:[ZERO]*len(z) for arm in labels}
    closest = dict.fromkeys(labels, D('Infinity'))
    representative = {0, pages//2, pages-1}
    needs_rows = any(a.split('-')[0] != 'spectral' for a in labels)
    row_records = {kind:[None]*pages for kind in ('plain','centroid')} if needs_rows else {}
    caps = []
    for j in reversed(range(pages)):
        sl = slice(j*T, (j+1)*T)
        center, g, s, energy, fine = tape.get_fields(j)
        endpoints = {'spectral':None}
        if needs_rows or j in representative:
            raw, coarse, full = decode(vwords[sl]), tape.decode(j,True), tape.decode(j,False)
            diff = raw-coarse
            low = ci.down(ci.down(diff)-center)
            high = ci.up(ci.up(diff)-center)
            plain = ceiling_half(ci.distance_upper(raw,coarse))
            centered = ceiling_half(ci.norm_bounds(np.maximum(abs(low),abs(high)))[1])
            if needs_rows:
                endpoints['plain'] = list(map(number,plain))
                endpoints['centroid'] = list(map(number,centered))
                shared = energy.astype('<f2').tobytes()+fine.astype('<f2').tobytes()
                row_records['plain'][j] = shared+plain.astype('<f2').tobytes()
                row_records['centroid'][j] = shared+words(center).tobytes()+centered.astype('<f2').tobytes()
            if j in representative:
                evidence = exact_caps(raw,coarse,full,(center,g,s,energy,fine))
                denom,(v,c,m) = intunits(raw,coarse,center)
                for r, rad1, rad2 in zip(v-c,plain,centered):
                    assert Fraction(sum(r*r),denom**2) <= Fraction(float(rad1))**2
                    e = r-m
                    assert Fraction(sum(e*e),denom**2) <= Fraction(float(rad2))**2
                caps.append(dict(tile=j, **evidence))
        energy, fine = list(map(number,energy)), list(map(number,fine))
        charge = {kind:[] for kind in endpoints}
        full_errors, local, rolled = [], [], []
        for h, wh in enumerate(weights):
            a = wh[sl]
            mass = sum(a)
            tile_q = sum(w*l for w,l in zip(a,energy))
            z[h] += mass
            q[h] += tile_q
            local.append((mass*tile_q).sqrt())
            rolled.append((z[h]*q[h]).sqrt())
            mean = mass/T
            charge['spectral'].append(mass*number(g) + number(s)*sum((w-mean)**2 for w in a).sqrt())
            for kind in ('plain','centroid'):
                if needs_rows:
                    charge[kind].append(sum(w*e for w,e in zip(a,endpoints[kind])))
            full_errors.append(sum(w*e for w,e in zip(a,fine)))
        for arm in labels:
            kind, scope = arm.split('-')
            proposal = [prev+err for prev,err in zip(used[arm],charge[kind])]
            bound, scale = (proposal,rolled) if scope == 'rolling' else (charge[kind],local)
            worst = max(e/k for e,k in zip(bound,scale))
            skip = tape.suffix_bytes(j)>0 and worst <= D('0.049')
            masks[arm][j] = skip
            if tape.suffix_bytes(j)>0:
                closest[arm] = min(closest[arm],abs(worst-D('0.049')))
            used[arm] = proposal if skip else [prev+e for prev,e in zip(used[arm],full_errors)]
    metadata = {'spectral':sha256(tape._metadata).hexdigest()}
    metadata.update({kind:sha256(b''.join(seq)).hexdigest() for kind,seq in row_records.items()})
    return masks, {a:float(v) for a,v in closest.items()}, caps, metadata


def emit_from_mask(q, kw, vw, tape, mask, use_center):
    import kv_cert_intervals as ci
    import rolling_replay as rolling
    tail = rolling.decode(vw[tape.pool:])
    tailk = rolling.decode(kw[tape.pool:])
    shift = ci.scores(q,tailk)[1].max(axis=1,keepdims=True)
    lo,_ = rolling.weight_interval(q,tailk,shift)
    num = lo@tail
    den = lo.sum(axis=1)
    for j in reversed(range(len(mask))):
        lo,_ = rolling.weight_interval(q,rolling.decode(kw[j*T:(j+1)*T]),shift)
        point = lo@tape.decode(j,bool(mask[j]))
        mass = lo.sum(axis=1)
        if mask[j] and use_center:
            point += mass[:,None]*tape.get_fields(j)[0]
        num += point
        den += mass
    return num/den[:,None]


def dense_checks(weights, vwords, norms, outputs):
    """Compute one original-value target in Decimal, then compare each exact emitted binary64 vector."""
    from rolling_replay import decode
    vp = np.empty(65536, dtype=object)
    words_used = np.unique(vwords)
    vp[words_used] = [number(x) for x in decode(words_used)]
    result = {name:[] for name in outputs}
    for h, wh in enumerate(weights):
        target = np.full(128, ZERO, dtype=object)
        for start in range(0,len(wh),256):
            tile = slice(start,start+256)
            target += np.asarray(wh[tile],dtype=object) @ vp[vwords[tile]]
        m = sum(wh)
        q = sum(w*n for w,n in zip(wh,norms))
        for arm, out in outputs.items():
            squared = sum((n-m*number(o))**2 for n,o in zip(target,out[h]))
            ratio = (squared/(m*q)).sqrt() if q>0 else ZERO if squared==0 else D('Infinity')
            result[arm].append(float(ratio))
    return result


def produce(repo, work, case, ledger, layer, group, offset):
    setup(repo, work)
    import coded_value_stream as stream
    import check_mass_formats as fmt
    import rolling_replay as rolling
    from split_values import SplitValues
    from growing_wire import Values
    from verify_rolling import actual_score_weights, bfnorms
    manifest = json.loads((case/'manifest.json').read_bytes())
    with gzip.open(ledger) as f:
        receipt = json.load(f)
    assert receipt['source_sha256'] == WRITER
    assert receipt['case'] == manifest['id'] and receipt['manifest_sha256'] == digest(case/'manifest.json')
    fn = f'layer_{layer:02d}.npz'
    assert digest(case/fn) == receipt['capture_sha256'] == manifest['layer_file_sha256'][fn]
    with np.load(case/fn) as arc:
        pos = arc['query_positions']
        assert pos.tolist() == manifest['query_positions'] == receipt['query_positions']
        vals = {}
        for key in ('q','k','v'):
            x = arc[key]
            assert x.dtype == np.dtype('<u2') and sha256(x.tobytes()).hexdigest() == manifest['operand_sha256_le_u16'][str(layer)][key]
            vals[key] = x
        share = vals['q'].shape[1] // vals['k'].shape[1]
        assert share == receipt['sharing_heads'] and vals['k'].shape[1] == receipt['groups']
        qword = vals['q'][offset,group*share:(group+1)*share].copy()
        n = int(pos[offset])+1
        kw,vw = [vals[name][:n,group].copy() for name in ('k','v')]
        del vals,x
    row, = [r for r in receipt['rows'] if (r['offset'],r['group'])==(offset,group)]
    wire, = [r for r in receipt['wire'] if r['group']==group]
    pages = (n-64)//T
    pool = pages*T
    kk = fmt.DeflateCache()
    tape = SplitValues(.049,compress=True)
    old = Values(.049)
    for start in range(0,pool,9*T):
        ix = slice(start,min(start+9*T,pool))
        kk.append(kw[ix])
        tape.append(vw[ix])
        old.append(vw[ix])
    keymeta = fmt.DeflateReader(kk)
    kprices = np.diff(keymeta.entries.astype('u8')>>16).tolist()
    assert kprices == wire['keys'][:pages]
    complete = ActualComplete(kk,old,kw[pool:],vw[pool:])
    assert complete.prices == wire['values'][:pages]
    complete.begin()
    for j, (_, pre, ref, _) in enumerate(complete.prices):
        assert (pre,ref) == (tape.prefix_bytes(j), tape.suffix_bytes(j))
        assert np.array_equal(complete.value(j*T,(j+1)*T).view('u8'),tape.decode(j,False).view('u8'))
        assert np.array_equal(complete.key(j*T,(j+1)*T),rolling.decode(kw[j*T:(j+1)*T]))
    Q = rolling.decode(qword)
    keep = row['arms']['spectral-rolling']
    fullrow = row['arms']['complete']
    mixed, mu, mask, kr, vr, mr = rolling.rolling(Q,fmt.DeflateReader(kk),rolling.decode(kw[pool:]),rolling.decode(vw[pool:]),tape)
    assert np.packbits(mask,bitorder='little').tobytes().hex() == keep['mask_hex']
    assert (kr,vr,mr) == tuple(keep['bill'][k] for k in ('key_read','value_read','certificate_read'))
    full,fu,retried,_ = stream.decision(Q,complete,n,.049)
    assert not retried and complete.traffic() == tuple(fullrow['bill'][k] for k in ('key_read','value_read'))
    outputs = {'spectral-rolling':mixed, 'complete':full}
    for name,out in outputs.items():
        assert sha256(out.astype('<f8').tobytes()).hexdigest() == row['arms'][name]['output_sha256'], (name,case.name,layer,group,offset)
    assert mu.tolist() == keep['bound']
    complete_bound_gap = max(abs(a-b) for a,b in zip(fu,fullrow['bound']))
    assert complete_bound_gap <= 5e-15
    with localcontext() as context:
        context.prec = 55
        weights = actual_score_weights(qword,kw)
        norms = bfnorms(vw)
        masks, closest, caps, metadata = direct_masks(weights,norms,tape,vw,receipt['arms'])
        assert all(np.packbits(v,bitorder='little').tobytes().hex() == row['arms'][k]['mask_hex'] for k,v in masks.items())
        if pages == len(wire['keys']):
            assert metadata == wire['certificate_sha256']
        for arm, selected in masks.items():
            if arm not in outputs:
                outputs[arm] = emit_from_mask(Q,kw,vw,tape,selected,not arm.startswith('plain-'))
                assert sha256(outputs[arm].astype('<f8').tobytes()).hexdigest() == row['arms'][arm]['output_sha256']
        observed = dense_checks(weights,vw,norms,outputs)
    for name,errors in observed.items():
        assert len(errors) == share and all(0 <= e <= b <= .05 for e,b in zip(errors,row['arms'][name]['bound']))
    return dict(case=manifest['id'], layer=layer, group=group, sharing_heads=share, offset=offset, phase=row['phase'],
                visible=n, sealed_tiles=pages, source_sha256=WRITER, archive_sha256=digest(case/fn),
                ledger_sha256=digest(ledger), physical_complete_mode_counts=dict(Counter(complete.modes)),
                key_read_B=kr, mixed_value_read_B=vr, mixed_certificate_read_B=mr, complete_value_read_B=complete.traffic()[1],
                complete_stream_vs_frozen_bound_max_difference=complete_bound_gap,
                compared_full_metadata_hashes=(metadata if pages == len(wire['keys']) else {}),
                exact_integer_dot_decimal_precision=55, exact_rational_tile_caps=caps,
                exact_weight_masks={k:dict(omitted_tiles=int(m.sum()),minimum_absolute_gate_margin=closest[k]) for k,m in masks.items()},
                outputs={name:dict(sha256=row['arms'][name]['output_sha256'], directed_bound=row['arms'][name]['bound'],
                                  decimal_observed=errors, maximum_float64_observer_difference=max(abs(o-r) for o,r in zip(errors,row['arms'][name]['observed'])))
                         for name,errors in observed.items()})


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ('repo','work','case','ledger','output'):
        cli.add_argument(key,type=Path)
    for key in ('layer','group','offset'):
        cli.add_argument(key,type=int)
    a = cli.parse_args()
    output = a.output.resolve()
    result = produce(a.repo.resolve(),a.work.resolve(),a.case.resolve(),a.ledger.resolve(),a.layer,a.group,a.offset)
    output.write_text(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
