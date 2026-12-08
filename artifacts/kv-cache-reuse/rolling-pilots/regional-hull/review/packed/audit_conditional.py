"""Independently check bought addresses, exact native dots, mark decisions and original RMS."""
import argparse
import ctypes
from fractions import Fraction
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import struct
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np


def imported(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    code = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(code)
    return code


def sha(data):
    return hashlib.sha256(data).hexdigest()


def decode(words):
    return (np.asarray(words).astype('<u4') << 16).view('<f4').astype('f8')


def integer_scale(words):
    flat = decode(words).ravel()
    # Extract the exact denominators of the stored BF16 words from their minimum
    # binary exponent. This input check also excludes subnormal and nonfinite words.
    mag = words & 0x7fff
    exponent = (mag[mag != 0] >> 7)
    assert exponent.min() > 0 and exponent.max() < 255
    scale = 1 << max(0, 134 - int(exponent.min()))
    assert np.max(np.abs(flat)) * scale < 2**63
    assert np.array_equal((flat * scale).astype('int64') / scale, flat)
    return scale


def independent_marks(nominal, pool, visible):
    tags = ['smollm3', 'pg19', nominal, 17, 0, visible-1, 0]
    pre = hashlib.sha256(json.dumps(tags, separators=(',', ':')).encode()).digest()[:16]
    key = np.random.SeedSequence([0x4b3307, *struct.unpack('<4I', pre)]).generate_state(4, dtype=np.uint32).astype('<u4').tobytes()

    def uniform(start, width, tag):
        payload = struct.pack('<QQB', start, width, tag)
        bits = int.from_bytes(hashlib.blake2b(payload, key=key, digest_size=8).digest(), 'little')
        return ((bits >> 12) + 0.5) * 2**-52

    tape = np.empty(pool)
    def walk(start, width, clock):
        if width == 1:
            tape[start] = -math.expm1(-clock)
            return
        half = width // 2
        pair = (clock, clock - math.log1p(-uniform(start, width, 2)) / half)
        if uniform(start, width, 1) >= .5:
            pair = pair[::-1]
        walk(start, half, pair[0])
        walk(start + half, half, pair[1])

    start = 0
    while start != pool:
        width = 1 << ((pool - start).bit_length() - 1)
        walk(start, width, -math.log1p(-uniform(start, width, 0)) / width)
        start += width
    return tape


def score_contains(cap, dot, scale):
    c, denominator = float(cap).as_integer_ratio()
    left = int(dot) * denominator
    right = c * scale
    if left < 0 and right >= 0:
        return True
    if left >= 0:
        return right >= 0 and left**2 <= 128 * right**2
    return left**2 >= 128 * right**2


def dense_check(qw, kw, vw, output, ratio, weights_library):
    sq, sk = integer_scale(qw), integer_scale(kw)
    q = (decode(qw) * sq).astype('int64')
    k = (decode(kw) * sk).astype('int64')
    assert 2*128*int(np.max(np.abs(q)))*int(np.max(np.abs(k))) < 2**63
    dots = q @ k.T
    differences = np.ascontiguousarray(dots-dots.max(axis=1,keepdims=True))
    low = np.empty(differences.shape)
    high = np.empty_like(low)
    weights_library.weights(differences, differences.size, -((sq*sk).bit_length()-1), 128, low, high)
    assert np.all((0 <= low) & (low <= high) & (high <= 1))
    unit = 1 << 47
    lower = np.floor(low*unit).astype('int64')
    upper = np.ceil(high*unit).astype('int64')
    assert output.dtype == np.dtype('<f4')
    scale = max(integer_scale(vw), max(float(x).as_integer_ratio()[1] for x in output.ravel()))
    values = (decode(vw)*scale).astype('int64')
    words = (output.astype('f8')*scale).astype('int64')
    assert np.array_equal(values/scale,decode(vw)) and np.array_equal(words/scale,output)
    assert int(np.max(np.abs(values))) + int(np.max(np.abs(words))) < 2**63
    first = np.zeros((4,128),dtype=object)
    energy = np.zeros(4,dtype=object)
    for start in range(0,len(kw),1024):
        slab = values[start:start+1024].astype(object)
        masses = lower[:,start:start+1024].astype(object)
        first += masses @ slab
        energy += masses @ (slab*slab).sum(axis=1)
    ceilings = []
    for h in range(4):
        dlow = sum(map(int,lower[h]))
        dhigh = sum(map(int,upper[h]))
        max_abs = np.max(np.abs(values-words[h]),axis=0).astype(object)
        residual = np.abs(first[h] - words[h].astype(object)*dlow) + (dhigh-dlow)*max_abs
        ratio_squared = Fraction(int(np.sum(residual*residual)), dlow*int(energy[h]))
        ceiling = math.isqrt(ratio_squared.numerator*10**18//ratio_squared.denominator)
        if Fraction(ceiling*ceiling,10**18)<ratio_squared:
            ceiling += 1
        assert Fraction(ceiling,10**9) < Fraction(ratio[h]) <= Fraction(1,20)
        ceilings.append(ceiling)
    return dots, sq*sk, low, high, ceilings


class ConditionalLines:
    """Observe the actual byte range before transfer from each stored phase."""
    def __init__(self, stream):
        self.stream = stream
        self.lines = set()

    def __getitem__(self,s):
        assert isinstance(s,slice) and s.stop-s.start==128 and s.start%128==0 and s.step is None
        line = s.start//128
        assert line not in self.lines
        self.lines.add(line)
        return self.stream[s]


def audit_wire(model, wr, phase, keys):
    width = model.frontier_width(wr.raw_m)
    packed = np.frombuffer(wr.refinement[(width,phase)],dtype=model.SUPPORT)
    parents = np.frombuffer(wr.records[(width,phase)],dtype=model.REGION)
    bank = np.frombuffer(wr.books[phase],dtype=model.POLY)[0]
    tested = 0
    for region in sorted({0, len(parents)//2, len(parents)-1}):
        parent = parents[region]
        choice = keys[region*width : (region+1)*width]
        centered = np.ldexp(decode(choice)-parent['center'].astype(float),23)
        delta = centered.astype('int64')
        assert np.array_equal(delta,centered)
        assert Fraction(float(parent['max_delta'])) == Fraction(int(np.max(np.abs(delta))),1<<23)
        for head in range(4):
            a=bank['a'][head].astype('int64')
            M=bank['M'][head].astype('int64')
            assert 128*int(np.max(np.abs(delta)))*max(int(np.max(np.abs(M))),int(np.max(np.abs(a)))) < 2**63
            s=-((-(delta@a))//(1<<27))
            projection=delta@M
            ri=[]
            for vector in projection:
                mass=sum(int(x)**2 for x in vector)
                floor=math.isqrt(mass)
                radius=floor+int(floor*floor!=mass)
                ri.append((radius+(1<<27)-1)//(1<<27))
            r=np.array(ri)
            assert r.max() <= parent['r'][head].max()
            for column,slope in enumerate((1,4)):
                maxima=(s+slope*r).reshape(-1,16).max(axis=1)
                independent=-((-maxima)//2)
                actual=packed['t'][region*width//16:(region+1)*width//16,head,column].astype('int64')
                assert np.all(actual>=independent)
                tested += len(actual)
    return tested


def address_and_sample(model, prev, writer, phase, nominal, rawq, key, value, ref, target, weights_library):
    pool,n=ref['pool'],ref['visible']
    q=decode(rawq)
    orig=np.frombuffer
    def address(o):
        return orig(o,dtype='u1',count=1).__array_interface__['data'][0]
    code_ptr=address(writer.fine.codes)
    arena={id(stream):name for name,stream in writer.records.items()}
    regional, codes, rails, banks, headers = set(),set(),set(),set(),set()
    page_ctx=[None]
    global_words=writer.fine.global_grid()
    def watch(buffer,*args,**kwargs):
        result=orig(buffer,*args,**kwargs)
        if id(buffer) in arena:
            region=arena[id(buffer)]
            offset=result.__array_interface__['data'][0]-address(buffer)
            assert result.dtype==model.REGION and offset%128==0 and result.nbytes%128==0
            regional.update((region,i) for i in range(offset//128,(offset+result.nbytes)//128))
        elif buffer is writer.books[phase]:
            banks.add('coarse')
        elif buffer is writer.fine.basis_B or buffer is writer.fine.widths_B:
            banks.add('fine')
        elif isinstance(buffer,bytes) and buffer==global_words:
            banks.add('global')
        elif isinstance(buffer,memoryview) and buffer.obj is writer.fine.codes:
            offset=result.__array_interface__['data'][0]-code_ptr
            assert 0<=offset and offset%128==0 and result.nbytes%128==0
            codes.update(range(offset//128,(offset+result.nbytes)//128))
        elif result.dtype==model.ph.PAGE_TYPE:
            start=page_ctx[0]*514
            assert buffer==bytes(memoryview(writer.fine.rails)[start:start+514])
            rails.update(range(start//128,(start+513)//128+1))
        return result
    original_page=model.Reader.page
    def page(reader,number):
        page_ctx[0]=number
        try:
            return original_page(reader,number)
        finally:
            page_ctx[0]=None
    original_unpack=struct.unpack_from
    def unpack(fmt,buffer,*args):
        if buffer is writer.header:
            headers.add(0)
        return original_unpack(fmt,buffer,*args)

    kreads,vreads=set(),set()
    writes=writer.refinement
    stream_name=(model.frontier_width(pool),phase)
    wrapped=ConditionalLines(writes[stream_name])
    sample=SimpleNamespace(glo=model.issuer.glo,ghi=model.issuer.ghi,ValueStore=model.issuer.ValueStore,
                           TapeOracle=model.issuer.TapeOracle,mark=model.issuer.mark,emitted=model.issuer.emitted,
                           entry_bounds=model.coarse_entry_gate)
    seed=model.p.ref.seed_for(('smollm3','pg19',nominal,17,0,n-1),0)
    pivot=model.walker.pivot
    compare=lambda roots,caps,keys:model.canonical_pivot(pivot,roots,caps,keys)
    vmax=struct.unpack('<d',writer.norm)[0]
    with patch.dict(writes,{stream_name:wrapped}),patch.object(np,'frombuffer',watch),patch.object(struct,'unpack_from',unpack),patch.object(model.Reader,'page',page):
        reader=model.Reader(writer,q,phase,'conditional',{})
        with patch.object(model.walker,'pivot',compare),patch.object(model.walker,'Caps',lambda *args:reader):
            result,proof=model.walker.serve(q,prev.NativeView(key,range(n),kreads),
                prev.NativeView(value,range(n),vreads),pool,n,vmax,seed,b'',np.empty(0,dtype='u1'),sample,model.PaidGate())
    assert headers=={0} and banks=={'coarse','fine','global'}
    ledger=dict(directory=128,coarse_bank=len(writer.books[phase]),fine_bank=len(writer.fine.basis_B)+len(writer.fine.widths_B)+len(global_words),
                lower_regions=0,frontier=len(regional)*128,fine_codes=len(codes)*128,old_rail_lines=len(rails)*128,
                conditional_lines=len(wrapped.lines)*128)
    assert ledger==reader.ledger()==target['ledger']
    assert set(proof[-1])==kreads
    assert sum(ledger.values())+256*len(kreads)==target['paid_K_B']
    assert 256*len(vreads)==target['V_B']
    for k in ('stops','pivot','upper_RMS','output_sha256'):
        assert result[k]==target[k]
    assert sha(proof[2].tobytes())==target['output_sha256']
    dots,scale,wl,wu,ratios=dense_check(rawq,key[:n],value[:n],proof[2],result['upper_RMS'],weights_library)
    assert np.array_equal(dots.argmax(axis=1),result['pivot'])
    tested=0
    for idx,cap in reader.refined.items():
        maxima=dots[:,16*idx:16*(idx+1)].max(axis=1)
        assert all(score_contains(c,d,scale) for d,c in zip(maxima,cap,strict=True))
        tested+=4
    for (start,width),cap in reader.bounds.items():
        maxima=dots[:,start:start+width].max(axis=1)
        assert all(score_contains(c,d,scale) for d,c in zip(maxima,cap,strict=True))
        tested+=4
    for page_index,obj in reader.pages.items():
        for slot,(caps,_) in obj.fine.items():
            start=128*page_index+16*slot
            for h in range(4):
                assert all(score_contains(c,d,scale) for d,c in zip(dots[h,start:start+16],caps[h],strict=True))
                tested+=16
    tape=independent_marks(nominal,pool,n)
    mark_sha=sha(tape.astype('<f8').tobytes())
    assert mark_sha==ref['shared_mark_sha256']
    for node in proof[0].exposed:
        start,width=node
        assert tape[start:start+width].min()==sample.mark(proof[0],node)
    mark_low=np.maximum(0.,np.nextafter(tape,-np.inf))
    mark_high=np.minimum(1.,np.nextafter(tape,np.inf))
    for h,j,ids,heavy in proof[1]:
        lo,hi=float(sample.glo[j]),float(sample.ghi[j])
        assert Fraction(lo)**4<=Fraction(1,2**j)<=Fraction(hi)**4
        possible=wu[h,:pool]>=np.nextafter(lo*mark_low,-np.inf)
        certain=wl[h,:pool]>=np.nextafter(hi*mark_high,np.inf)
        assert np.array_equal(possible,certain)
        hot_lo=wl[h,:pool]>=hi
        hot_hi=wu[h,:pool]>=lo
        assert np.array_equal(hot_lo,hot_hi) and np.array_equal(ids,np.flatnonzero(certain))
        assert np.array_equal(heavy,np.flatnonzero(hot_lo))
    digest=lambda ids:sha(np.asarray(sorted(ids),dtype='<u4').tobytes())
    return dict(nominal=nominal,offset=ref['offset'],total_K_B=target['paid_K_B'],raw_K_rows=len(kreads),V_B=len(vreads)*256,
                raw_K_ID_sha256=digest(kreads),raw_V_ID_sha256=digest(vreads),
                support_line_ID_sha256=digest(wrapped.lines),fine_code_line_ID_sha256=digest(codes),
                checked_native_cap_inequalities=tested,sampled_wire_words=audit_wire(model,writer,phase,key),
                exact_pivot=result['pivot'],output_sha256=result['output_sha256'],stops=result['stops'],
                exact_mark_hash=mark_sha,materialized_marks=len(proof[0].exposed),head_levels=len(proof[1]),
                bound_RMS=result['upper_RMS'],directed_realized_RMS_billionths=ratios,ledger=ledger)


def main(repo,raw,cfg,packet,primary,out,library):
    model=imported(packet/'conditional_hull.py','audited_conditional')
    mainroot=model.configure(repo,cfg)
    prev=imported(mainroot/'regional-hull/review/hull/audit_reader.py','audit_native_view')
    receipts=json.loads(primary.read_bytes())
    assert receipts['source_sha256']==sha((packet/'conditional_hull.py').read_bytes())
    cal=tuple(receipts['training'])
    model.cells.CAL=model.ph.CAL=cal
    references={c['nominal']:c for c in json.loads((mainroot/'bound-slack/ladder/ladder-pg19-v2.json').read_bytes())['cases']}
    weights_library=ctypes.CDLL(str(library))
    weights_library.weights.argtypes=[np.ctypeslib.ndpointer(np.int64,flags='C_CONTIGUOUS'),ctypes.c_size_t,ctypes.c_int,ctypes.c_int,
                       np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS'),np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS')]
    weights_library.weights.restype=None
    summary=dict(source_sha256=receipts['source_sha256'],primary_sha256=sha(primary.read_bytes()),results=[])
    for case in receipts['cases']:
        nominal=case['nominal']
        anchor=references[nominal]
        phases=tuple(case['two_prospective_phases'])
        model.cells.PHASES['target']=phases
        basis,widths=model.ph.train(raw,'external-target',256)
        writer=model.Writer(model.learn(raw,phases,cal),model.ph.Records(basis,widths),phases)
        assert [sha(book) for book in writer.books]==case['coarse_bank_sha256']
        capture=raw/f'pg19-{nominal}/layer_17.npz'
        assert sha(capture.read_bytes())==case['archive_sha256']
        with np.load(capture,allow_pickle=False) as z:
            k,v,q=z['k'][:,0],z['v'][:,0],z['q'][:,:4]
        for phase,(row,ref) in enumerate(zip(case['rows'],anchor['rows'],strict=True)):
            for publication in anchor['publication']:
                size=publication['pool']
                if writer.raw_m<size<=row['pool']:
                    writer.write(k,size,v)
            result=address_and_sample(model,prev,writer,phase,nominal,q[ref['offset']],k,v,ref,row,weights_library)
            summary['results'].append(result)
            print(nominal,ref['offset'],result['total_K_B'],max(result['directed_realized_RMS_billionths']),flush=True)
            out.write_text(json.dumps(summary,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('repo','raw','cfg','packet','primary','out','library'):
        parser.add_argument(key,type=Path)
    main(**vars(parser.parse_args()))
