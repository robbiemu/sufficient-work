"""Independent integer/Decimal enclosures for two native cases of the regional reader."""
import argparse
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import sys
import numpy as np


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def directed_reference(query, keys, values, output, ref):
    # 160-bit, max-shifted masses and exact BF16 dots come from the independent
    # dense reference, whose Decimal exponential bounds precede this project.
    dots = ref._integer_dots(query, keys)
    wlo, whi = ref._mass_integers(dots, keys.shape[1], 160)
    val = ref._bf16_units(values)
    energies = (val*val).sum(axis=1)
    answers = []
    for i, x in enumerate(output):
        # Represent all v_j and the returned binary64 x on a common dyadic grid.
        xunits = [float(y).as_integer_ratio() for y in x]
        bits = max([133] + [den.bit_length()-1 for _, den in xunits])
        xint = np.array([num * ((1 << bits)//den) for num, den in xunits], dtype=object)
        delta = val * (1 << (bits-133)) - xint
        low = wlo[i] @ delta + (whi[i]-wlo[i]) @ np.minimum(delta,0)
        high = wlo[i] @ delta + (whi[i]-wlo[i]) @ np.maximum(delta,0)
        zlo, zhi = int(sum(wlo[i])), int(sum(whi[i]))
        qlo, qhi = int(wlo[i] @ energies), int(whi[i] @ energies)
        error_lo = sum(max(int(a),-int(b),0)**2 for a,b in zip(low, high))
        error_hi = sum(max(abs(int(a)),abs(int(b)))**2 for a,b in zip(low, high))
        scale2 = 1 << (2*(bits-133))
        answers.append((ref._sqrt_endpoint(Fraction(error_lo,zhi*qhi*scale2), False),
                        ref._sqrt_endpoint(Fraction(error_hi,zlo*qlo*scale2), True)))
    return answers


def main(args):
    sys.path[:0] = [str(args.policy), str(args.repo/'scripts'), str(args.repo/'artifacts/kv-cache-reuse/layer0')]
    import mixed
    import replay as rg
    import packed
    import kv_cert_intervals as ci
    import kv_cert_reference as ref
    import physical
    from replay_kv_decoder_certificates import rounded_residual
    rg.ci, rg.physical, rg.rounded_residual = ci, physical, rounded_residual
    transfer = json.loads(gzip.decompress(args.transfer.read_bytes()))
    mf = json.loads(args.manifest.read_bytes())
    assert sha(args.manifest.read_bytes()) == transfer['manifest_sha256']
    select = [('ruler-niah_multikey_1-seed-38-32768', 36, 1, [1,2]), ('pg19-test-29973-32768', 54, 0, [4])]
    verified = []
    for name, off, group, heads in select:
        mfrow = next(r for r in mf['prompts'] if r['id'] == name)
        h = next(h for h in transfer['histories'] if h['id'] == name)
        c = next(c for c in h['calls'] if c['offset'] == off)
        m, ids, bank, tail, qw, kw, vw, _ = rg.load_inputs(args.repo,mfrow,args.captures,args.stores)
        layout = rg.Layout('prototype', ids, kw[:m,group], bank[:,1,group], 128)
        ly = mixed.Mixed(layout, kw[:m,group], bank[:,0,group], packed.Packed(bank[:,1,group]), True, group, 128, [1])
        ly.ksource.load()
        q = rg.decode(qw[off,group*6:group*6+6])
        n = c['n']
        row,x,closed,_ = rg.run_reader('near_pairs', ly, q, rg.decode(tail[:n-m,0,group]),
            rg.decode(tail[:n-m,1,group]), ly.ksource, rg.decode(ly.vpacket.decode()), group,
            None, {}, batch=8)
        f = c['methods']['near_pairs']['groups'][group]
        assert row['output_sha256'] == f['output_sha256'] and row['closed_mask_lsb_hex'] == f['closed_mask_lsb_hex']
        limits = directed_reference(q[heads], rg.decode(kw[:n,group]), rg.decode(vw[:n,group]), x[heads], ref)
        for head,(lo,hi) in zip(heads,limits):
            published = f['observed_later'][head]
            bound = f['bound'][head]
            assert hi <= bound and hi-lo < 1e-12 and lo-1e-12 <= published <= hi+1e-12
            verified.append(dict(id=name, offset=off, group=group, head=head, digest=row['output_sha256'],
                error_lower=lo,error_upper=hi,binary64_dense_error=published,certificate=bound,
                ordinary_unread_mass=f['ordinary_unread_mass'][head],pair_mass=f['ordinary_unread_pair_mass'][head]))
    result = dict(source_sha256=sha(Path(__file__).read_bytes()), ledger_sha256=sha(args.transfer.read_bytes()),
        reference_sha256=sha(Path(ref.__file__).read_bytes()), native_witnesses=verified)
    args.output.write_text(json.dumps(result, indent=2)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ('repo','policy','captures','stores','manifest','transfer','output'):
        parser.add_argument(arg, type=Path)
    main(parser.parse_args())
