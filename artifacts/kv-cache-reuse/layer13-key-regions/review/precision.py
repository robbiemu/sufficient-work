"""Enclose exact-BF16 closed and open masses independently on one native routed call.

python precision.py CASE.json CAPTURE.npz OFFSET OUTPUT.json
"""
from decimal import Context, Decimal as D, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np


def components(words):
    """Express every stored number as an integer times the same power of two."""
    codes = np.unique(words)
    parts = {}
    for code0 in codes:
        code = int(code0)
        e, m = (code >> 7) & 255, code & 127
        assert e < 255
        assert e or m or code in (0,32768)
        units = max(1,e) - 134
        mantissa = (128 + m if e else m) * (-1 if code >> 15 else 1)
        parts[code] = mantissa,units
    common = min(k for n,k in parts.values() if n)
    lookup = np.empty(65536, dtype=object)
    for code,(n,k) in parts.items():
        lookup[code] = n << (k-common) if n else 0
    return lookup[words],common


def common_shift(qwords, tail):
    # Reproduce the single arbitrary translation applied to both exported masses.
    q,k = [(x.astype('u4') << 16).view('f4').astype('f8') for x in (qwords,tail)]
    up = lambda x: np.nextafter(x,np.inf)
    radius = up(up(up(128*up(np.abs(q).max(1)[:,None]*np.abs(k).max(1))) * 2.**-41)
                + (16*128+32) * np.nextafter(0.,1.))
    rounded = up(np.einsum('hd,td->ht',q,k,optimize=False) + radius)
    lo = hi = 1/math.sqrt(128)
    while 128*Fraction(lo)**2 > 1:
        lo = math.nextafter(lo,-math.inf)
    while 128*Fraction(hi)**2 < 1:
        hi = math.nextafter(hi,math.inf)
    upper = up(rounded*np.where(rounded>=0,hi,lo))
    zero=(np.abs(q).max(1)[:,None]==0)|(np.abs(k).max(1)==0)
    return np.where(zero,0.,upper).max(1)


def audit(case, path, offset):
    data = json.loads(case.read_bytes())
    assert hashlib.sha256(path.read_bytes()).hexdigest()==data['source']['capture_npz_sha256']
    row = next(r for r in data['rows'] if r['group']==1 and r['offset']==offset)
    assert row['phase']=='warm'
    paid = row['paid']
    with np.load(path,allow_pickle=False) as f:
        q=f['q'][offset,6:]
        k=f['k'][:row['rows'],1]
    shifts = common_shift(q,k[row['sealed']:])
    qi,qs=components(q)
    ki,ks=components(k)
    dots = ki @ qi.T
    closed = int.from_bytes(bytes.fromhex(paid['closed_mask_hex']),'little')
    closed_row = [i < row['sealed'] and bool(closed & (1 << (i//128))) for i in range(len(k))]
    dn = Context(prec=60,rounding=ROUND_FLOOR)
    up = Context(prec=60,rounding=ROUND_CEILING)
    # Decimal's square root and exponential round to nearest even. Widen by a
    # decimal ulp and direct the remaining operations, including the positive sums.
    root = dn.sqrt(D(128))
    scale_dn = dn.divide(dn.power(D(2),D(qs+ks)),up.next_plus(root))
    scale_up = up.divide(up.power(D(2),D(qs+ks)),dn.next_minus(root))
    result=[]
    for h in range(6):
        shift = D.from_float(float(shifts[h]))
        c_lo=c_hi=o_lo=o_hi=D(0)
        for j,mantissa in enumerate(dots[:,h]):
            unit=D(mantissa)
            lo=dn.subtract(dn.multiply(unit,scale_dn if unit>=0 else scale_up),shift)
            hi=up.subtract(up.multiply(unit,scale_up if unit>=0 else scale_dn),shift)
            wl=dn.next_minus(dn.exp(lo))
            wh=up.next_plus(up.exp(hi))
            if closed_row[j]:
                c_lo,c_hi=dn.add(c_lo,wl),up.add(c_hi,wh)
            else:
                o_lo,o_hi=dn.add(o_lo,wl),up.add(o_hi,wh)
        cert_lo=D.from_float(paid['open_shifted_mass_lower'][h])
        cert_hi=D.from_float(paid['closed_shifted_mass_upper'][h])
        cert=D.from_float(paid['missed_mass_upper'][h])
        fraction_lo=dn.divide(c_lo,up.add(c_lo,o_hi))
        fraction_hi=up.divide(c_hi,dn.add(c_hi,o_lo))
        assert c_hi <= cert_hi and o_lo >= cert_lo and fraction_hi <= cert
        assert abs(float(fraction_lo)-paid['ignored_mass'][h]) < 1e-13
        result.append(dict(head=h+6,shift=float(shifts[h]),bounded_closed_upper=str(c_hi),
                           certified_closed_upper=float(cert_hi),bounded_open_lower=str(o_lo),
                           certified_open_lower=float(cert_lo),ordinary_fraction_lower=str(fraction_lo),
                           ordinary_fraction_upper=str(fraction_hi),certificate=float(cert)))
    return dict(case=data['id'],offset=offset,rows=len(k),closed_pages=closed.bit_count(),
                key_lsb_exponent=ks,query_lsb_exponent=qs,heads=result)


if __name__=='__main__':
    case,cap,off,out=sys.argv[1:]
    result=audit(Path(case),Path(cap),int(off))
    Path(out).write_text(json.dumps(result,indent=2)+'\n')
    print(result['case'],result['offset'],result['closed_pages'],
          max(float(v['ordinary_fraction_upper']) for v in result['heads']))
