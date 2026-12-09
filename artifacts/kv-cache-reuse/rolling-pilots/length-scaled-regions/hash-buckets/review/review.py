"""Independent seal 127 review. Usage: python -B review.py <candidate scratch> <evidence repo>."""
from decimal import Decimal as D, ROUND_CEILING, getcontext
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from pathlib import Path
import json, struct, sys

import numpy as np

getcontext().prec = 80
W, DIM, Q, STRIDE, RECORD = 65536, 128, 2**20, 256, 384
PI = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286")
LOG = D(400).ln()
p, repo = map(Path, sys.argv[1:])
receipt = json.loads((p/'receipt.json').read_text())

# Enumerate a finite hash and every possible within-bucket pick with rational weights.
def toy():
    width = 4
    points = [(1, 2), (4, -1), (-4, 4), (4, 0)]
    u, mass = (0, 0), [F(i, 10) for i in (1, 4, 3, 2)]
    ker = [F(1, 2), F(1, 16), F(1, 77), F(1, 9)]
    scenarios = [(F(1, 4), tuple(range(4)))]
    for j, s in product(range(2), range(width)):
        members = tuple(i for i, x in enumerate(points)
                        if (x[j]+s)//width == (u[j]+s)//width)
        scenarios.append((F(3, 4*2*width), members))
    def collision(*xs):
        spans = [max(coord)-min(coord) for coord in zip(u, *xs)]
        return F(1, 4) + F(3, 4*2*width)*sum(max(0, width-v) for v in spans)
    probs = [collision(x) for x in points]
    joint = [[collision(x, y) for y in points] for x in points]
    mean = moment = 0
    for prob, members in scenarios:
        total = sum(mass[i] for i in members)
        for i in members:
            wt = prob*mass[i]/total
            value = total*ker[i]/probs[i]
            mean += wt*value
            moment += wt*value**2
    direct = sum(a*b for a,b in zip(mass,ker))
    formula = sum(mass[i]*ker[i]**2/probs[i]**2 *
                  sum(mass[l]*joint[i][l] for l in range(4)) for i in range(4))
    assert mean == direct and moment == formula
    assert any(not members for _,members in scenarios)
    assert joint[1][3] > probs[1]*probs[3]
    return {'mean':str(mean), 'second_moment':str(moment)}

def check_head(row):
    h, n = row['head'], row['horizon']
    wire = p/f'wire-{h}'
    b = {f.name:f.read_bytes() for f in wire.iterdir()}
    assert {k:sha256(v).hexdigest() for k,v in b.items()} == row['stream_sha256']
    with np.load(p/f'live-{h}.npz') as inp:
        u = inp['u'].astype('i8')
        A, C = D.from_float(float(inp['allowance'])), D.from_float(float(inp['C']))
    with np.load(p/f'cold-{h}.npz') as cold:
        z = cold['z'].astype('i8')*STRIDE
        B, S = cold['B'], int(cold['S'])
        assert cold['head'].tobytes() == b['header'][:len(cold['head'])]
    assert S == struct.unpack_from('<q',b['header'],66568)[0] == int(B.sum())
    assert struct.unpack_from('<7Q',b['descriptor']) == (2026120817,h,n,W,DIM,64,RECORD)
    boxes = list(struct.iter_unpack('<Q256h', b['boxes']))
    masses = [r[0] for r in boxes]
    lo = np.array([r[1:129] for r in boxes], 'i8')*STRIDE
    hi = np.array([r[129:] for r in boxes], 'i8')*STRIDE
    assert len(boxes) == 64
    groups = [np.arange(len(z))]
    for _ in range(6):
        nxt = []
        for group in groups:
            x = z[group]
            j = (x.max(0)-x.min(0)).argmax()
            ix = np.argsort(x[:,j],kind='stable')
            nxt.extend(np.array_split(group[ix],2))
        groups = nxt
    for i, ids in enumerate(groups):
        x = z[ids]
        assert np.array_equal(lo[i],x.min(0)) and np.array_equal(hi[i],x.max(0))
        assert masses[i] == int(B[ids].sum())
    den = 4*128*W
    def prob_num(spans):
        return 128*W+3*np.maximum(0,W-spans).sum(axis=-1)
    def kernel(distance):
        # Python ints verify the squared coordinates are safe at the pinned scale.
        d2 = sum(int(x)**2 for x in distance)
        assert d2 < 2**63
        return (-2*PI**2*D(d2)/Q**2).exp()
    V, R = D(0), D(0)
    for g, weight in enumerate(masses):
        gap = np.maximum(0,np.maximum(lo[g]-u,u-hi[g]))
        pmin = D(int(prob_num(np.maximum(abs(lo[g]-u),abs(hi[g]-u)))))/den
        K = kernel(gap)
        joint_span = np.maximum.reduce([lo, np.tile(u,(64,1)), np.tile(lo[g],(64,1))]) - np.minimum.reduce([hi, np.tile(u,(64,1)), np.tile(hi[g],(64,1))])
        joint = prob_num(joint_span)
        bar = D(sum(m*int(j) for m,j in zip(masses,joint)))/(S*den)
        V += C**2*(D(weight)/S)*K**2*min(1/pmin,bar/pmin**2)
        R = max(R, C*K/pmin)
    v_paid, r_paid = D(row['V_upper']), D(row['range_upper'])
    assert 1 <= v_paid/V < D('1.000000001') and 1 <= r_paid/R < D('1.000000001')
    addresses = []
    next_base = nonempty = 0
    observed = []
    data = b['buckets']
    for j,s,first,count,base in struct.iter_unpack('<HHiII',b['tables']):
        assert next_base == base and j <= DIM
        code = 0 if j == DIM else (int(u[j])+s)//W
        slot = base+(code-first if 0 <= code-first < count else count)
        addresses.append(slot)
        next_base += count+1
        assert data[RECORD*(next_base-1):RECORD*next_base] == bytes(RECORD)
        record = data[RECORD*slot:RECORD*(slot+1)]
        m = struct.unpack_from('<Q',record)[0]
        if m:
            x = np.array(struct.unpack_from('<128h',record,8),'i8')*STRIDE
            assert j == DIM or (int(x[j])+s)//W == code
            prob = D(int(prob_num(abs(x-u))))/den
            observed.append(C*(D(m)/S)*kernel(x-u)/prob)
            nonempty += 1
        else:
            observed.append(D(0))
    assert next_base*RECORD == len(data) and len(set(addresses)) == n and nonempty == row['nonempty']
    assert sha256(struct.pack(f'<{n}I',*addresses)).hexdigest() == row['address_sha256']
    assert 1 <= D(row['observed_upper_mean'])/(sum(observed)/n) < D('1.00000001')
    def ceil(x):return int(x.to_integral_value(rounding=ROUND_CEILING))
    moment_min = ceil(2*v_paid*LOG/A**2)
    product_min = ceil(-LOG/(1-A/r_paid).ln())
    assert (moment_min, product_min) == (row['moment_tables_necessary'],row['range_tables_necessary'])
    assert (r_paid*(1-(-LOG/n).exp()) > A and (2*v_paid*LOG/n).sqrt() > A)
    count_bytes = lambda t: len(b['header'])+len(b['descriptor'])+len(b['boxes'])+128*((16*t+127)//128)+RECORD*t
    assert count_bytes(n) == row['query_B'] and count_bytes(product_min) == row['range_min_query_B']
    return {'head':h,'range_min':product_min,'moment_min':moment_min,'V_ref':str(V),'R_ref':str(R),
            'query_B':count_bytes(n),'range_min_query_B':count_bytes(product_min),'1536_or_384_addresses_checked':n}

def budget():
    base=repo/'artifacts/kv-cache-reuse/rolling-pilots'
    rep=base/'native-discovery-follow-up'
    cases=json.loads((rep/'aggregate/receipts/matched-seals.json').read_text())['cases']
    rows=next(c for c in cases if c['nominal']==65536)['rows']
    match=next(r for r in rows if r['offset']==127)
    paid=json.loads((rep/'interior-seals/65536-all/paid-127.json').read_text())
    old=json.loads((base/'length-scaled-regions/positive/all-compact-angular-8.json').read_text())[0]
    remaining = (match['split']['query_K_B'] + match['common']['V_B'] - old['exact_keys']*256
                 - paid['rank_B'] - paid['descriptor_B'] - sum(old['heads'][i]['metadata_B'] for i in (1,2)))
    area= p/'wire-0'
    after_hdr=remaining-sum((area/k).stat().st_size for k in ('header','descriptor'))
    pool=after_hdr-(area/'boxes').stat().st_size
    max_tables=max(t for t in range(pool//384+1) if 384*t+128*((16*t+127)//128)<=pool)
    assert (remaining,after_hdr,max_tables)==(1353088,1286272,3132)
    return {'remaining':remaining, 'after_header_descriptor':after_hdr, 'max_head0_alone':max_tables}

print(json.dumps({'toy':toy(), 'heads':[check_head(r) for r in receipt['heads']], 'budget':budget()},indent=2))
