"""Dense independent audit of paid hierarchy; this script only accesses scratch outputs."""
from collections import Counter
import ctypes as C
from fractions import Fraction
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np

SOURCE = Path(sys.argv[1])
RAW = Path(sys.argv[2])
LEDGERS = Path(sys.argv[3])
REPO = Path.cwd()
ROOT = REPO / "artifacts/kv-cache-reuse/rolling-pilots"
sys.path.insert(0, str(ROOT / "progressive-prefix"))
import progressive_rows as p
import kv_cert_intervals as iv


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


grant = load("grant", SOURCE / "hierarchical_grant.py")
issuer = load("issuer", ROOT / "directed-sampled-output/replay.py")
gate = load("gate", ROOT / "directed-sampled-output/gate.py")
grant.p, grant.iv = p, iv
issuer.p, issuer.iv = p, iv
issuer.glo, issuer.ghi = gate.exact_grid(p.GRID)
fraction = lambda x: Fraction(float(x))
sha = lambda payload: hashlib.sha256(payload).hexdigest()
hash_path = lambda path: sha(path.read_bytes())


def decode_bf16(words):
    return (words.astype("<u4") << 16).view("<f4").astype(np.float64)


def scaled_integers(data, mantissa_bits=8):
    shift = mantissa_bits - int(np.frexp(data[data != 0])[1].min())
    scaled = np.ldexp(data, shift)
    integer = scaled.astype(np.int64)
    assert np.array_equal(scaled, integer)
    return integer, shift


def exact_dots(q, k):
    qa, qs = scaled_integers(q)
    ka, ks = scaled_integers(k)
    assert int(np.abs(qa).max()) * int(np.abs(ka).max()) * qa.shape[1] < 2**63
    return qa @ ka.T, 2**(qs + ks)


def compare_score(c, raw, den):
    # Return sign(c - raw / (den * sqrt(128))) by integers.
    num, denom = float(c).as_integer_ratio()
    if num >= 0 > raw:
        return 1
    if raw >= 0 > num:
        return -1
    a, b = (num * den)**2 * 128, (int(raw) * denom)**2
    sign = (a > b) - (a < b)
    return sign if num >= 0 else -sign


def ceiling(n, line=128):
    return ((n + line - 1) // line) * line


def verify_payload(payload, directory, raw_dots, denominator, pool):
    nrec, decoded_depth = 0, {}
    for depth, reported_start in enumerate(directory, 4):
        size = 2**depth
        assert reported_start == nrec * 32
        n = pool // size
        off = int(reported_start)
        decoded = np.frombuffer(payload, dtype="<f8", count=4*n, offset=off).reshape(n, 4)
        true = raw_dots[:, :n*size].reshape(4, n, size).max(2).T
        assert all(compare_score(cap, dot, denominator) >= 0
                   for cap, dot in zip(decoded.flat, true.flat))
        decoded_depth[size] = (off, n)
        nrec += n
    assert len(directory) == pool.bit_length() - 4
    assert len(payload) == ceiling(nrec*32)
    assert not any(payload[nrec*32:])
    return decoded_depth, nrec


class ObservedCaps(grant.Caps):
    calls = []
    def get(self, node):
        result = super().get(node)
        self.calls.append(node)
        return result


class ObservedKeys(grant.KeyReads):
    reveals = set()
    def read(self, ids):
        self.reveals.update(int(i) for i in ids)
        return super().read(ids)


class ObservedValues(issuer.ValueStore):
    ids = set()
    def rows(self, ids):
        self.ids.update(int(i) for i in ids)
        return super().rows(ids)


original_gate = gate.check
checks = []
calls = Counter()
clib = C.CDLL(str(Path(__file__).with_name("scalars.dylib")))
clib.budget_upper.argtypes = [C.c_ulong, C.c_ulong, C.c_double]
clib.poisson_outer.argtypes = [C.c_double, C.c_double, C.c_double, C.c_int]
clib.bennett_outer.argtypes = [C.c_double]*4
wlib = C.CDLL(str(Path(__file__).with_name("weights.dylib")))
contiguous = np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS")
wlib.weights.argtypes = [np.ctypeslib.ndpointer(np.int64, flags="C_CONTIGUOUS"), C.c_size_t,
                         C.c_int, C.c_int, contiguous, contiguous]
wlib.weights.restype = None
original_logs, original_poisson, original_bennett = gate.logs, gate.poisson_out, gate.bennett_radius


def check_logs(bonus):
    result = original_logs(bonus)
    eta = Fraction(1,20)*(Fraction(1,1610)+(Fraction(9,320) if bonus else 0))
    for num, endpoint in zip((6,12,4), result):
        exact = num / eta
        assert clib.budget_upper(exact.numerator,exact.denominator,endpoint)
        calls["log"] += 1
    return result


def check_poisson(x,width,upper):
    result = original_poisson(x,width,upper)
    assert clib.poisson_outer(x,result,width,int(upper))
    calls["poisson"] += 1
    return result


def check_bennett(variance,increment,width):
    result = original_bennett(variance,increment,width)
    assert clib.bennett_outer(variance,increment,result,width)
    calls["bennett"] += 1
    return result


gate.logs, gate.poisson_out, gate.bennett_radius = check_logs, check_poisson, check_bennett


def observe_check(j, grid, vmax, known_w, known_v, light_v, first, marks, out, anchor):
    record, new = original_gate(j, grid, vmax, known_w, known_v, light_v, first, marks, out, anchor)
    checks.append((record, out.copy(), first.copy(), marks.copy()))
    return record, new


grant.Caps = ObservedCaps
grant.KeyReads = ObservedKeys
issuer.ValueStore = ObservedValues
gate.check = observe_check


def audit(workload, case, ref, expected):
    history = case["case"].removeprefix("smollm3-")
    archive = RAW / "smollm3" / history / "layer_17.npz"
    assert hash_path(archive) == case["archive_sha256"]
    off = ref["offset"]
    with np.load(archive, allow_pickle=False) as z:
        q = decode_bf16(z["q"][off, :4])
        n, m = int(z["query_positions"][off]) + 1, ref["pool"]
        k, v = z["k"][:n, 0], z["v"][:n, 0]
    assert n == ref["visible"] and n-m == ref["tail"] and not ref["fallback"]
    keys, values = decode_bf16(k), decode_bf16(v)
    dots, den = exact_dots(q, keys)
    maxima = dots.max(1)
    assert np.all((dots == maxima[:, None]).sum(1) == 1)
    pivot = dots.argmax(1)
    payload, directory = grant.build_grant(q, k, m)
    depth, nrec = verify_payload(payload, directory, dots, den, m)
    vmax = float(iv.norm_bounds(values[:m])[1].max())
    vall, vshift = scaled_integers(values)
    vscaled = vall[:m]
    if int(np.abs(vscaled).max())**2*128 < 2**63:
        v_energy = (vscaled**2).sum(1)
    else:
        v_energy = np.concatenate([(vscaled[i:i+1024].astype(object)**2).sum(1)
                                   for i in range(0,m,1024)])
    vmax_sq = v_energy.max()
    assert fraction(vmax)**2 >= Fraction(int(vmax_sq), 2**(2*vshift))
    seed = p.ref.seed_for(("smollm3", workload, case["nominal"], 17, 0, n-1), 0)
    ObservedCaps.calls.clear()
    ObservedKeys.reveals.clear()
    ObservedValues.ids.clear()
    checks.clear()
    got, state = grant.serve(q, k, v, m, n, vmax, seed, payload, directory, issuer, gate)
    tape, path, words, paid_ids = state
    assert got["pivot"] == pivot.tolist() and set(pivot) <= set(paid_ids)
    assert set(paid_ids) == ObservedKeys.reveals
    lines = {(depth[s][0]+32*(a//s))//128 for a,s in ObservedCaps.calls}
    assert all(a % s == 0 and 0 <= a//s < depth[s][1] for a,s in ObservedCaps.calls)
    assert got["cap_line_B"] == len(lines)*128
    assert got["cap_records_accessed"] == len(set(ObservedCaps.calls))
    directory_B = ceiling(8*len(depth))
    assert got["directory_B"] == directory_B == 128
    assert got["raw_reveal_and_suffix_B"] == len(ObservedKeys.reveals)*256
    assert got["paid_K_B"] == len(lines)*128 + directory_B + len(ObservedKeys.reveals)*256
    assert set(range(m,n)) <= ObservedKeys.reveals
    assert len(ObservedValues.ids) * 256 + (n-m)*256 == got["V_B"] == ref["common"]["V_B"]
    assert set.union(*[set(ids) for _,_,ids,_ in path]) == ObservedValues.ids
    assert expected["grant_manufacture_sealed_K_B"] == m*256
    assert expected["grant_manufacture_write_B"] == len(payload) + directory_B
    for method in ("signed", "split"):
        terms = ref[method]["terms"]
        assert sum(sum(t.values()) if isinstance(t,dict) else t for t in terms.values()) == expected[method+"_K_B"]
        assert terms["tail_B"] == (n-m)*256
    assert got["paid_K_B"] < min(n*256, expected["signed_K_B"], expected["split_K_B"])
    assert m*256 + got["paid_K_B"] + len(payload) + directory_B > n*256
    mark_words = p.ref.ClockForest(tape.partition, seed).complete(m)
    assert sha(mark_words.astype("<f8").tobytes()) == ref["shared_mark_sha256"]
    assert all(math.expm1(-val) == -mark_words[a:a+s].min() for (a,s),val in tape.exposed.items())
    assert got["states"] == len(tape.exposed)
    assert got["stops"] == ref["stops"]
    assert got["output_sha256"] == sha(words.astype("<f4").tobytes()) == expected["output_sha256"]
    assert len(path) == len(checks) == sum(j+1 for j in got["stops"])
    delta = np.ascontiguousarray(dots - maxima[:, None])
    wlo, whi = np.empty_like(delta,dtype=float), np.empty_like(delta,dtype=float)
    wlib.weights(delta,delta.size,-(den.bit_length()-1),128,wlo,whi)
    assert np.all((wlo>=0.) & (wlo<=whi) & (whi<=1.))
    W = 2**60
    wl, wu = np.floor(W*wlo).astype(np.int64), np.ceil(W*whi).astype(np.int64)
    dlow, dhigh = [list(map(lambda x:sum(map(int,x)),w)) for w in (wl,wu)]
    lower_marks = np.maximum(0, np.nextafter(mark_words, -np.inf))
    upper_marks = np.minimum(1, np.nextafter(mark_words, np.inf))
    earliest = np.full((4,m), 161, dtype=np.uint16)
    last_heavy = np.zeros((4,m), dtype=bool)
    least_slack = math.inf
    residual_upper = 0.0
    for (h,j,hits,heavies),(record, emitted, first, marks) in zip(path, checks):
        assert j == record["level"]
        tl,tu = record["tau"]
        assert fraction(tl)**4 <= Fraction(1,2**j) <= fraction(tu)**4
        heavy = wlo[h,:m] >= tu
        assert np.array_equal(heavy,whi[h,:m] >= tl)
        hitlo = wlo[h,:m] >= np.nextafter(tu*upper_marks,np.inf)
        hithi = whi[h,:m] >= np.nextafter(tl*lower_marks,-np.inf)
        assert np.array_equal(hitlo, hithi)
        assert np.array_equal(np.flatnonzero(hitlo), hits)
        assert np.array_equal(np.flatnonzero(heavy), heavies)
        earliest[h, hitlo & (earliest[h] == 161)] = j
        light = hits[~heavy[hits]]
        assert np.array_equal(first, earliest[h,light])
        assert np.array_equal(marks, mark_words[light])
        known = np.r_[np.arange(m,n),heavies]
        heavy_lower = sum(map(fraction,wlo[h,known]))
        heavy_upper = sum(map(fraction,whi[h,known]))
        assert fraction(record["D_H"][0]) <= heavy_lower <= heavy_upper <= fraction(record["D_H"][1])
        residual_upper = max(residual_upper, record["arithmetic_residual_upper"])
        assert record["passed"] == (j == got["stops"][h])
        for endpoint in record["endpoints"]:
            d, qlo, lhs = map(fraction, (endpoint["D"],record["Q_lower"],endpoint["lhs_upper"]))
            threshold_pass = lhs**2 * 400 <= d*qlo
            assert threshold_pass == endpoint["passed"]
            if record["passed"]:
                least_slack = min(least_slack, float(d*qlo - lhs**2*400))
        if record["passed"]:
            assert np.array_equal(emitted, words[h])
            assert max(e["ratio_upper"] for e in record["endpoints"]) == got["upper_RMS"][h]
            assert fraction(record["endpoints"][0]["D"]) <= Fraction(dlow[h],W)
            assert fraction(record["endpoints"][1]["D"]) >= Fraction(dhigh[h],W)
            window_energy = (vall[m:].astype(object)**2).sum(1)
            q_lower = sum(wl[h].astype(object)*np.concatenate((v_energy,window_energy)))
            assert fraction(record["Q_lower"]) <= Fraction(q_lower,W*2**(2*vshift))
            selected = np.vstack((values[known],values[light],emitted[None,:]))
            vs, shift = scaled_integers(selected,24)
            c = (vs[:-1] - vs[-1]).astype(object)
            a = c[:len(known)]
            lo = (a * np.where(a>=0, wl[h,known,None], wu[h,known,None]).astype(object)).sum(0)
            hi = (a * np.where(a>=0, wu[h,known,None], wl[h,known,None]).astype(object)).sum(0)
            light_residual = c[len(known):].sum(0)
            left,right = fraction(tl)*W,fraction(tu)*W
            for i,z in enumerate(light_residual):
                lo[i] += z*(left if z>=0 else right)
                hi[i] += z*(right if z>=0 else left)
            residual_sq = sum(max(abs(x),abs(y))**2 for x,y in zip(lo,hi))
            assert residual_sq <= (fraction(record["arithmetic_residual_upper"])*W*2**shift)**2, (
                case["case"],off,h,j,math.sqrt(float(residual_sq))/(W*2**shift),record["arithmetic_residual_upper"])
            last_heavy[h] = heavy
    assert p.prior.transcript(earliest,last_heavy) == ref["transcript"] == expected["transcript"]
    for field,value in got.items():
        assert expected[field] == value, (field, expected[field],value)
    return dict(case=case["case"], offset=off, n=n, m=m, depth_count=len(depth),
                payload_records=nrec, lookup=got["paid_K_B"], complete_scan=n*256,
                signed=expected["signed_K_B"], split=expected["split_K_B"],
                manufacture=m*256+len(payload)+directory_B, checked=len(path),
                cap_lines=len(lines), mark_states=len(tape.exposed), frontier=got["frontier_peak"],
                words=got["output_sha256"], upper=max(got["upper_RMS"]),
                observed=max(expected["observed_RMS"]), ordinary_unopened=max(expected["observed_ordinary_unopened_fraction"]),
                min_passing_exact_scalar_slack=least_slack,
                largest_arithmetic_residual_upper=residual_upper)


summary = []
for workload, filename in (("pg19","ladder-pg19-v2.json"), ("ruler","ladder-ruler.json")):
    receipt = json.loads((SOURCE / f"hierarchical-{workload}.json").read_bytes())
    ledger = LEDGERS / filename
    assert hash_path(ledger) == receipt["ledger_sha256"]
    lookup = {(r["case"],r["offset"]): r for r in receipt["results"]}
    for case in json.loads(ledger.read_bytes())["cases"]:
        for ref in case["rows"]:
            got = audit(workload,case,ref,lookup[case["case"],ref["offset"]])
            print(json.dumps(got, sort_keys=True),flush=True)
            summary.append(got)
published_words = json.loads((ROOT/"directed-sampled-output/words.json").read_bytes())
original = ROOT/"directed-sampled-output/receipt.json"
assert hash_path(original) == published_words["compared_against"]
assert hash_path(original.with_name("compare_words.py")) == published_words["source_sha256"]
original = json.loads(original.read_bytes())
assert len(summary) == 12
for frozen in published_words["endpoints"]:
    off = frozen["offset"]
    count = next(r for r in summary if r["case"]=="smollm3-pg19-65536" and r["offset"]==off)
    assert count["words"] == frozen["fp32_sha256"] and count["checked"] == frozen["executed_levels"]
    comparison = next(r for r in original["queries"] if r["offset"] == off)
    assert sha(b"".join(bytes.fromhex(w) for w in comparison["output_words_little_endian_hex"])) == count["words"]
ntests = sum(r["checked"] for r in summary)
assert calls == dict(log=3*ntests,poisson=4*ntests,bennett=ntests)
