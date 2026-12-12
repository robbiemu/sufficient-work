"""Independent structural checks on the 24 scheduled receipts. No reader imports."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json
import math
import sys

def align(x):
    return (x+127)//128*128

def numerical_margins():
    rho, eps, k2 = F(1,1024), F(1,2**23), F(1,2**17)
    # Both square roots are multiples of sqrt(2), with sqrt(eps)=kappa/8.
    k_plus = F(276214,10**8)
    assert k_plus**2 > k2
    terminal = k_plus + 2*(F(1,100)+rho)/(F(1,2)-rho)
    dense = k_plus + 2*(rho+k_plus/8)/(1-rho-eps)
    assert terminal < F(468,10000)
    assert dense < F(541,100000)
    risk = F(10004,2**23)
    assert risk < F(1,480)
    return dict(terminal_upper=float(terminal), dense_upper=float(dense),
                six_level_risk=float(20*F(1,480)+4*risk), terminal_risk=float(risk))

def run(root):
    totals = Counter()
    max_guard, max_error, max_ratio = 0., 0., 0.
    bank_hash = sha256((root/"prefill-bank.bin").read_bytes()).hexdigest()
    file_hashes = []
    for kind in ("pg19","ruler"):
        for length in (16384,32768,65536):
            for offset in (0,127,255,383):
                f = root/"evidence"/f"{kind}-{length}-{offset}.json"
                file_hashes.append(sha256(f.read_bytes()).digest())
                d = json.loads(f.read_bytes())
                assert d["bank_sha256"] == bank_hash
                r, p, s = d["reader"], d["population"], d["split"]
                n = length-448+offset+1
                z = n-64
                w = 1 << max(2,(z.bit_length()-1)//2-4)
                P = max(w,128)
                m = z//P*P
                R = m//w
                ret = n-m+1
                assert (r["visible"],r["phase"],r["width"],r["pool"],r["regions"]) == (n,n-1,w,m,R)
                assert all(i == 0 or m <= i < n for i in r["origin_rows"])
                assert d["offset"] == offset and r["issued"] and not r["dense_reason"]
                assert p["mpfr_bits"] == 192
                assert s["visible"] == n and s["pool"] == m
                g = r["grid"]
                assert g["divisors"] == [512,896,1280,1792,2560]
                assert not g["terminal_enabled"] and not g["all_light"]
                assert F(r["head_level_risk"])*4*len(g["divisors"]) == F(r["call_risk"]) == F(1,20)
                for h,dj in enumerate(r["stops"]):
                    start = F(g["start_fraction"][h])
                    assert start == F(g["paid_D_lo"][h])
                    assert start <= g["lower"][h] <= g["upper"][h]
                    assert math.isclose(g["upper_over_lower"][h],g["upper"][h]/g["lower"][h],rel_tol=1e-15)
                    assert float(start/g["divisors"][dj]) == s["terminal_tau"][h]
                output = b"".join(bytes.fromhex(v) for v in r["output_hex"])
                assert len(output) == 2048 and sha256(output).hexdigest() == r["output_sha256"]
                assert not r["k3"]["passed"] and max(r["k3"]["upper"])>.025
                assert all(0 <= x <= u <= 1 for x,u in zip(p["unread_key_mass"],r["k3"]["upper"]))
                t, op, rand = r["traffic"], r["operations"], r["random"]
                assert rand["source"] == "seeded-Python-Random"
                assert rand["horizon"] == n and rand["max_grid_bits"] == 64
                assert rand["precision_limit"] == 1152+8*n.bit_length()
                assert rand["regions"] == R and rand["advance_calls"] == R*len(r["attempts"])
                assert rand["unchanged_bands"]+rand["positive_bands"] == rand["advance_calls"]
                assert rand["tree_nodes_allocated"] == R+rand["proposals"]
                assert rand["gap_requests"] == rand["proposals"]+rand["terminal_gaps"]
                assert rand["random_bits"] == rand["gap_bits"]+rand["mark_bits"]+rand["unused_reservoir_bits"]
                assert rand["mark_round_calls"] == rand["proposals"]
                assert rand["random_bits"]%64 == 0 and 0 <= rand["unused_reservoir_bits"] < 64
                assert not (rand["precision_exits"] or rand["entropy_failures"] or rand["requires_dense"])
                assert r["joint_plus_source_B"] == t["joint_B"] + align(rand["random_bits"]//8)
                assert t["joint_B"] == t["K_B"] + t["V_B"] and t["norm_B"] == 128
                assert t["K_B"] == sum(t["K_terms_B"].values())
                assert t["V_B"] == t["value_rows"]*256 and t["V_B"] == s["V_B"]
                assert t["code_rows"][0] == t["code_requests"][0] == rand["proposals"]
                assert t["code_rows"][1] <= t["code_rows"][0] and t["code_requests"][1] >= t["code_rows"][1]
                terms = t["K_terms_B"]
                assert (terms["descriptor"],terms["shared_bank"],terms["phase"]) == (128,33024,2688)
                assert terms["rails"] == 512*(m//P) and terms["balls"] == align(4*(m//P))
                assert terms["nodes"] == align(16*R) and terms["raw_keys"] == 256*t["key_rows"]
                for j,count in enumerate(t["code_rows"]):
                    assert (count+3)//4 <= terms[f"prefix_{j+1}"]//128 <= count
                assert (R-r["regions_without_prefix"]) <= rand["proposals"] <= (R-r["regions_without_prefix"])*w
                active, checks, cumulative, rechecks, hits = list(range(4)), 0, 0, 0, 0
                dots = ret + t["key_rows"]-ret  # retained once, K3 revisits all unretained raw keys
                previous = [0]*4
                for j,a in enumerate(r["attempts"]):
                    assert j == a["level"] and a["active"] == active
                    assert len(active)==len(a["checks"])
                    rechecks += cumulative
                    cumulative += a["fresh"]
                    assert a["cumulative"] == cumulative
                    dots += a["exact_trials"]
                    for h,c in zip(active,a["checks"]):
                        assert h == c["head"]
                        assert previous[h] <= c["hits"] <= a["exact_trials"] <= cumulative
                        assert 0 <= c["heavy"] <= c["hits"]
                        assert (j == r["stops"][h]) == c["passed"] == (c["rms_upper"] <= .05)
                        if c["passed"]:
                            assert r["rms_upper"][h] == c["rms_upper"]
                        assert c["D_lower"] > 0 and c["energy_lower"] > 0 and c["bennett_radius"] >= 0
                        previous[h] = c["hits"]
                        checks += 1
                        hits += c["hits"]
                    active = [h for h in active if j < r["stops"][h]]
                assert not active and cumulative == rand["proposals"]
                assert op["proposal_rechecks"] == rechecks
                assert op["exact_dot_rows"] == t["key_requests"] == dots
                assert t["value_requests"] == ret + hits
                assert op["terminal_checks"] == 0 and op["early_checks"] == p["reached_head_levels"] == checks
                assert op["cap_visits"] == R*checks
                assert p["verified_candidate_words"] == 128*checks and p["verified_output_words"] == 512
                assert max(p["realized_rms_upper"]) < .05 and max(r["rms_upper"]) <= .05
                max_guard = max(max_guard,max(r["rms_upper"]))
                max_error = max(max_error,max(p["realized_rms_upper"]))
                max_ratio = max(max_ratio,max(g["upper_over_lower"]))
                totals.update(calls=1,head_levels=checks,stopped_heads=4,terminal=op["terminal_checks"],
                              k3_pass=int(r["k3"]["passed"]), proposals=rand["proposals"],
                              source_bits=rand["random_bits"], skipped=r["regions_without_prefix"],
                              candidate_words=128*checks,output_words=512)
    return dict(totals=totals, max_emitted_guard=max_guard, max_reported_observation=max_error,
                max_envelope_ratio=max_ratio, proof_constants=numerical_margins(),
                concatenated_sha256=sha256(b"".join(file_hashes)).hexdigest())

if __name__=="__main__":
    assert __debug__
    print(json.dumps(run(Path(sys.argv[1])),sort_keys=True,indent=2))
