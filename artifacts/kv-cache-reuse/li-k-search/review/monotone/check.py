"""Independent algebra, address and edge-case checks for the paid monotone readers."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import accumulate
import json
from math import isqrt
from pathlib import Path
import random
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
AUTHOR = HERE.parents[1] / "alternatives"
sys.path.insert(0, str(AUTHOR))
import chain
import prefix_compare as prefix
from packed import packed_checks


def frozen_sources():
    manifest = (AUTHOR / "SHA256SUMS").read_bytes()
    entries = [line.split() for line in manifest.decode().splitlines()]
    assert len(entries) == 9
    for digest, name in entries:
        assert sha256((AUTHOR / name).read_bytes()).hexdigest() == digest
    digest = sha256(manifest).hexdigest()
    assert digest == "1c5ab0ce6939708c0de786b94e5265304377c6947735cea030e86feda830a71c"
    original = (HERE / "original-SHA256SUMS").read_bytes()
    before = {name: sha for sha, name in (line.split() for line in original.decode().splitlines())}
    changed = sorted(name for sha, name in entries if before[name] != sha)
    original_hash = sha256(original).hexdigest()
    assert original_hash == "0f4de8c26a4f42ae679488a1918b2f0abf87086edd77da0830788a303ebb851f"
    assert changed == ["chain_replay.py", "hits.py", "prefix_compare.py"]
    inherited = {
        "terminal.py": "18bbdf81ab6c3643892d81c7345eaf534eb40adb9972b3b01d525183e5ac594d",
        "gaps.py": "8151b3678444e21c10f8906fd491e42b109e331816514f648d311ca09441583c",
    }
    for name, expected in inherited.items():
        assert sha256((chain.DYADIC / name).read_bytes()).hexdigest() == expected
    return {"manifest_sha256": digest, "matched_files": len(entries),
            "original_manifest_sha256": original_hash, "corrected_files": changed,
            "inherited_arithmetic_and_entropy_sha256": inherited}


def endpoint_checks():
    intervals = probes = 0
    for h in [*range(1, 160), 65536, (1 << 611) - 1]:
        for l in range(min(160, h + 1)):
            c = min(2 * l, isqrt(l*h))
            e = max(((c-l)**2+l-1)//l, ((h-c)**2+h-1)//h) if l else h
            assert l <= c <= h and c <= 2*l and 0 <= e <= h-l
            # Multiply by z to include the zero endpoint without a division by zero.
            for z in [F(l), F(8*l+h, 9), F(l+7*h, 8), F(h)]:
                assert (z-c)**2 <= e*z
                assert c <= 2*z
                probes += 1
            intervals += 1
    return {"integer_intervals": intervals, "exact_endpoint_and_interior_probes": probes}


def compare_predicates():
    tol = F(39, 1000)
    def independent(U, E, A):
        if A == 0:
            return False
        a = F(U*E, A*A)
        b = F(U, 65536*A)
        # Isolate sqrt(a) on the left, then isolate 2*t*sqrt(b).
        residual = tol**2 + b - a
        return b <= tol**2 and residual >= 0 and residual**2 >= 4*tol**2*b
    den = 32000**2
    equality = []
    for change in [-1, 0, 1]:
        values = (den, 1123**2 + change, den)
        answer = prefix.passes_interval_test(*values)
        assert answer == independent(*values) == (change <= 0)
        equality.append(answer)
    rng = random.Random(117)
    outcomes = Counter()
    for _ in range(1200):
        a = 1 << rng.randrange(8, 702)
        u = a + rng.randrange(a)
        e = rng.randrange(1+a//300)
        answer = prefix.passes_interval_test(u, e, a)
        assert answer == independent(u, e, a)
        outcomes[str(answer)] += 1
    assert not prefix.passes_interval_test(2, 2, 0)
    return {"exact_target_E_minus_one_equal_and_plus_one": equality, "random_wide_cases": dict(outcomes)}


def finest_grid(n):
    start = width = 1
    while start <= n:
        stack = [(start, min(start+width, n+1), 0)]
        while stack:
            a, b, depth = stack.pop()
            if (b-a-1)*2048 <= a:
                yield a, b, depth
            else:
                mid = a + (b-a)//2
                stack.extend([(mid, b, depth+1), (a, mid, depth+1)])
        start += width
        width *= 2


def grid_checks():
    sizes = [1, 2, 2047, 4095, 8192, 65535, 65536, 65537, (1 << 32)+13]
    summary = []
    for n in sizes:
        cells = list(finest_grid(n))
        cursor = 1
        max_extension = F(0)
        max_shortening = F(0)
        for a, stop, depth in cells:
            assert a == cursor and depth <= 11
            # Among cuts strictly inside [a, stop), the upper discrepancy is
            # largest at k=a and the lower discrepancy is largest at k=stop-2.
            if stop-a > 1:
                upper = F(stop-1-a, a)
                lower = F(stop-1-a, stop-2)
                assert max(upper, lower) <= F(1, 2048)
                max_extension = max(max_extension, upper)
                max_shortening = max(max_shortening, lower)
            cursor = stop
        assert cursor == n+1 and len(cells) <= 2048*n.bit_length()
        summary.append([n, len(cells), str(max_extension), str(max_shortening)])
    # Use extremal outward bounds at gamma=2^-32; they are rational.
    zeta, gamma = F(1, 2048), F(1, 1 << 32)
    u, a, e = 1+zeta+2*gamma, 1-zeta-2*gamma, 2*zeta+4*gamma
    # Independently budget 0.0314 for the residual and 0.004 for rounding.
    assert u*e/a**2 < F(314, 10000)**2 and u/(65536*a) < F(4, 1000)**2
    return {"n_cells_maximum_relative_extension_and_shortening": summary,
            "rational_finest_error_upper": "0.0354"}


def energy_checks():
    rng = random.Random(7403)
    signed = [(0, 0)]*79
    for i in range(934):
        vector = (rng.randrange(-6, 7), rng.randrange(-4, 5))
        if i in (280, 500, 768):
            vector = ((-1)**i*2**45, -2**60)
        signed.append(vector)
    energy = [a*a+b*b for a, b in signed]
    nb = len(energy)
    prefix_e = list(accumulate(energy, initial=0))
    observed = list(chain.boundaries(np.asarray(energy, dtype=object)))
    # A sequential rule gives an independent oracle for the packed boundary search.
    ends = []
    a = 0
    for t in range(1, nb+1):
        if 64*(t-a) > a or 64*(prefix_e[t]-prefix_e[a]) > prefix_e[a] or t == nb:
            ends.append(t)
            a = t
    assert ends == observed
    proper = 0
    prev = 0
    for end in ends:
        partial = [0, 0]
        for t in range(prev+1, end):
            for j in range(2):
                partial[j] += signed[t-1][j]
            assert 64*(t-prev) <= t and 64*(prefix_e[t]-prefix_e[prev]) <= prefix_e[t]
            assert 64**2*sum(c*c for c in partial) <= t*prefix_e[t]
            proper += 1
        prev = end
    # Mix signed prefixes using arbitrary nonnegative, decreasing integer weights.
    cases = 0
    for trial in range(42):
        if trial == 0:
            weights = [1]*nb
        else:
            diffs = [rng.choice([0, 0, 1, 2, 17, 2**61]) for _ in signed]
            weights = list(reversed(list(accumulate(reversed(diffs)))))
        approximated = []
        for end in ends:
            approximated.extend([weights[end-1]]*(end-len(approximated)))
        total, qv = sum(weights), sum(w*en for w, en in zip(weights, energy))
        d = [w-a for w, a in zip(weights, approximated)]
        assert 0 <= 64*sum(d) <= total
        loss = [sum(w*v[j] for w, v in zip(d, signed)) for j in range(2)]
        assert 64**2*sum(s*s for s in loss) <= total*qv
        cases += 1
    return {"rows": nb, "published_endpoints": len(ends), "proper_prefixes": proper,
            "integer_weight_profiles": cases}


def rank_envelopes():
    n = 1023
    cuts = sorted({0, n, *(2**j-1 for j in range(1, 11)),
                   *(n-(2**j-1) for j in range(1, 11))})
    cases = 0
    # Every step function at this n, each direction, on the shared refined grid.
    for k in range(n+1):
        for reverse in (False, True):
            covered = sum(b-a for a,b in zip(cuts,cuts[1:])
                          if (n-b < k if reverse else a < k))
            assert k <= covered <= 2*k
            cases += 1
    # A single orientation loses almost a factor two at a dyadic shell edge.
    k = 256
    sharp = F(2*k-1, k)
    # Reversing one head refines both partitions. At a single position the
    # joint inclusion law follows from one uniform; independent heads differ.
    probs = [F(1, 4), F(3, 4)]
    joint = Counter(tuple(F(2*j+1, 8) <= t for t in probs) for j in range(4))
    assert joint == {(True,True):1, (False,True):2, (False,False):1}
    return {"two_orientation_step_profiles": cases, "one_orientation_edge_factor": str(sharp),
            "one_row_nested_joint_counts": {str(k): v for k,v in joint.items()}}


if __name__ == "__main__":
    report = {"frozen_sources": frozen_sources(), "endpoint_residual": endpoint_checks(),
              "stopping_predicate": compare_predicates(), "finest_grid": grid_checks(),
              "coarse_signed_energy": energy_checks(), "shared_rank_caps": rank_envelopes(),
              "packed": packed_checks(AUTHOR)}
    print(json.dumps(report, indent=2, sort_keys=True))
