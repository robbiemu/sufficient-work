"""Replay the four old rays, including the state exactly at each simultaneous tie."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from math import sqrt
from pathlib import Path

from audits import basis_comparator, repeated_column
from diagnostic import DEFAULT_TOLERANCE as EPS, dot, matvec, prepare, psd_solver, root_bound


ROOT = Path(__file__).resolve().parents[2] / "tc-overnight"
RATES = (F(0),) + tuple(F(1, 4**p) for p in range(6, -1, -1))
MODES = ("head", "full")
K = 16


def load(name):
    return json.loads((ROOT / name).read_bytes())


def old_checker():
    spec = spec_from_file_location("old_edit_checker", ROOT / "reviews/edit-data/check.py")
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def keys(panel, receipt, mode):
    # Preserve the binary64 normalization before exact interpolation.
    g = [[F(x) for x in row] for row in receipt["query_grams"][mode]["four"]]
    start = sum(map(sum, g))/16
    for j in range(4):
        end = g[j][j]
        mixed = (sum(g[j])+sum(row[j] for row in g))/8
        assert min(start, end) > 0 and (mixed >= 0 or mixed*mixed < start*end)
    fractions = [[(x / sqrt(r[0])).as_integer_ratio() for x in row[1:]]
                 for r, row in zip(panel[mode]["rows"], receipt["dots"][mode], strict=True)]
    assert len(fractions) == 64 and all(len(row) == 4 for row in fractions)
    scale = max(d for row in fractions for _, d in row)
    return [[x*(scale//d) for x, d in row] for row in fractions]


def ray(tables, j):
    starts = []
    events = defaultdict(list)
    for m, table in enumerate(tables):
        lines = [(sum(row), 4*row[j]) for row in table]
        ranks = [0]*len(lines)
        for rank, i in enumerate(sorted(range(len(lines)), key=lambda i: (-lines[i][0], i))):
            ranks[i] = rank
        starts.append(ranks)
        for i, (a, b) in enumerate(lines):
            for l in range(i+1, len(lines)):
                c, d = lines[l]
                left, right = a-c, b-d
                if left < 0 <= right:
                    events[F(left, left-right), False].append((m, i, l))
                elif left >= 0 > right:
                    events[F(left, left-right), True].append((m, l, i))
    sets = [set(i for i, q in enumerate(ranks) if q < K) for ranks in starts]
    def snapshot():
        return tuple(map(frozenset, sets))
    path = [(F(0), False, snapshot())]
    for (coordinate, after), moves in sorted(events.items()):
        touched = [set(), set()]
        for m, wins, loses in moves:
            starts[m][wins] -= 1
            starts[m][loses] += 1
            touched[m].update((wins, loses))
        for m, affected in enumerate(touched):
            for i in affected:
                if starts[m][i] < K:
                    sets[m].add(i)
                else:
                    sets[m].discard(i)
        new = snapshot()
        if new != path[-1][2]:
            assert len(new[0]) == len(new[1]) == K
            path.append((coordinate, after, new))
    for table, chosen in zip(tables, sets):
        assert chosen == set(sorted(range(len(table)), key=lambda i: (-table[i][j], i))[:K])
    return path


def measured(gram, a, b):
    """Exact centered moments of the recorded, symmetrized mean Gram."""
    def sym(i, j):
        return (F(gram[i][j])+F(gram[j][i])) / 2

    def centered(i, j):
        return sym(i, j) - sym(0, i) - sym(0, j) + sym(0, 0)

    return centered(a, a), centered(b, b), centered(a, b)


def threshold(moments):
    x, y, z = moments
    return x > 0 and y > 0 and z > 0 and 25*z*z >= 16*x*y


def joint_witness(n, dots, gram, pair, anchor):
    """Construct one simultaneous latent configuration for the new and old observables."""
    h = [[(F(gram[i][j])+F(gram[j][i]))/2 + (EPS*F(gram[i][i]) if i == j else 0)
          for j in range(4)] for i in range(4)]
    solve = psd_solver(h)
    assert solve is not None
    d = [tuple(map(F, row)) for row in dots]
    residual = []
    for ni, di in zip(n, d):
        w = solve(di)
        assert matvec(h, w) == di
        sq = F(ni)*(1+EPS)-dot(di, w)
        assert sq >= 0
        residual.append((root_bound(sq, upper=False), root_bound(sq, upper=True)))
    a, b = pair
    size = len(n)
    v = [[sum((F(i in s)/K - F(1, size))*di[j] for i, di in enumerate(d))
          for j in range(4)] for s in (a, b)]
    x, y, z = anchor
    if a == b:
        # Equal membership requires one common true anchor norm and cross term.
        center = x
        assert abs(center-y) <= EPS*y and abs(center-z) <= EPS*(x+y)/2
        x = y = z = center
    x -= dot(v[0], solve(v[0]))
    y -= dot(v[1], solve(v[1]))
    z -= dot(v[1], solve(v[0]))
    assert min(x, y) >= 0 and x*y >= z*z, "residual anchor Gram"
    edits = sorted(a ^ b)
    diff2, mid2 = x+y-2*z, (x+y+2*z)/4
    lo = sum(residual[i][0] for i in edits)
    hi = sum(residual[i][1] for i in edits)
    inner = max(F(0), 2*max((residual[i][1] for i in edits), default=0)-lo)
    assert inner**2 <= K*K*diff2 <= lo**2, "difference polygon"
    common = [(abs(F(i in a, K)-F(1, size)), residual[i]) for i in range(size) if i not in a^b]
    reach = sum(w*r[0] for w, r in common)
    assert 2*max(w*r[1] for w, r in common) <= reach, "common polygon hole"
    need = root_bound(mid2, upper=True) + abs(F(1, 2*K)-F(1, size))*hi
    assert need <= reach, "common polygon outer radius"
    return True


def replay():
    old = old_checker()
    before = load("reports/direction-transfer.json")
    after = load("reports/edit-angles.json")
    costs = load("reports/four.json")
    counts, subject_rows = Counter(), []
    decisions_digest = sha256()
    repeats = []
    grid = {str(r): Counter() for r in RATES}
    for i, (past, extension) in enumerate(zip(before["rows"], after["rows"], strict=True)):
        p = load(f"t/panels/final-{i:02}.json")
        r = load(f"t/four/four-{i:02}.json")
        assert p["idx"] == r["idx"] == past["pos"] == extension["pos"] == i
        assert p["subject"] == r["subject"] == past["subject"] == extension["subject"]
        assert sha256((ROOT / f"t/panels/final-{i:02}.json").read_bytes()).hexdigest() == r["canonical"]
        assert sha256((ROOT / f"t/four/four-{i:02}.json").read_bytes()).hexdigest() == past["source"]
        tables = [keys(p, r, mode) for mode in MODES]
        paths = [ray(tables, j) for j in range(4)]
        base, endpoint = paths[0][0][2], paths[0][-1][2]
        assert all(path[0][2] == base for path in paths)
        for mode, name, center_set, end_set in zip(MODES, ("head", "full"), base, endpoint):
            assert set(r["choices"]["sets"]["four_"+name]) == center_set
            assert set(r["choices"]["sets"]["one_"+name]) == end_set
            assert set(p[mode]["order"][:K]) == end_set
        n = [v[0] for v in p["full"]["rows"]]
        d = [v[1:] for v in r["dots"]["full"]]
        h = r["query_grams"]["full"]["four"]
        screen = prepare(d, n, h)
        assert screen.feasible
        assert r["order"][:6] == ["pool", "one_head", "one_full", "one_label", "four_head", "four_full"]
        compare_basis = basis_comparator([r["choices"]["sets"][name] for name in r["order"]], r["gram"])
        repeats.append(repeated_column(p, r, EPS))
        anchor = measured(r["gram"], 4, 5)
        endpoint_measure = measured(r["gram"], 1, 2)
        assert threshold(anchor) == (F(r["metrics"]["four_head"]["centered"]) >= F(4, 5))
        assert threshold(endpoint_measure) == (F(r["metrics"]["one_head"]["centered"]) >= F(4, 5))
        assert joint_witness(n, d, h, base, anchor)
        obs = old.anchor(r)
        radii = [old.root((1+EPS)*F(ni), True)/K for ni in n]
        pairs = {pair for path in paths for _, _, pair in path}
        cells = sum(map(len, paths))
        assert len(pairs) == past["distinct"] and cells == past["intervals"]
        scores = {}
        isolated = sum(0 < left[0] == right[0] < 1 and not left[1] and right[1]
                       for path in paths for left, right in zip(path, path[1:]))
        row = Counter(cells=cells, pairs=len(pairs), isolated_interior=isolated, joint_witness=1)
        measured_ids = defaultdict(list)
        for j, name in enumerate(r["order"]):
            measured_ids[frozenset(r["choices"]["sets"][name])].append(j)
        def masks(pair):
            return tuple(sum(1 << i for i in s) for s in pair)
        for pair in sorted(pairs, key=masks):
            flags = screen.check(*pair)
            old_yes = old.check_pair(base, pair, obs, radii)["angle"]
            new = flags["span_residual"]
            union = old_yes or new
            scores[pair] = dict(**flags, old=old_yes, union=union)
            row.update(scores[pair])
            hmask, fmask = masks(pair)
            bits = "".join(str(int(scores[pair][key])) for key in
                           ("single_raw", "span_raw", "span_residual", "old", "union"))
            decisions_digest.update(f"{i:02d} {hmask:016x} {fmask:016x} {bits}\n".encode("ascii"))
            row["new_only"] += new and not old_yes
            row["new_only_equal"] += new and not old_yes and pair[0] == pair[1]
            row["old_only"] += old_yes and not new
            row["equal"] += pair[0] == pair[1]
            row["new_equal"] += new and pair[0] == pair[1]
            row["named_pairs"] += pair in (base, endpoint)
            row["named_new_approvals"] += new and pair in (base, endpoint)
            row["named_union_approvals"] += union and pair in (base, endpoint)
            recovered = compare_basis(*pair)
            if recovered is not None:
                good = threshold(recovered)
                row["linear_pair"] += 1
                row["linear_bad"] += not good
                row["linear_new"] += new
                row["linear_union"] += union
                row["linear_new_wrong"] += new and not good
                row["linear_union_wrong"] += union and not good
            if pair[0] in measured_ids and pair[1] in measured_ids:
                verdicts = {threshold(measured(r["gram"], u, v)) for u in measured_ids[pair[0]]
                            for v in measured_ids[pair[1]]}
                assert len(verdicts) == 1
                good, = verdicts
                assert recovered is not None and threshold(recovered) == good
                row["stored_pair"] += 1
                row["stored_bad"] += not good
                row["stored_new"] += new
                row["stored_union"] += union
                row["stored_new_wrong"] += new and not good
                row["stored_union_wrong"] += union and not good
        assert sum(s["old"] for p1, s in scores.items() if p1 != base) == (
            past["moving_approved"] + extension["saved"])
        for kind, pair, obs_m in (("center", base, anchor), ("endpoint", endpoint, endpoint_measure)):
            for method in ("old", "span_residual", "union"):
                approved = scores[pair][method]
                row[kind+"_"+method] += approved
                row[kind+"_"+method+"_wrong"] += approved and not threshold(obs_m)
        for radius in RATES:
            seen = {pair for path in paths for t, side, pair in path if (t, side) <= (radius, False)}
            assert len(seen) == past["grid"][str(radius)]["n"]
            decisions = {key: all(scores[pair][key] for pair in seen) for key in scores[base]}
            assert decisions["old"] == extension["grid"][str(radius)][1]
            grid[str(radius)].update(decisions)
        subject_rows.append(dict(subject=p["subject"], **dict(sorted(row.items()))))
        counts.update(row)
    assert len(subject_rows) == 26
    assert counts["isolated_interior"] == 4
    assert tuple(counts[k] for k in ("pairs", "old", "single_raw", "span_raw", "span_residual", "union")) == (
        2040, 200, 581, 679, 789, 815)
    assert tuple(counts[k] for k in ("new_only", "new_only_equal", "old_only", "joint_witness")) == (615, 50, 26, 26)
    worst_dot, dot_subject = max((F(r["max_squared"]), i) for i, r in enumerate(repeats))
    worst_gram, gram_subject = max((F(r["gram_relative"]), i) for i, r in enumerate(repeats))
    repeat_audit = dict(dots=sum(r["n"] for r in repeats), query_norms=len(repeats),
                        dots_outside=sum(r["outside"] for r in repeats),
                        gram_outside=sum(r["gram_outside"] for r in repeats),
                        max_normalized_dot_squared=str(worst_dot), max_dot_subject=dot_subject,
                        max_dot_row=repeats[dot_subject]["max_row"],
                        max_relative_gram=str(worst_gram), max_gram_subject=gram_subject)
    charges = dict(primary_dependency_seconds=costs["primary_dependency"],
                   supplementary_seconds=costs["seconds"]["combined"], setup_seconds=costs["setup_s"],
                   supplementary_reread_bytes=costs["seconds"]["reread_factors"])
    return dict(totals=dict(sorted(counts.items())), all_four_rays=grid, subjects=subject_rows,
                decisions_sha256=decisions_digest.hexdigest(), repeated_first_query=repeat_audit,
                archived_acquisition=charges)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    print(json.dumps(replay(), sort_keys=True, indent=2))
