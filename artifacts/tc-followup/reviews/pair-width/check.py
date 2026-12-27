"""Independent rational replay of the fixed-axis pairwise construction."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import ceil, floor, prod


L = 400
GROUPS = range(2)
TYPES = range(4)
KEYS = tuple(product(GROUPS, TYPES))
WEAK, STRONG = 2, 3

# In each group the two weight types precede the two private types.
# Each entry is divided by 20 at each of the group's 400 slots.
COEFFICIENTS = (
    (F(3, 5), F(4, 5), F(3, 200), F(4, 5)),
    (F(4, 5), -F(3, 5), F(1, 50), F(3, 5)),
)


def slot_probability(group, kind):
    return abs(COEFFICIENTS[group][kind]) / 20


def count_law(mu):
    """Use three points and solve the binomial moment equations."""
    if mu < 1:
        double = (1 - F(1, L)) * mu**2 / 2
        single = mu - 2 * double
        return {0: 1 - single - double, 1: single, 2: double}
    assert mu.denominator == 1
    center = int(mu)
    tail = mu * (1 - mu / L) / 32
    return {center - 4: tail, center: 1 - 2 * tail, center + 4: tail}


def categorical(events):
    idle = 1 - sum(weight for _, weight in events)
    assert idle >= 0
    return [(edges, mass) for edges, mass in [*events, ((), idle)] if mass]


def schedules(mask, positive):
    # A rare schedule needs the weak counts of every group it mentions.
    rare = [
        (((0, 0, WEAK),), F(9, 1000)),
        (((1, 0, WEAK),), F(16, 1000)),
        (((0, 1, WEAK), (1, 1, WEAK)), F(3, 250)),
        (((0, WEAK, STRONG),), F(3, 250)),
        (((1, WEAK, STRONG),), F(3, 250)),
    ]
    enabled = []
    for edges, mass in rare:
        groups = {g for g, _, _ in edges}
        if all(mask[g] for g in groups):
            enabled.append((edges, mass / prod(positive[g] for g in groups)))
    choices = [
        categorical(enabled),
        categorical([(((0, 0, STRONG),), F(12, 25)),
                     (((1, 0, STRONG),), F(12, 25))]),
        categorical([(((0, 1, STRONG),), F(7, 25)),
                     (((0, 1, STRONG), (1, 1, STRONG)), F(9, 25))]),
    ]
    for g in GROUPS:
        choices.append(categorical([(((g, 0, 1),), F(12, 25))]))
    for outcome in product(*choices):
        yield tuple(edge for edges, _ in outcome for edge in edges), prod(
            mass for _, mass in outcome)


def place(edges, counts):
    """Build actual hit sets and read every overlap from the occupied slots."""
    overlap = {}
    for g in GROUPS:
        sets = [set() for _ in TYPES]
        next_slot = 0
        for group, left, right in edges:
            if group == g:
                sets[left].add(next_slot)
                sets[right].add(next_slot)
                next_slot += 1
        for i, hits in enumerate(sets):
            rest = counts[g, i] - len(hits)
            assert rest >= 0
            hits.update(range(next_slot, next_slot + rest))
            next_slot += rest
        assert next_slot <= L
        assert all(len(sets[i]) == counts[g, i] for i in TYPES)
        for i, j in combinations(TYPES, 2):
            overlap[g, i, j] = len(sets[i] & sets[j])
    assert Counter({k: v for k, v in overlap.items() if v}) == Counter(edges)
    return overlap


def sampler_check():
    laws = {key: count_law(L * slot_probability(*key)) for key in KEYS}
    for key, law in laws.items():
        p = slot_probability(*key)
        assert sum(law.values()) == 1 and min(law.values()) > 0
        assert sum(k * v for k, v in law.items()) == L * p
        assert sum(k * (k - 1) * v for k, v in law.items()) == L * (L - 1) * p**2
    positive = [1 - laws[g, WEAK][0] for g in GROUPS]
    same_slot, count_product = defaultdict(F), defaultdict(F)
    target = {(i, j): sum(row[i] * row[j] for row in COEFFICIENTS)
              for i in range(2) for j in (WEAK, STRONG)}
    assert tuple(target.values()) == (F(1, 40), F(24, 25), 0, F(7, 25))
    output_mean, loss = defaultdict(F), defaultdict(F)
    total_mass = 0
    allocations = 0
    for mask in product((False, True), repeat=2):
        mask_mass = prod(positive[g] if mask[g] else 1 - positive[g] for g in GROUPS)
        # Under a fixed availability mask, all eight counts remain independent.
        support, means = {}, {}
        for (g, i), law in laws.items():
            selected = {k: w for k, w in law.items() if i != WEAK or bool(k) == mask[g]}
            support[g, i] = tuple(selected)
            means[g, i] = sum(k * w for k, w in selected.items()) / sum(selected.values())
        for a, b in combinations_with_replacement(KEYS, 2):
            if a == b:
                law = laws[a]
                active = support[a]
                value = sum(k * (k - 1) * law[k] for k in active) / sum(law[k] for k in active)
            else:
                value = means[a] * means[b]
            count_product[a, b] += mask_mass * value
        lower = {key: min(values) for key, values in support.items()}
        upper = {key: max(values) for key, values in support.items()}
        for edges, conditional in schedules(mask, positive):
            overlap = place(edges, lower)
            assert place(edges, upper) == overlap
            allocations += 1
            mass = mask_mass * conditional
            total_mass += mass
            for key, value in overlap.items():
                same_slot[key] += mass * value
            for (i, j), t in target.items():
                z = sum((1 if row[i] * row[j] > 0 else -1) * overlap[g, i, j]
                        for g, row in enumerate(COEFFICIENTS))
                assert floor(t) <= z <= ceil(t)
                output_mean[i, j] += mass * z
                loss[j] += mass * (z - t)**2
    assert total_mass == 1 and output_mean == target
    assert loss == {WEAK: F(39, 1600), STRONG: F(6, 25)}
    # Independent uniform group permutations make all physical pairs in each
    # equality pattern equivalent. Count the occupied ordered positions exactly.
    for a, b in combinations_with_replacement(KEYS, 2):
        wanted = slot_probability(*a) * slot_probability(*b)
        g, i = a
        h, j = b
        raw = count_product[a, b]
        if a == b:
            assert raw / (L * (L - 1)) == wanted
        elif g == h:
            shared = same_slot[g, i, j]
            assert shared / L == (raw - shared) / (L * (L - 1)) == wanted
        else:
            assert raw / L**2 == wanted
    fields = len(KEYS) * L
    print(f"{allocations} schedules at four availability masks passed minimum and maximum fills")
    print(f"{fields * (fields - 1) // 2} physical pair laws passed by slot symmetry")
    print("both product means, adjacent supports and expected losses passed")


def geometry_check():
    # An image plane with a small first leverage, checked using rational reflection.
    normal = (F(12, 13), F(3, 13), F(4, 13))
    assert (1 - normal[0]**2) < F(1, 3)
    base = ((-1, 4, 0), (-1, 0, 3))
    for a, b in product(range(-2, 3), repeat=2):
        v = tuple(a * x + b * y for x, y in zip(*base))
        val = v[0] / (1 + normal[0])
        reflected = tuple(x - val * (n + (i == 0)) for i, (x, n) in enumerate(zip(v, normal)))
        assert reflected[0] == 0 and sum(x*x for x in reflected) == sum(x*x for x in v)
        decrease = sum(map(abs, v)) - sum(map(abs, reflected))
        assert decrease >= F(18, 25) * abs(v[0])
    print("25 exact low-leverage reflection checks passed")


def rotation(half_tangent):
    u = half_tangent
    return (1 - u*u) / (1 + u*u), 2*u / (1 + u*u)


def budget_check():
    t = F(1, 40)
    cos_phi, sin_phi = F(24, 25), F(7, 25)

    def costs(c, s):
        x = c*cos_phi - s*sin_phi
        y = s*cos_phi + c*sin_phi
        return t*(abs(c) + abs(s)) - t*t, abs(x) + abs(y) - 1

    trials = {rotation(F(p, q)) for p in range(-24, 25) for q in range(1, 25)}
    for u in (F(0), F(1, 16), F(1, 7)):
        c, s = rotation(u)
        c_min = c*cos_phi + s*sin_phi
        s_min = s*cos_phi - c*sin_phi
        ceiling = c + s - 1
        lower = t*(F(31, 25)*c - F(17, 25)*s) - t*t
        assert costs(c_min, s_min) == (lower, ceiling)
        for trial_c, trial_s in trials:
            first, second = costs(trial_c, trial_s)
            assert second > ceiling or first >= lower
    print(f"three budgets matched the closed-form orientation price over {len(trials)} rational rotations")


def rare_boundary():
    # A zero cell has equal positive and negative intersection counts. Their
    # common value is at most the product of the two weak private counts.
    t = F(1, 1000)
    required = F(12, 25) * t
    both = (L * F(3, 5) * t / 20) * (L * F(4, 5) * t / 20)
    assert required > both and required / both == F(5, 2)
    print("fixed-center obstruction passed after shrinking the weak column")


if __name__ == "__main__":
    assert __debug__
    geometry_check()
    budget_check()
    sampler_check()
    rare_boundary()
