"""Two probe policies, exhaustive adversaries, and an exact HS stop. Python >=3.10."""
from functools import cache
from fractions import Fraction
from itertools import combinations
from math import isqrt, prod
from random import Random

N = 16
ALL = (1 << N) - 1
MASKS = (1 << (1 << N)) - 1
LOW = {1 << i: MASKS // ((1 << (1 << i)) + 1) for i in range(N)}


def bits(word):
    while word:
        bit = word & -word
        yield bit
        word ^= bit


def translate(g, word):
    """Move mask x to x XOR word in a bitset of masks."""
    for b in bits(word):
        g = ((g & LOW[b]) << b) | ((g >> b) & LOW[b])
    return g


def threshold(x, m, d):
    # ln 2 = 2 * atanh(1/3), with the omitted tail bounded by a geometric sum.
    q = 4 * m * d
    assert q & (q-1) == 0
    scale = 2 * (q.bit_length()-1) * sum(v*v for v in x)
    lower = sum(Fraction(2, (2*k+1) * 3**(2*k+1)) for k in range(12))
    upper = lower + Fraction(9, 4 * 3**25)
    limit = isqrt(int(scale * lower))
    assert (limit+1)**2 > scale * upper
    return limit


def passing(rows, bank, d=N):
    """All masks passing every row of the public template."""
    g = MASKS
    for x in bank:
        limit = threshold(x, len(bank), d)

        @cache
        def bad(i, t):
            if i == 0:
                return int(0 > t)
            a = x[i-1]
            return bad(i-1, t-a) | (bad(i-1, t+a) << (1 << (i-1)))

        positive = bad(N, limit)
        forbidden = positive | translate(positive, ALL)
        for r in rows:
            g &= ~translate(forbidden, r)
    assert g
    return g


def template(perm, switch=False):
    rows = [sum(1 << j for j, c in enumerate(perm)
                if ((r & c).bit_count() ^ (switch and r < 4 and c % 4 == 0)) & 1)
            for r in range(N)]
    assert all((u ^ v).bit_count() == N//2 for u, v in combinations(rows, 2))
    return rows


class Game:
    """Free column signs on the first f positions and a code on the rest."""
    def __init__(self, rows, bank, f, code):
        assert len(set(code)) == len(code)
        self.rows, self.bank = rows, bank
        self.free = (1 << f)-1
        self.code = tuple(w << f for w in code)
        self.root = self.free, (1 << len(code))-1
        self.columns = [(b, sum(1 << i for i, w in enumerate(self.code) if b & w))
                        for b in bits(ALL ^ self.free)]
        self.weights = {1 << j: sum(abs(x[j]) for x in bank) for j in range(N)}
        self.order = list(bits(ALL))
        self.quads = []
        for js in combinations(range(N), 4):
            q = sum(1 << j for j in js)
            coef = sum((-1)**((r & q).bit_count()) for r in rows)
            weight = sum(prod(x[j] for j in js) for x in bank)
            if coef * weight:
                odd = sum(((w & q).bit_count() % 2) << i for i, w in enumerate(self.code))
                self.quads.append((q, odd, (coef * weight)**2))
        self.splits = {}
        self.depths = {}
        self.feature_cache = {}

    def successors(self, s):
        """Nonconstant code columns, with their two answer sets."""
        if s not in self.splits:
            self.splits[s] = [(b, s ^ (a & s), s & a) for b, a in self.columns
                              if 0 < (s & a) < s]
        return self.splits[s]

    def actions(self, f, s):
        for b in bits(f):
            yield b, (f ^ b, s), (f ^ b, s)
        for b, u, v in self.successors(s):
            yield b, (f, u), (f, v)

    def solve(self):
        """Return both worst-depth optima on all states, sharing the DAG."""
        g = passing(self.rows, self.bank)
        # Each layer contains the masks working for one codeword and all
        # settings of free bits f. Absorb already read free signs in the mask.
        translated = []
        for w in self.code:
            tab = [translate(g, w)]
            for f in range(1, self.free+1):
                b = f & -f
                prev = tab[f ^ b]
                tab.append(prev & translate(prev, b))
            translated.append(tab)
        self.layers = translated

        def visit(f, s):
            if (f, s) in self.depths:
                return self.depths[f, s]
            depth = [N+1, N+1]
            for _, l, r in self.actions(f, s):
                a, b = visit(*l), visit(*r)
                for i in (0, 1):
                    depth[i] = min(depth[i], 1+max(a[i], b[i]))
            if f == 0 and s.bit_count() == 1:
                depth[0] = 0
            if self.masks(f, s):
                depth[1] = 0
            assert 0 <= depth[1] <= depth[0] <= N
            self.depths[f, s] = tuple(depth)
            return self.depths[f, s]

        result = visit(*self.root)
        del visit
        return result

    def masks(self, f, s):
        g = MASKS
        for b in bits(s):
            g &= self.layers[b.bit_length()-1][f]
            if not g:
                break
        return g

    def costs(self, state, goal):
        return {b: 1+max(self.depths[l][goal], self.depths[r][goal])
                for b, l, r in self.actions(*state)}

    def features(self, f, s):
        if (f, s) in self.feature_cache:
            return self.feature_cache[f, s]
        unknown = f | sum(b for b, _, _ in self.successors(s))
        w, n = self.weights, s.bit_count()

        def fixed(t):
            return (unknown ^ f) ^ sum(b for b, _, _ in self.successors(t))

        def mass(t):
            return sum(w[b] for b in bits(t))

        # Variance gained in the fourth-order coefficients by reading a bit.
        # Common factor n^(-2) suppressed, then scores normalized per state.
        free_gain = {b: 0 for b in bits(f)}
        available = []
        for q, odd, weight in self.quads:
            k = q & f
            if k in free_gain:
                free_gain[k] += weight * (n - 2*(odd & s).bit_count())**2
            elif not k:
                available.append((odd, weight))

        vals = {}
        for b, (_, u), (_, v) in self.actions(f, s):
            if b & f:
                balance, p, q, gain = 100, b, b, 1024*free_gain[b]
            else:
                l, r = u.bit_count(), v.bit_count()
                balance, p, q = 200*min(l, r)//n, fixed(u), fixed(v)
                gain = 4096*sum(weight*((odd & u).bit_count()*r - (odd & v).bit_count()*l)**2
                                for odd, weight in available)//(l*r)
            vals[b] = (balance, int(bool(b & f)), w[b],
                       min(mass(p), mass(q)), mass(p)+mass(q), gain)
        peaks = [max(col) or 1 for col in zip(*vals.values())]
        result = {b: tuple(100*a//p for a, p in zip(v, peaks)) for b, v in vals.items()}
        self.feature_cache[f, s] = result
        return result


FEATURES = ('balance', 'free', 'own', 'minimum', 'sum', 'fourth')
STUMPS = [(i, cut) for i in range(len(FEATURES)) for cut in (25, 50, 75, 100)]


def fit(pairs, stumps=STUMPS):
    """Forward stagewise regression on optimal versus suboptimal pairs."""
    columns = [[int(x[i] >= cut) - int(y[i] >= cut) for x, y in pairs]
               for i, cut in stumps]
    errors = [8] * len(pairs)
    weights = [0] * len(columns)
    for _ in range(32):
        def improvement(j):
            xy = sum(a*b for a, b in zip(errors, columns[j]))
            return 2*abs(xy) - sum(abs(b) for b in columns[j]), 1 if xy >= 0 else -1

        j = max(range(len(columns)), key=improvement)
        gain, step = improvement(j)
        if gain <= 0:
            break
        weights[j] += step
        errors = [a-step*b for a, b in zip(errors, columns[j])]
    return [(i, cut, w) for (i, cut), w in zip(stumps, weights) if w]


def training(game, rng, goal):
    live = [k for k, d in game.depths.items() if d[goal]]
    for state in rng.sample(live, min(400, len(live))):
        costs = game.costs(state, goal)
        best = game.depths[state][goal]
        loser = [b for b, c in costs.items() if c > best]
        if loser:
            win = rng.choice([b for b, c in costs.items() if c == best])
            v = game.features(*state)
            yield v[win], v[rng.choice(loser)]


def choose(game, state, policy):
    values = game.features(*state)

    def score(b):
        x = values[b]
        if isinstance(policy, int):
            return x[policy]
        return sum(w for i, cut, w in policy if x[i] >= cut)
    return max((b for b in game.order if b in values), key=score)


def replay(game, policy, goal):
    @cache
    def run(state):
        f, s = state
        if (goal == 0 and not f and s.bit_count() == 1) or (goal == 1 and game.masks(*state)):
            return 0
        move = choose(game, state, policy)
        l, r = next((l, r) for b, l, r in game.actions(*state) if b == move)
        return 1+max(run(l), run(r))
    answer = run(game.root)
    assert answer >= game.depths[game.root][goal]
    del run
    return answer


def make(seed, kind, switch=False, style='random'):
    rng = Random(seed)
    rows = template(rng.sample(range(N), N), switch)
    f = 7
    code = rng.sample(range(1 << (N-f)), (8, 10, 12)[seed%3])
    if style == 'star':
        code = [0, *bits((1 << (N-f))-1)]
    if style == 'mirror':
        code = rng.sample(range(256), 6)
        code += [511 ^ w for w in code]
    if kind == 'flat':
        bank = [[1]*N]
    elif kind == 'weighted':
        bank = [[rng.randint(1, 3) for _ in range(N)]]
    elif kind == 'support':
        bank = [rng.sample([0]*4+[1]*12, N)]
    elif kind == 'double':
        bank = [[1]*N, [rng.choice((-1,1)) for _ in range(N)]]
    game = Game(rows, bank, f, code)
    Random(9000+seed).shuffle(game.order)
    return game


KINDS = ('flat', 'weighted', 'support', 'double')


def train():
    pairs = [[], []]
    rng = Random(111)
    for seed in range(24):
        game = make(seed, KINDS[seed%4])
        game.solve()
        for i in (0, 1):
            pairs[i].extend(training(game, rng, i))
    policies = [fit(p) for p in pairs] + [fit(pairs[1], STUMPS[:-4])]
    print('training pairs', len(pairs[0]), len(pairs[1]))
    for model in policies:
        print([(FEATURES[i], cut, w) for i, cut, w in model])
    return policies


def experiments(learned):
    policies = learned + [0, 2, 5]
    total = []
    print('optID ID HS | optHS ID HS ablated balance own fourth | different first')
    for flag, style in [(False, 'random'), (True, 'random'), (True, 'mirror'), (True, 'star')]:
        for kind in KINDS:
            result = []
            for seed in range(100, 106):
                g = make(seed, kind, flag, style)
                ident, sign = g.solve()
                diff = int(sign > 0 and choose(g, g.root, policies[0]) != choose(g, g.root, policies[1]))
                result.append([ident, *[replay(g, p, 0) for p in learned[:2]],
                               sign, *[replay(g, p, 1) for p in policies], diff])
            total.extend(result)
            print('switched' if flag else 'Walsh', style, kind, *(sum(c) for c in zip(*result)))
    print('total', *(sum(c) for c in zip(*total)))
    print('HS vs ID on HS', *(sum((a[5]>a[4])-(a[5]<a[4]) == i for a in total) for i in (-1, 0, 1)))


def quotient_count(g, f, s):
    """Independent radius-one test for the 12-active Walsh witness only."""
    support = sum(b for b, weight in g.weights.items() if weight)
    assert support.bit_count() == 12 and threshold(g.bank[0], 1, N) == 9
    active = support & ~f
    affine = {(r ^ sign) & active for r in g.rows for sign in (0, ALL)}
    forbidden = set()
    for t in bits(s):
        c = g.code[t.bit_length()-1] & active
        for error in [0, *bits(active)]:
            forbidden.add(min(c ^ error ^ a for a in affine))
    n = active.bit_count()
    return ((1 << n)-len(forbidden)*len(affine)) << (N-n)


def adversary(learned):
    perm = [11, 2, 7, 10, 0, 4, 15, 14, 6, 5, 13, 8, 12, 3, 1, 9]
    x = [int(j not in (0, 5, 10, 13)) for j in range(N)]
    g = Game(template(perm), [x], 4, [1698, 1444, 3575, 3253, 3670, 3041, 3815, 4093])
    assert g.solve() == (7, 1)
    for state in g.depths:
        assert quotient_count(g, *state) == g.masks(*state).bit_count()
    print('adversary', *(choose(g, g.root, p).bit_length()-1 for p in learned))
    for b, l, r in g.actions(*g.root):
        counts = [g.masks(*a).bit_count() for a in (l, r)]
        costs = [g.costs(g.root, i)[b] for i in (0, 1)]
        if b == 1024:
            assert counts == [16384, 4096] and costs == [8, 1]
            assert g.masks(*l) & (1 << 16) and g.masks(*r) & (1 << 80)
        else:
            assert min(counts) == 0 and costs[1] == 2
        print(b.bit_length()-1, *counts, *costs)


def swaps(learned):
    # Even rows always Walsh. Odd rows use Walsh or a switched template.
    # For a flat 32-vector the repeated bent mask passes for every orientation.
    flat = [1]*N
    bent = sum(1 << j for j in range(N) if (j & 3 == 3) ^ (j & 12 == 12))
    limit = threshold(flat*2, 1, 32)
    assert all(2*abs(N-2*(r ^ bent).bit_count()) <= limit for r in template(range(N)))
    # On the switched odd template this seven-position partial signing suffices.
    support = sum(1 << j for j in (0, 1, 2, 3, 4, 8, 12))
    assert all(abs(7-2*((r ^ 1) & support).bit_count()) <= 3
               for r in template(range(N), True))
    print('paired flat 16 0')
    for switch in (False, True):
        results = []
        for seed in range(64):
            perm = Random(300+seed).sample(range(N), N)
            even, odd = template(perm), template(perm, switch)
            g = Game(odd, [flat], N, [0])
            a, b = passing(even, [flat], 32), passing(odd, [flat], 32)

            def depth(policy):
                f = ALL
                while f:
                    f ^= choose(g, (f, 1), policy)
                    t = b
                    for q in bits(f):
                        t &= translate(t, q)
                        if not t:
                            break
                    if t:
                        # Every assignment on observed positions admits a joint mask.
                        assert (ALL ^ f).bit_count() <= 10
                        known = ALL ^ f
                        while True:
                            assert a & translate(t, known)
                            if not known:
                                break
                            known = (known-1) & (ALL ^ f)
                        return N-f.bit_count()
                raise AssertionError
            depths = [depth(p) for p in learned[:2]+[5]]
            assert min(depths) >= (7 if switch else 8)
            if not switch:
                assert depths[1] == 8
            results.append(depths)
        print('paired active', 'switched' if switch else 'Walsh',
              *[(min(c), sum(c), max(c)) for c in zip(*results)])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to check all certificates')
    models = train()
    adversary(models)
    swaps(models)
    experiments(models)
