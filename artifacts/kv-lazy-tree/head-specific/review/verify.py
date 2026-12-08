"""Exact enumeration of two independently proposed heads and one shared tape.

The four labels stand for equal-probability continuous bins. All thresholds
and all queries made by this example are measurable in those bins.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from functools import lru_cache

M = 4
N = 3
ROWS = range(N)
BINS = range(1, M + 1)
WEIGHTS = ((1, 2, 1), (1, 1, 3))
# multiplier represents inverse tau, so 1 -> tau=1, 2 -> tau=1/2.
A, B, C, D = (0, 1), (1, 1), (0, 2), (1, 2)
ZERO = (0,) * N

def cuts(request):
    h, multiple = request
    return tuple(min(M, x * multiple) for x in WEIGHTS[h])

def next_request(history):
    # The first two component requests are an indivisible simultaneous request.
    if len(history) < 2:
        return (A, B)[len(history)]
    first, second = history[0][1], history[1][1]
    if len(history) == 2:
        # Uses the mark bin of a hit and both an interior and an exterior row.
        return C if second[0] or second[2] == 2 else D
    third_req, third = history[2]
    if len(history) == 3:
        if third[1] == 3 or (sum(bool(v) for v in third) == 1 and not first[0]):
            return None
        return D if third_req == C else C
    fourth = history[3][1]
    if len(history) == 4 and any(fourth[i] and third[i] for i in ROWS):
        return A if second[0] else B
    return None

def dense(tape, silent=frozenset()):
    history = ()
    while (request := next_request(history)) is not None:
        q = cuts(request)
        hits = tuple(tape[i] if i not in silent and tape[i] <= q[i] else 0
                     for i in ROWS)
        history += ((request, hits),)
    return history

def ever(history, indices):
    return any(hits[i] for _, hits in history for i in indices)

@lru_cache(None)
def first_proposal(a, b, p):
    # Tabulate a conditional density directly over the possible target bins.
    # Each b<u<=p requires all of its prior mass in the proposal branch.
    d = F(p - a, M - a)
    lower = {u: 1 / (d * (M - b)) for u in range(b + 1, p + 1)}
    upper = range(max(b, p) + 1, M + 1)
    left = F(1) - sum(lower.values())
    if upper:
        lower.update((u, left / len(upper)) for u in upper)
    assert sum(lower.values()) == 1
    return tuple((u, prob) for u, prob in lower.items() if prob)

def upper_options(b):
    return tuple((u, F(1, M - b)) for u in range(b + 1, M + 1))

def multiply(xs):
    result = 1
    for value in xs:
        result *= value
    return result

def checks():
    true = Counter()
    for tape in product(BINS, repeat=N):
        true[(dense(tape), tape)] += F(1, M**N)
    got = Counter()
    examples = Counter()
    schedules = Counter()

    def run(proposals, tape, past, history, rejected, flags, probability):
        request = next_request(history)
        if request is None:
            b = tuple(max(row) for row in zip(*past))
            options = [((u, 1),) if u else upper_options(b[i]) for i, u in enumerate(tape)]
            for part in product(*options):
                final = tuple(x[0] for x in part)
                got[(history, final)] += probability * multiply(x[1] for x in part)
            for flag in flags:
                examples[flag] += probability
            schedules[tuple(req for req, _ in history)] += probability
            return
        h, _ = request
        q = cuts(request)
        options = []
        for i in ROWS:
            yes = proposals[h][i] <= q[i]
            if tape[i] or not yes:
                options.append(((tape[i], 1),))
            else:
                options.append(first_proposal(past[h][i], max(p[i] for p in past), q[i]))
        after = list(past)
        after[h] = tuple(max(x, y) for x, y in zip(after[h], q))
        for part in product(*options):
            new_tape = tuple(x[0] for x in part)
            hits = tuple(new_tape[i] if new_tape[i] <= q[i] else 0 for i in ROWS)
            new_rejected = rejected | frozenset(i for i in ROWS if not tape[i] and new_tape[i] > q[i])
            new_flags = set(flags)
            if new_rejected - rejected:
                new_flags.add("rejection resolved")
            if any(i in rejected and hits[i] and proposals[h][i] > q[i] for i in ROWS):
                new_flags.add("rejected row later hits on own proposal miss")
            if any(hits[i] and proposals[h][i] > q[i] for i in ROWS):
                new_flags.add("some true hit on own proposal miss")
            if any(q[i] == M and old_req[0] == h and old_hits[i] and cuts(old_req)[i] < M
                   for old_req, old_hits in history for i in ROWS):
                new_flags.add("light hit promoted to heavy")
            if any(old_req[0] != h and hits[i] and old_hits[i]
                   for old_req, old_hits in history for i in ROWS):
                new_flags.add("two-head overlap")
            run(proposals, new_tape, tuple(after), history + ((request, hits),),
                new_rejected, frozenset(new_flags), probability * multiply(x[1] for x in part))

    for z in product(BINS, repeat=2 * N):
        run((z[:N], z[N:]), ZERO, (ZERO, ZERO), (), frozenset(), frozenset(), F(1, M**(2*N)))
    assert got == true and sum(got.values()) == 1
    assert all(examples[x] > 0 for x in (
        "rejection resolved", "rejected row later hits on own proposal miss",
        "some true hit on own proposal miss", "light hit promoted to heavy", "two-head overlap"))
    assert len(schedules) > 2
    print("independent proposal vectors", M**(2*N), "distinct completed joint outcomes", len(got))
    print("adaptive schedules", len(schedules), "lengths", sorted({len(s) for s in schedules}))
    print("event probabilities", {k: str(v) for k, v in sorted(examples.items())})
    for mask in ((0,), (0, 1), (1, 2)):
        R = frozenset(mask)
        observed = sum(prob for (hist, _), prob in got.items() if ever(hist, R))
        outside = sorted(set(ROWS) - R)
        predicted = F(0)
        for u in product(BINS, repeat=len(outside)):
            tape = [M] * N
            for i, value in zip(outside, u):
                tape[i] = value
            shadow = dense(tape, R)
            survival = multiply(1 - F(max(cuts(req)[i] for req, _ in shadow), M) for i in R)
            predicted += (1 - survival) / M**len(outside)
        assert predicted == observed
        print("region", mask, "actual hit = shadow evaluation =", observed)
    p = F(1, 4)
    actual_trigger = shadow_trigger = hits = discrepancy = F(0)
    for z0, z1 in product(BINS, repeat=2):
        true_hit = z0 == 1
        actual = z1 == 1 or true_hit
        shadow = z1 == 1
        actual_trigger += F(actual, M**2)
        shadow_trigger += F(shadow, M**2)
        hits += F(true_hit, M**2)
        discrepancy += F(actual and not shadow, M**2)
    assert (actual_trigger, shadow_trigger, hits, discrepancy) == (2*p-p*p, p, p, p*(1-p))
    print("one-row head-1 actual, shadow, true region, exceptional =", actual_trigger,
          shadow_trigger, hits, discrepancy)

if __name__ == "__main__":
    checks()
