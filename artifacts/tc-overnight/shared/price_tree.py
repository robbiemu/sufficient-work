"""Single-budget certificates for a binary additive loss table.

Only one cap-limited construction per projection in the supplementary study.
The verifier checks a supplied finite partition. It never solves a search.
"""
from fractions import Fraction as F
from heapq import heappush, heappop
from time import perf_counter

from frontier import evaluate, reduce_choices, rate


MAX_TREE = 12_001


def limit(rec):
    r = rec["results"]
    t,b = r["tiled"],r["row"]
    left = 50_000_000-r["expanded"]
    assert t["start_work"]==50_000_000 and b["start_work"]==left+b["expanded"]
    assert t["expanded"]+t["control_expanded"]+b["expanded"]==r["expanded"]
    assert 0<=left<=50_000_000 and b["control_expanded"]==0
    assert 1_000_000-t["output_points"]-64==b["start_slots"]
    allowed = min(MAX_TREE, left//4, (b["start_slots"]-b["reserve"]-64)//4)
    return max(0,allowed)


def prep(rows):
    base, choices = reduce_choices(rows)
    choices.sort(key=rate, reverse=True)
    return base, choices


def make(base, steps, budget, cap, tick=lambda:None):
    # Every objective is measured in integer table ticks. Rounding B down is exact.
    assert type(cap) is int and 1<=cap<=MAX_TREE
    b,a,mask = base
    budget = F(budget)
    allowed = budget.numerator//budget.denominator - b
    if allowed < 0:
        return dict(tree=[-1], candidate=None, peak=0, checks=0)
    best, todo, tree = (0,0,0), [], []
    bits = [1<<j for j in range(len(steps))]
    peak = checks = 0

    def visit(yes,no,spent,gain):
        nonlocal best,peak,checks
        assert len(tree)<cap
        node = len(tree)
        tree.append(-1)
        if spent>allowed:
            return
        rem = allowed-spent
        free = yes|no
        chosen,score = yes,gain
        pivot = -1
        upper = None
        for j,((c,v,_),bit) in enumerate(zip(steps,bits)):
            checks += 1
            if free&bit:
                continue
            if rem>=c:
                chosen |= bit
                rem -= c
                score += v
            elif pivot<0:
                # The fractional optimum stops here. Continue looking for
                # one feasible mask by fitting smaller items below the break.
                upper,pivot = score+v*rem//c,j
        if pivot<0:
            # All free items fit. The zero price gives the exact bound.
            upper = score
        best = max(best,(score,rem,-chosen))
        tree[node] = -2-pivot if pivot>=0 else 0
        assert upper>=score
        if upper>best[0]:
            assert pivot>=0
            heappush(todo,(-upper,node,pivot,yes,no,spent,gain))
            peak = max(peak,len(todo))

    visit(0,0,0,0)
    while todo and -todo[0][0]>best[0] and len(tree)+2<=cap:
        tick()
        _,node,pivot,yes,no,spent,gain = heappop(todo)
        c,v,_ = steps[pivot]
        bit = bits[pivot]
        assert not ((yes|no)&bit)
        tree[node] = (pivot+1,len(tree))
        visit(yes,no|bit,spent,gain)
        visit(yes|bit,no,spent+c,gain+v)
    sel = -best[2]
    for i,(_,_,row) in enumerate(steps):
        if sel & bits[i]:
            mask ^= 1<<row
    return dict(tree=tree, candidate=format(mask,"x"),peak=peak,checks=checks)


def verify(rows, base, steps, budget, proof, cap):
    """Check witnesses, all disjoint leaves and one interval of exactness."""
    b,a,_ = base
    budget = F(budget)
    allowed = budget.numerator//budget.denominator-b
    tree = proof["tree"]
    assert 1<=len(tree)<=cap<=MAX_TREE
    assert 4*len(tree)<=4*cap
    if allowed<0:
        assert proof["candidate"] is None and tree==[-1]
        return dict(status="infeasible", from_tick=b)
    mask = int(proof["candidate"],16)
    cost,loss,_ = evaluate(rows,mask)
    assert b<=cost<=budget and loss<=a
    gain = a-loss
    todo = [(0, frozenset(), frozenset())]
    seen = set()
    top = end = None
    leaves = checks = 0
    while todo:
        node,yes,no = todo.pop()
        assert 0<=node<len(tree) and node not in seen
        seen.add(node)
        token = tree[node]
        if type(token) is not int:
            assert type(token) in (tuple,list) and len(token)==2
            label,lhs = token
            assert type(label) is type(lhs) is int and lhs>node
            key = label-1
            assert 0<=key<len(steps) and key not in yes and key not in no
            todo.append((lhs,yes,no|{key}))
            todo.append((lhs+1,yes|{key},no))
            continue
        leaves += 1
        assert token<=0
        if token==-1:
            need = sum(steps[j][0] for j in yes)
            checks += len(yes)
            assert need>allowed
        else:
            if token==0:
                den,num = 1,0
            else:
                j = -token-2
                assert 0<=j<len(steps)
                den,num,_ = steps[j]
            intercept = 0
            for j,(c,v,_) in enumerate(steps):
                if j in no:
                    continue
                margin = den*v-num*c
                if j in yes or margin>0:
                    intercept += margin
            checks += len(steps)
            upper = (intercept+num*allowed)//den
            top = upper if top is None else max(upper,top)
            if not num:
                if upper<=gain:
                    continue
                need = 0
            else:
                # If an integer gain above the witness is possible anywhere
                # in this leaf, price*extra+intercept must cover gain+1.
                need = -((intercept-den*(gain+1))//num)
        end = need if end is None else min(end,need)
    assert len(seen)==len(tree)==2*leaves-1
    assert gain<=top
    exact = gain==top
    assert exact==(end is None or end>allowed)
    return dict(status="exact" if exact else "open",lower=max(0,a-top),
                first=loss,second=cost, leaves=leaves, checks=checks,
                before_tick=None if not exact or end is None else b+end)


def solve(rows, budget, cap=MAX_TREE):
    """Pure exact on-demand interface. A proof with a gap is only a bracket."""
    if not __debug__:
        raise RuntimeError("enable assertions")
    t = perf_counter()
    base,steps = prep(rows)
    a = perf_counter()
    proof = make(base,steps,budget,cap)
    b = perf_counter()
    check = verify(rows,base,steps,budget,proof,cap)
    return dict(proof=proof,check=check,setup_s=a-t,search_s=b-a,verification_s=perf_counter()-b)
