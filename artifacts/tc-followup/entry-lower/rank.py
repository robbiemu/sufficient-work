"""Pay through the fourth-shallowest actual common outsider only for the proof."""
from conflict import Pair
from bounds import price
from reader import IDS


def rebate(d, r, base, common):
    slots = sorted((r-base[i] for i in common if d[i] == r and base[i] < r),
                   reverse=True)
    return sum(slots[:3])+sum(r-base[i] for i in IDS
                              if i not in common and d[i] == r and base[i] < r)


class Fourth(Pair):
    def qualifying(self, p, common, active, r, l, base):
        huge = 64*l
        if sum(p[i] == r for i in common) < 4:
            return huge
        return price(p, common, active, r, l, False, cap=3)-rebate(p, r, base, common)

    def last(self, base, common, l):
        return 64*l-rebate([l]*64, l, base, common)
