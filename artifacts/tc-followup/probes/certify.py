"""Rational, decision-only interface for a pair of supplied membership lists.

Use any positive tolerance. For exact observations this proves a stronger
claim on a neighborhood. No displayed floating lower bound or trial is trusted.
"""
from fractions import Fraction as Q
import checked_screen as checked
import screen as archived
from diagnostic import _fraction


def certify(bank, first, second, visible=archived.ZERO, *, trials=(1,)):
    """Return a positive rational lower bound, or unknown. No float suggestions.

    Supply a checked_screen.Gram of hidden observations. Supply (X,Y,Z) as
    exact visible squared norms and cross term, zero if there is no such block.
    This API deliberately does not certify equality at the angular boundary.
    """
    if type(bank) is not checked.Gram or bank.e<=0:
        raise ValueError("need checked observations with positive error allowance")
    first,second = checked.ids(first),checked.ids(second)
    v = checked.moments(visible,set(first)==set(second))
    c,d = archived.weights(first,second)
    if not bank.ok:
        return dict(answer="unknown",reason="inconsistent center")
    for trial in trials:
        t = _fraction(trial)
        bound = bank.support(c,d,t,v)
        if type(bound) is not Q:
            raise ArithmeticError("expected rational margin")
        if bound>0:
            return dict(answer="guaranteed",trial=t,lower=bound)
    return dict(answer="unknown",reason="no strict positive support")


def test():
    eye = [[int(i==j) for i in range(4)] for j in range(4)]
    bank = checked.Gram([[0]*4]*64,[0]*64,eye,Q(1,1024))
    a,b = range(16),range(1,17)
    assert certify(bank,a,b,(141.,141.,112.8))["answer"]=="unknown"
    for x in (1.,2.**1023,2.**-1074,Q(2)**4096,Q(2)**-4096):
        g = certify(bank,a,b,(x,x,x),trials=(1.,))
        assert g["answer"]=="guaranteed" and g["lower"]==Q(4,25)*Q(x)
        for y in (-x,Q(x)*Q(4,5)):
            assert certify(bank,a,b,(x,x,y))["answer"]=="unknown"
    print("exact rational bounds at five magnitudes, equality and opposition, float regression passed")


if __name__=="__main__":
    test()
