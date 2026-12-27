"""The fixed order and two width-dependent comparison rules."""
from service import METHODS

DISPATCH = ("bank_price", "bank_mask")
OPTIONS = METHODS + DISPATCH
EXTRA = ("width-test.md","norm_split.py","wide_trial.py","wide_rules.py",
         "test_norm.py","test_products.py","routes.json")


def rule(name,k):
    if name=="bank_price":
        return "bounded_price" if k>8192 else "direct"
    if name=="bank_mask":
        return "decision" if k>8192 else "global"
    assert name in METHODS
    return name


def schedule(pos,r):
    n = len(OPTIONS)
    j = (pos+(r//2)*(n//2)) % n
    order = OPTIONS[j:]+OPTIONS[:j]
    return order if r%2==0 else order[::-1]
