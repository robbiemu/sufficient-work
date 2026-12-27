"""Regression tests for preparation shared across projections in an earlier prefix."""
import unittest

from analyze import Group
from prefix import account


def visit(name, start, initial=False, repeated=False):
    def call(side, mode, index, clock):
        return dict(side=side,mode=mode,request=index,pieces=[dict(ns=dict(clock,total=sum(clock.values())+2))])

    calls = [call("both","bounds",0,dict(code=8,widen=6))] if initial else []
    calls.append(call("both","exact",start,dict(code=0 if initial else 3,split=7)))
    if repeated:
        calls.append(call("first","exact",start+1,dict(code=0,split=0)))
    arm = dict(method=name,calls=calls,ordinary=len(calls))
    return dict(passes=[[arm]])


class SharedInputs(unittest.TestCase):
    layout = {k:("",name,64,64) for k,name in zip("qkvo",("shared",)*3+("other",))}

    def test_both_halves_and_two_consumers(self):
        # q prepares both halves at 3. k and v need them at 1 and 2.
        # Charge each clock once, even when two consumers use both halves.
        rows = {x:visit("cost_first",t,repeated=True) for x,t in zip("qkvo",[3,1,2,1])}
        add, events = account(rows,self.layout)
        self.assertEqual(add,{("cost_first",0):[12,12]+[0]*62})
        self.assertEqual(len(events),3)
        self.assertTrue(all(e["consumers"]==["k","v"] for e in events))

    def test_codes_already_available(self):
        rows = {x:visit("bounded_price",t,initial=True) for x,t in zip("qkvo",[3,1,2,1])}
        add, events = account(rows,self.layout)
        self.assertEqual(add,{("bounded_price",0):[9,9]+[0]*62})
        self.assertEqual([e["stage"] for e in events],["split","overhead"])

    def test_boundary_does_not_share(self):
        rows = {x:visit("decision",1,initial=True) for x in "qkvo"}
        # Later calls in the first map ran on a deep copy of the bank.
        rows["q"]["passes"][0][0]["ordinary"] = 1
        rows["q"]["passes"][0][0]["calls"][1]["request"] = 65
        self.assertEqual(account(rows,self.layout),({},[]))

    def test_only_candidate_pays(self):
        g = Group()
        for a in g.arms["decision"]:
            a.raw[0] = 4
            a.carry[0] = 3
        for a in g.arms["direct"]:
            a.free[0] = 6
            a.carry[0] = 8
        self.assertEqual(g.gaps("decision",1,"free",("direct",)),[-1]*4)


if __name__ == "__main__":
    unittest.main()
