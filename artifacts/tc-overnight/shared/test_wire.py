"""Cross-check tiny rate/error indices against literal choices and pruned ties."""
from fractions import Fraction as F
import random
import wire as w


def all_points(x,arms):
    return [w.realize(x,(int(k,2)<<x["g"])+i) for k in arms for i in range(1<<x["g"])]


def boundary(points):
    ans = []
    for p in sorted({p[:3] for p in points}):
        if not any(c<=p[0] and b<=p[1] and a<=p[2] for c,b,a in ans):
            ans.append(p)
    return ans


def test():
    rng = random.Random(932041)
    runs = points = queries = 0
    for g in range(1,10):
        for t in range(8):
            arms = ["00","11"] if t%2 else ["00","01","10","11"]
            rates = [sorted((rng.randrange(3200,4400),rng.randrange(3200,4400))) for _ in range(g)]
            if t==1:
                rates = [(4096,4129)]*g
            if t==2:
                rates = [(3200,3201)]*g
            tables = {a:[[[rng.randrange(7) for _ in range(2)] for _ in range(2)]
                         for _ in range(g)] for a in arms}
            x = dict(g=g,m=g*64,k=16,arms=arms,tables=tables,rates=rates)
            full = dict(base=all_points(x,arms[:1]),joint=all_points(x,arms))
            for pol,pts in full.items():
                x[pol] = [(b,a) for b,a,_,_ in w.curve(pts,None)]
            x["middle"] = F(x["base"][0][0]+x["base"][-1][0],2)
            obj = w.build(x)
            assert obj["complete"] and obj["verified"]>0
            assert not w.build(x,held=0)["complete"]
            assert not w.build(x,work=1)["complete"]
            for pol,pts in full.items():
                book = obj["books"][pol]
                cut = w.unpack(x,book)
                assert [p[:3] for p in cut] == boundary(pts)
                summary = obj["results"][pol]
                lim = summary["all_answers"]
                for budget in (w.cap(x,13),w.cap(x,14),w.cap(x,15),lim-1,lim):
                    assert (x[pol]==[(b,a) for b,a,_,_ in w.curve(pts,budget)]) == (budget>=lim)
                    for u in (-1,x["middle"],1000):
                        lhs,rhs = w.optimum(pts,u,budget),w.optimum(cut,u,budget)
                        assert (lhs is None)==(rhs is None)
                        if lhs:
                            assert lhs[:3]==rhs[:3]
                        queries += 1
                points += len(pts)
            runs += 1
    print("synthetic",runs,"masks",points,"queries",queries)
    for i in (1,0):
        x = w.acquire(i)
        assert x["g"]<=14
        result = w.build(x)
        print("small",i,x["g"],result["exhaustive"],result["results"]["joint"]["all_answers"])


if __name__=="__main__":
    test()
