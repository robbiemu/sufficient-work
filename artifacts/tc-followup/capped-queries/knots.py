"""A floating search only proposes the half-angle tangents."""
from math import acos, cos, sin, tan, sqrt, pi
import json

N=10**14
T,C,H=.25,sqrt(15)/4,sqrt(.1)
BETA=acos(T)
RIGHT=pi/2


def loss(x,y):
    if x==y:
        return 0.
    delta=y-x
    sine,cosine=sin(delta),cos(delta)
    shift=T*(1-cosine)
    first=shift+min(C,(H-T*sin(y))/cos(y))*sine
    second=(-shift+min(C,(H+T*sin(y))/cos(y))*sine if y<=BETA else cos(x)-T)
    third=T*(1-cos(y)/cos(x)) if x<=BETA else shift+C*sine
    return max(first,second,third)


def trial(m,radius):
    left=0.
    cuts=[left]
    for j in range(m):
        if loss(left,RIGHT)<=radius:
            return cuts+[RIGHT]
        a,b=left,RIGHT
        for _ in range(51):
            mid=(a+b)/2
            if loss(left,mid)<=radius:
                a=mid
            else:
                b=mid
        left=a
        cuts.append(left)
    return cuts


def propose(m):
    a,b=0.,2.
    for _ in range(51):
        mid=(a+b)/2
        if trial(m,mid)[-1]==RIGHT:
            b=mid
        else:
            a=mid
    cuts=trial(m,b)
    assert len(cuts)==m+1 and cuts[-1]==RIGHT
    return [round(N*tan(x/2)) for x in cuts]


if __name__=='__main__':
    print(json.dumps(dict(denominator=N,knots={m:propose(m) for m in (1,2,4,8,16,64)}),
                     separators=(',',':')))
