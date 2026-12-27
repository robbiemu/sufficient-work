"""Exact integer margin checks and binary32 dot checks for the changed query."""
from fractions import Fraction as Q
from itertools import permutations
from struct import pack,unpack

from same_function import D,S,delta


def rnd(x):
    return unpack("!f",pack("!f",x))[0]


def main():
    assert 1+4+1024+1024+225+25+1==2304
    u = Q(1,1<<24)
    guard = (1-u)**(-200)
    assert Q(1064,1063)>guard
    levels = [2*i+delta*(i<=16) for i in range(1,65)]
    head = sorted(Q(a*a,a*a+delta*delta) for a in levels)
    minimum = min(y/x for x,y in zip(head,head[1:]))
    assert minimum>guard**2
    print("head squared ratio minimum",minimum)
    print("certified ppm above one for head",max(k for k in range(50) if (1+Q(k,10**6))**2<minimum))
    print("whole ppm bound for required margin",max(k for k in range(50) if 1+Q(k,10**6)<guard)+1)
    count = 0
    for a in levels:
        f = a/(D*32)
        for j in range(1,1065):
            z = 3*j/S
            assert f+z<2**-11
            for x,y,w in permutations((f,-f,z)):
                assert rnd(rnd(x+y)+w)==z
                count += 1
    print("binary32 three-term order checks",count)
    for i,j in [(1,52),(64,53)]:
        f = levels[i-1]/(D*2)
        old = rnd(rnd(rnd(f+3*j/S)-f)/1.5)
        new = rnd(rnd(rnd(f/16+3*j/S)-f/16)/1.5)
        assert new==2*j/S
        print("ID, level and old and new effective levels",i,j,old*S/2,new*S/2)


if __name__=="__main__":
    assert __debug__
    main()
