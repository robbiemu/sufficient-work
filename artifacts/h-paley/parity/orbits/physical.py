"""Run with PYTHONPATH=. from artifacts/h-paley/parity/orbits."""
from boundary import key, canonical
from klein import require

def run(p):
    squares={i*i%p for i in range(1,p)}
    R=lambda x:pow(1-x,-1,p)
    def rot(x,k):
        for _ in range(k%3):x=R(x)
        return x
    F={x:8*key(p,x,2 if x!=2 else 3)[0]+7-p for x in range(2,p)}
    C={x for x in F if x not in squares and x-1 in squares}
    target=((p+1)//8,)+((p-7)//8,)*3+(-1,)
    na=nr=0
    orbs={}
    for a in C:
        for z in C-{a}:
            b=pow(z,-1,p)
            U=tuple(rot(a,i)*rot(b,-i)%p for i in range(3))
            tests=(F[a]==F[b]==8 and all(F[r]==0 for r in U))
            require(tests==(key(p,a,z)==target))
            na+=1
            if not tests:continue
            nr+=1
            h=canonical(p,a,z)
            lst={(rot(x,j),rot(r,j)) for i,r in enumerate(U) for j in range(3)
                  for x in (rot(a,i),rot(b,-i))}
            require(orbs.setdefault(h,lst)==lst)
    for orbit,lst in orbs.items():
        physical={(a,z) for a in C for z in F.keys()-C
                  if F[a]==8 and F[z]==0 and key(p,a,z)==target and canonical(p,a,z)==orbit}
        require(physical==lst)
        eq={a for a,z in lst if R(a)==a}
        for a in eq:
            rights={z for c,z in lst if c==a}
            def klein(z):
                 return {a*pow(z,-1,p)%p,(z-a)*pow(z-1,-1,p)%p,
                         a*(z-1)*pow(z-a,-1,p)%p}
            require(len(rights)==9)
            require(all(len(klein(z)&rights)==2 for z in rights))
    print(p,'critical sources',na,'hits',nr,'orbits',sorted((h,len(E)) for h,E in orbs.items()))
for p in (71,151,199,599):run(p)
