"""Run from artifacts/h-paley/parity/orbits via PYTHONPATH=. python3 -B path/to/formal_cases.py."""
from collections import Counter, defaultdict
from boundary import canonical, key
from klein import P, PERMS, KLEIN, require, signs_and_diagonal, transport

W=(0,0,0,0,8)
def chi(x):
    require(x%q!=0)
    return 1 if x%q in squares else -1

def inv(x):
    return pow(x,-1,q)

def R(x):
    return inv(1-x)

def signs(edge):
    x,y=edge
    return chi(x),chi(x-1),chi(y),chi(y-1),chi(y-x)

def det(x,y):
    return 1 if x==q else -1 if y==q else x-y

def normalize(edge,p):
    marks=(q,0,1)+edge
    x,y,t,c,z=(marks[p.index(i)] for i in P)
    def f(w):
        return (det(w,y)*det(t,x)*inv(det(w,x)*det(t,y)))%q
    return f(c),f(z)

def check_parity(t,w):
    # n/4 is even, so source correction vanishes
    n=q+1
    require((n+sum(w))%16==0)
    d=[sum(1 for j in P[1:] if t[i][j]==1) for i in P]
    c=[sum(d[j] for j in P[1:] if t[i][j]==1)-d[i]*(d[i]-1)//2 for i in P]
    require(((n+sum(w))//16-sum((d[i]+c[i])*((n+w[i])//8) for i in P[1:]))%2==0)

def normalize_all(triple):
    x,y,z=triple
    require(x*y*z%q==1)
    b=(x*y-1)*inv(y-1)%q
    a=x*inv(b)%q
    source=(a,inv(b))
    print('triple',triple,'source',source)
    require(signs(source)==(-1,1,-1,1,tau))
    t,d=signs_and_diagonal(signs(source))
    require(d==(0,0,0,4,4))
    orbit=canonical(q,*source)
    require(orbit not in orbits)
    orbits[orbit]=triple
    for perm in PERMS:
        m,s,bits=transport(t,perm)
        e=normalize(source,perm)
        require(signs(e)==bits)
        w=[0]*5
        for i in P:
            w[perm[i]]=s[i]*(W[i]+(m-1)*d[i])
        check_parity(signs_and_diagonal(bits)[0],w)
        require(labels.setdefault(e[0],w[4])==w[4])
        require(labels.setdefault(e[1],w[3])==w[3])
        require(edges.setdefault(e,tuple(w))==tuple(w))

def replay(p,t):
    global q,squares,tau,edges,labels,orbits
    q=p
    tau=1 if p%32==23 else -1
    squares={i*i%q for i in range(1,q)}
    edges,labels,orbits={},{},{}
    if t is None:
        U=((24,40,48),(15,24,57),(15,48,64))
        shared={15,24,48}
    else:
        u=(-1-t)%q
        require(t!=u and (t*t+t+2)%q==0)
        require(all(chi(v)==-1 and chi(v-1)==1 for v in (t,u)))
        a,h=(t,u) if tau==1 else (inv(t),inv(u))
        x,y=inv(-a),inv(-h)
        U=((x,x,a*a%q),(y,y,h*h%q),(x,y,inv(x*y)))
        shared={x,y}
    print('q',p,'t',t)
    for triple in U:
        normalize_all(triple)
    rights=shared|{R(x) for x in shared}|{R(R(x)) for x in shared}
    core={e for e,v in edges.items() if v==W and e[1] in rights}
    print('distinct normalizations',len(edges),'formal history size',sum(v==W for v in edges.values()))
    require(len(edges)==(360 if t is None else 240))
    require(len(core)==(36 if t is None else 24))
    for i in [0,1]:
        family=defaultdict(lambda:defaultdict(set))
        for e in core:
            family[e[i]][canonical(q,*e)].add(e)
        for k,groups in family.items():
            require(len(groups)==2)
            for G in groups.values():
                require(len(G)==2)
                a,b=sorted(G)
                require(any(normalize(a,p)==b for p in KLEIN[4-i]))
        print('left' if i==0 else 'right',sorted(family))
    print('orbit counts',sorted(Counter(canonical(q,*e) for e in core).items()))
    physical=Counter(key(q,*e) for e in core)
    k=(q-7)//8
    target=(k+1,k,k,k,-1)
    print('physical keys',len(physical),'target hits',physical[target])
    require(physical[target]==0)
    if t is not None:
        vals=[t,u,-t%q,t*t%q,u*u%q]
        print('physical F', [(x,8*key(q,x,3 if x==2 else 2)[0]+7-q) for x in vals])

replay(71,None)
replay(71,31)
replay(599,129)
