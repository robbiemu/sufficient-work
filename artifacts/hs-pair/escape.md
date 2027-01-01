# A sharp signing once the physical factors can be used

Use the [hidden positions](free.md) with public $O_i$, public $(b,x)$ and positive outer row signs. Allow any private bases giving the stated identity or single $4p$-site reflection at each $j$. Supply the field coordinates and maps of that proof by their binary structure constants, or construct them from the specifying polynomial, linear projections and bit. Four polynomially bounded integer products through $A$ or $A^\top$ per block and $\widetilde O(d)$ additional deterministic charged work suffice for the sharp two-flat bound. The product cost is additional. A uniform near-linear charged algorithm for arbitrary row sums would give a charged near-linear selector on this family. The same implication holds for probes alone.

**Find the positions.** Give a transpose product type-zero input $\sqrt m O_0 v$ with $v_{j,w}=c_j1_{w=0}$, using distinct positive integer codes through $m$. Its type-one input is zero. The input entries are integers bounded by $m^2$. At any physical column the output equals $m c_j P_{j,0}[0,x]$, so the magnitude recovers $j$.

**Choose labels and orientations.** In each outer block at each $j$ choose an inner label $w_j$ with $U_j e_{w_j}=e_{w_j}$ and a bit $h_j$. Use the signs
$$
           (-1)^{b h_j} P_{j,0}[w_j,x]
$$
at the latent positions, retaining only one common sign per **outer block**. For input $l=0,1$ (the multiplier $(-1)^{bl}$) and row $r=(a,i,u,z)$ the contribution for this $j$ to the coefficient of the block sign, before outer mixing, is
$$
             2n\chi(a,j)1_{i=h_j\oplus l}1_{w_j=L_j(r)} .
$$
Indeed summing over $b$ chooses the type, and the two tables agree on their selected row by the fixed-label condition.

The bit is needed. Keeping all $h_j=0$ maps the entire energy of the first input into just half the rows and the second input into the other half. In particular the average squared load on the used rows is **two** even when counting only one input. An argument requiring a uniform bound of $1+o(1)$ on this load cannot use that rule.

Assign each $(k,j)$ with $k$ the outer block number and $j$ the integer address of its field element to
$$
                  u_{k,j}=(k+j)\bmod N .
$$
These are distinct for fixed $k$ since $m\le N$. Every value of $u$ is visited exactly $V=Bm/N$ times since $N$ divides $B$. Require $w_j$ to have this assigned first coordinate. A physical inner row $(a,i,u,z)$ within the outer mix sees **at most one** contributing $j$ from any one block. This permits the single remaining sign.

Within each $u$, maintain counts of matches for the $4ms$ row-input pairs $(l,a,i,z)$ at that $u$. On a visit give each pair weight $\exp(\eta\cdot\mathrm{count})$, with $\eta=1/(100\ln(8d))$. For each $j$ try the pair $(w_j,h_j)$ minimizing total matching weight among the $2s$ choices. Try all $m$ proposed labels in the current block simultaneously with one $C$ product. Give it type-one input $\sqrt m O_1 v$ where $v_{j,:}=e_{w_j}$ and type-zero input zero. Applying $O_0^\top/\sqrt m$ to the type-zero result gives $U_j e_{w_j}$ for all $j$. Only entries at the assigned $u$ are needed. On failure the difference from $e_{w_j}$ reveals all forbidden labels at that $u$, because every entry of the reflecting vector on its support is nonzero. In this case choose a minimum among the remaining labels and both bits, using the same weights. Increment the matched counts.

At each visit every row-input pair matches exactly one $(w,h)$ before removing forbidden labels. At least $2(s-4p)$ choices are allowed, so the minimum cost is at most the total weight divided by $2(s-4p)$. The total weight at this $u$ grows by a factor at most $1+(e^\eta-1)/(2(s-4p))$ per visit. Hence the maximum count is at most
$$
       \frac{\ln(4ms)}{\eta}+\frac{(1+\eta)V}{2(s-4p)}
        \le (1+4\eta)\frac{Bm}{2n}
$$
eventually since $4p/s=o(\eta)$, $n=Ns$, and $Bm/n\gtrsim m^2\ln^6 t$.

**Realize the signs.** A second transpose product as in the position step with all codes one and the chosen labels in place of zero gives the rows to copy at the physical positions. The action test used one transpose and one forward product via $C=A D A^\top/t$, so the total is four bounded integer products per block. By the at-most-one property, each of the $2t$ vectors of raw block coefficients divided by $\sqrt d$ has squared norm at most
$$
          (4n^2/d)(1+4\eta) Bm/(2n)=1+4\eta,
           \qquad d=2Bmn .
$$
Use [shared Walsh signing](../../drafts/deterministic-walsh-sign-selection.tex) on these length-$B$ vectors. The resulting peak is at most $\sqrt{2(1+4\eta)\ln(4d)}<\sqrt{2\ln(8d)}$.

**Additional work.** All manipulations of a field index take polylogarithmic time. At fixed $j,u$ one scan of the $4ms$ row-input pairs suffices for all $2s$ costs by accumulating each weight at its one matching choice. Computing the requested entries of $O_0^\top$ only visits $2ms$ physical positions per $j$ at most, by the same grouping. A sparse $v$ with just one site per $j$ contributes at $m$ rows per site under $O_i$, so preparing a product takes $O(t+m^2)$ additions including clearing the array. Each inverse and each preparation can use the raw integer versions of the maps with the known normalization restored afterwards. Including all choices, each outer block takes $\widetilde O(t+m^2s)=\widetilde O(t)$ work outside the products. Choosing the common signs and writing the mask cost $O(d\log(2d))$. Column sign changes and bit splitting on both orientations reduce the four products to $O(\log t)$ ordinary row-sum calls per block. This construction requires the public mixed-label layout and the reflection promise. Its correction of the variance bound does not extend automatically to arbitrary actions.

## A small exact check

Use proxy $s=4,m=8,N=4,n=16,p=1$, width $256$. Between completions keep the entire relative action, two requested rows and a column. Move a copied word into a reflection, or a noncopy word into a Walsh fiber switched away from the requested frequencies. Check every hidden label from one transpose product, the coefficient rule for both orientations and the factor two in the count. These sizes do not test the asymptotic inequalities, the choice of the pool or the adaptive reservation bound.

~~~sh
python3 -B - <<'PY'
from itertools import product
def W(i,j):
    return 1-2*((i&j).bit_count()&1)
def mul(a,b):
    h=0
    while a:
        if a&1:
            h^=b
        a>>=1
        b<<=1
        if b&8:
            b^=11
    return h
def label(r,j):
    a,i,u,z=r
    return 4*u+(z^((mul(a,j)^i*mul(j,mul(j,j)))&3))
J=range(8)
X=range(16)
rows=list(product(J,range(2),range(4),range(4)))
cols=list(product(J,range(2),X))
t=len(rows)
assert all(len({mul(a,b) for b in J})==8 for a in range(1,8))
lab=[[label(r,j) for j in J] for r in rows]
tag=[[W(mul(r[0],j),4) for j in J] for r in rows]
assert max(sum(u==v for u,v in zip(x,y))
           for d,x in enumerate(lab) for y in lab[:d])<=6
r1=rows.index((0,0,1,0))
r2=rows.index((0,1,2,0))
high=[k for k,r in enumerate(rows) if not r[2]]
noncopy=[W(12,x)*(-1 if (x&3)==3 else 1) for x in X]
def P(j,i,y,x,switch):
    e=lab[r2][j]
    h=8 if y==e else e if y==8 else y
    if switch and j==2:
        if h in (2,12):
            h^=14
        return W(h,x)*(-1 if h>=12 and x%4==3 else 1)
    if j==0 and y in (0,1,4,5):
        return W(y,x)*W(y,1)*(-1 if i and (x&5)==0 else 1)
    return W(h,x)
def instance(move,switch):
    slots=[(j^2 if move and j in (0,2) else j,b,x)
           for j,b,x in cols]
    def entry(k,j,b,x):
        i=rows[k][1]
        return tag[k][j]*W(i,b)*P(j,i,lab[k][j],x,switch)
    A=[[entry(k,*c) for c in slots] for k in range(t)]
    packed=[sum((z<0)<<j for j,z in enumerate(r)) for r in A]
    assert all((u^v).bit_count()==t//2
               for d,u in enumerate(packed) for v in packed[:d])
    D=sum(b<<j for j,(c,b,x) in enumerate(cols))
    C=[[t-2*(u^v^D).bit_count() for v in packed] for u in packed]
    vin=[sum(tag[k][j]*(j+1) for j in J if lab[k][j]==0)
         if not r[1] else 0 for k,r in enumerate(rows)]
    assert [abs(sum(a*v for a,v in zip(c,vin))) for c in zip(*A)]==[
             8*(j+1) for j,b,x in slots]
    for j in J:
        count=[[0]*t for l in (0,1)]
        for w,h in product(X,range(2)):
            if j==0 and w in (0,1,4,5):
                continue
            for l in (0,1):
                mask=[(d,W(b,h^l)*P(j,0,w,x,switch))
                      for d,(k,b,x) in enumerate(slots) if k==j]
                for k,r in enumerate(rows):
                    raw=sum(A[k][d]*v for d,v in mask)
                    hit=(r[1]==h^l and lab[k][j]==w)
                    assert raw==32*tag[k][j]*hit
                    count[l][k]+=hit
        if j:
            assert count==[[1]*t,[1]*t]
            assert 32**2*len(J)==t*2*len(X)
    def energy(f):
        z=[(f[x] if j==0 else W(8,x)) if not b else 0
           for j,b,x in cols]
        return sum(sum(a*b for a,b in zip(A[k],z))**2 for k in high)
    obs=(A[r1],A[r2],[r[cols.index((1,0,0))] for r in A],C)
    return obs,energy([W(4,x) for x in X]),energy(noncopy)
x,a,_=instance(False,False)
y,b,c=instance(True,False)
z,_,d=instance(True,True)
assert x==y==z
assert (a,b,c,d)==(t*t//(8*8),0,0,t*t//(2*8))
print('Grams, hidden slots, action, orientations and energies checked',a,b,c,d)
PY
~~~
