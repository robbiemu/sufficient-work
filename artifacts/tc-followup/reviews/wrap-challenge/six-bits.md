# Which inputs attain the six-bit floor?

Fix one weight row $A=(1,0)$ and two input columns $B_1=(C,0)^\top$ and $B_2=2B_1$, with $C=x^2+1/3$ and $0\le x\le1$. Use fine steps $(2,2)$ for the weight and $(2,4),(4,8)$ for the inputs. Every coarse step is twice its fine step. Each of the three vector fields sends two bits. Six bits is the minimum for inner width at least two, one or more weight rows, two nonempty batches and every coordinate ratio at least two.

For every gauge the second input has the law of twice the first. The expected squared losses therefore satisfy $D_2=4D_1$. This example isolates attainment with two proportional tasks.

## The loss floor

Let $w,v$ be the two decoded means for task one, and set $r=\|w\|^2$. The fine covariances are $P=I/3$ and $Q=\operatorname{diag}(1/3,4/3)$. Their trace product is $5/9$. In these aligned boxes a split interval strictly increases its variance. Using the fine covariances gives
$$
 D_1\ \ge\ 5/9+wQw^\top+\|v\|^2/3+(wv-C)^2 .
$$
At fixed $w$ the unique minimizing column is $v=Cw^\top/(1/3+r)$. Substituting it and completing the square gives
$$
 F(x)=\frac{2(1+x^2)}3,\qquad
 D_1-F(x)\ \ge\ \frac{(r-x^2)^2}{1+3r}+w_2^2 .
$$
Equality requires unsplit fields with $w=(x,0),v=(x,0)^\top$ up to a common sign. These centers lie in their eroded boxes, including at $x=1$.

For every positive integer $j$, use the gauge
$$
 G_j=\begin{pmatrix}x&4j\\-1/(12j)&x\end{pmatrix}.
$$
Its determinant is $C>0$, and $G_j^{-1}B_1=(x,1/(12j))^\top$. After whole-period reduction the weight center is $(x,0)$. The first loss is exactly $F(x)+1/(432j^2)$. Every second ceiling above $4F(x)$ is feasible with first infimum $F(x)$.

## Exact equality

Reverse both raw factors if needed to use the positive sign. Raw lifts of the optimal phases for the first task must have the form $(x+4a,4b)$ and $(x+4c,8d)^\top$ for integers $a,b,c,d$. Their product must equal $C$, so
$$
             1/3=4x(a+c)+16ac+32bd .
$$
If $a+c=0$ the right side is an integer. Otherwise the equation forces $x$ to be rational. Writing $x=h/q$ in lowest terms with $q>0$ and multiplying by $3q$ gives $12\mid q$.

Conversely, suppose $12\mid q$. Then $\gcd(h,8q)=1$, so integers $a,d$ solve $ha+8qd=q/12$. Take the lifted row $\tilde w=(x+4a,4)$ and column $\tilde v=(x,8d)^\top$. They have product $C$. Complete the gauge with second row $(-8d,x)$. Its determinant is $C$, and it maps $\tilde v$ to $B_1$. Doubling $\tilde v$ gives the required second input phases as well.

Thus **the hard ceiling $4F(x)$ is feasible exactly when $x$ has reduced denominator divisible by 12**. At these parameters both floors are minima. At every other parameter each feasible higher ceiling has an unattained first infimum. For $x=1/12$ the diagonal gauge with entries $49/12,1$ suffices. For $x=1$ the infima are $4/3,16/3$, and the second floor is infeasible. The rational input $C=5/6$ gives an irrational $x=1/\sqrt2$ and also excludes equality.

The parameters giving a minimum are dense and countable. For example the fractions with denominator $12^n$ and numerator congruent to one modulo 12 form increasingly fine meshes in the unit interval. The irrationals are dense in the complement. A finite semialgebraic decision test on the input entries and the proposed budget would pull back to a semialgebraic subset of the real $x$-line, since $C$ and $4F(x)$ are polynomials in $x$. Such a subset is a finite union of intervals and points. Hence no such test decides exact hard-floor feasibility for this fixed six-bit decoder with unbounded gauges.

If the inactive coordinate of each input uses a single coset, the same $G_j$ reaches both floors for every $x$ already at $j=1$. That coordinate always decodes with zero mean and the fine variance. Its lifted phase can absorb the product discrepancy at finite size. [Independent replay](check.py)
