# Exactly at the square-root boundary

How can the [repair identity](repair.md) tell us nothing even when the supplied first estimate has exactly the right norm? One particular failure is the [hidden switch test](../hs-flags/rounds.md) from ChatGPT 6.3 Pro's earlier assessment, now with a square rectangle. The equivalence below is about the **promise**, including the case where the reference table is unknown.

Let $A$ be a supplied order-$d$ raw sign Hadamard and $\|y\|_2=d$. The second estimate for $A^\top y$ is $v=d\mathbf1$, so $g=d\mathbf1-v=0$. Put $x=A\mathbf1-y$ and $r=|\operatorname{supp}x|$, $s=|\operatorname{supp}(A^\top y-v)|$.

* If $rs<d$ then both estimates are exact.
* If $rs=d$ then the observed table arises from a sign Hadamard with row sums $y$ by flipping a single rank-one $r$ by $s$ rectangle. The flip changes the sums.
* Conversely every sum-changing flip of a rank-one rectangle of area $d$ in such a reference table gives exactly these support counts.

These statements hold for arbitrary sign Hadamard orders where the hypotheses apply. At a power of four with $y=\sqrt d\,\mathbf1$, and with at most $\sqrt d$ errors on each side, deciding if the first estimate is correct is therefore **precisely** deciding between regularity and a sum-changing minimum square switch in an unknown regular table. It need not be possible to recognize from the two given vectors alone which case holds.

## Proof

Since $A^\top x=- (A^\top y-v)$, if $x\ne0$ we have
$$
            d\|x\|_2^2=\|A^\top x\|_2^2\le s\|x\|_1^2
                                            \le sr\|x\|_2^2.
$$
At equality there are signed indicators $u,w$ on the two supports and $c>0$ with $x=c u$, $A^\top u=r w$. On the rectangle $A$ agrees exactly with $u w^\top$, since each of those correlations attains its absolute upper bound. Also $A w=s u$ by orthogonality. Thus $B=A-2u w^\top$ is a sign Hadamard, since it is the orthogonal reflection $(I-2u u^\top/r)A$.

Now $A^\top y=d\mathbf1-cr w$. Squaring and using $\|A^\top y\|_2^2=d^3$ gives $2\sum_j w_j=c$ because $rs=d$. Consequently $B\mathbf1=A\mathbf1-cu=y$.

Conversely if the reference $B$ has rectangle $u w^\top$, then $B^\top u=r w$ by Parseval, since the rectangle exhausts the energy. Reflection as above gives the supplied $A$. Its row sums change by $-2u\sum w_j$, nonzero by hypothesis. Since $A^\top u=-r w$ the transposed discrepancy has precisely the claimed support. No probes or promises about the labels of the rectangle entered the proof.

## Four rows

Take $B=\mathbf1\mathbf1^\top-2I_4$ and flip the all-positive rectangle in the first two rows and last two columns. Then $y=(2,2,2,2)$, $v=(4,4,4,4)$ and $A\mathbf1=(-2,-2,2,2)$. The second estimate disagrees on exactly the last two columns. In both worlds $g=0$ and both estimates meet the two-error promise. This is a failure of the identity alone, not an entry-query lower bound.

The distinction persists at all square dyadic orders. For $d=h^2$ use $B[(a,b),(j,k)]=(-1)^{(a+j)\cdot(b+k)}$ with indices in the binary group of size $h$. A row sums to $h$ by summing first over $k$. Two distinct rows are orthogonal by character cancellation. At fixed $a=j=0$ the whole $h$ by $h$ rectangle is positive. The same flip gives exactly $h$ errors in each estimate. Permuting either axis preserves this example. The [adaptive-round obstruction](../hs-flags/rounds.md) for general rectangles does not automatically apply at this aspect ratio.
