# Independent review of signed routing forests at the loss floor

**Verdict — supports the floor algorithm, the infimum at all budgets and the zero-price attainment rule.** I found no counterexample within the stated model. A three-row scalar example below gives a jump whose value is itself unattained. It also tests the strict inequality in the reversed-floor rule. My review covers the reduction to the positive-price trace condition and the use of zero propagation for floor feasibility. The geometry of the remaining positive-price trace levels is outside this review.

This Codex model review used project base `40977a9`. The [input hashes](inputs.sha256) pin the [signed note](../../shared/theory/signed-forest.md), original replay and transcript, the [routing definition](../../shared/theory/forest.md#precheck), the [decoder contract](../../shared/theory/source-rank.md#decoder-and-information-constraint) and the [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The note's SHA-256 is `9c540fd18bd1a0e5e5aea6b8f218c106ef887c16d247983814f496780ac6ec97`.

## Accounting and realization

The decoder for product $t$ uses only the pair $(I,J_t)$. Centering at its conditional mean splits off $R_t$ even for dependent tasks. Each column gets its word's full pair mass, so the task's column masses in row $i$ sum to $n_t\Pr(I=i)$. Within one large class, summing factored masses over the words of a task allows normalization to $\alpha_i=\Pr(I=i)$ and $\beta_c$ equal to the conditional word probability. Separate positive row and column scalings give the claimed Euclidean problem. A slot's scaling can differ across classes. Undo the scaling before matching vectors.

For a stacked shared matrix of rank $q<k$, extend its range to dimension $\min(k-1,r_S)$, use a basis matrix and retain a zero column. A nonzero private vector can then map to zero using the kernel. This includes $k=1,q=0$ and allows a full output range when $r_S<k$. At $q=k$ every nonzero private vector has nonzero **stacked** prediction. Individual row blocks may vanish. In both modes every listed prediction has a preimage of the required status. Duplicate large rows must be stacked even when individual blocks have fewer than $k$ scalar rows.

A rooted incidence tree attaches each new class at one slot. Zero agrees with zero, and any two nonzero preimages can be matched by an invertible basis change preserving the class products. This holds for arbitrarily many classes at one slot. Each small row selects at most $k$ active vectors from distinct components, including isolated slots. Its leading minor can be made one by changing bases on those components. The product of these nonzero polynomials over all rows and all component determinants is nonzero. One simultaneous choice therefore permits interpolation of all active small targets, including zero targets. This proves the independence across branches conditional on the shared bit. If there are only small rows, make every slot active and achieve $(R_1,R_2)$.

## Infimum and prices

For each class extend the scaled prediction span to a $d_S$-plane. Orthogonal projection dominates both gains there. Relaxing the projectors to positive contractions of trace $d_S$ preserves the optimum. At an extreme optimum any fractional block has at least two fractional eigenvalues by its integer trace. A symmetric perturbation on two such directions has three parameters. Holding the block trace and the total second gain fixed leaves a nonzero perturbation feasible in both signs, a contradiction.

Write $M=\sum_S M_{S2}$. The relaxed first gain $g(r)$ is finite, concave and nonincreasing on $(-\infty,M]$. At $r<M$ a supporting slope $-\lambda$ bounds every gain pair by $g_1+\lambda g_2\le g(r)+\lambda r$. Optimizing the left side blockwise and evaluating at a constrained optimum gives equality. In a tied eigenspace the compressed second Gram has a common eigenbasis for selecting both extreme planes. Rotating the disjoint directions in pairs interpolates the trace exactly. At $r=M$, compactness of the maximizers along an increasing sequence of constraints gives left continuity. The same supporting bounds evaluated at $M$ prove the limiting formula there, even if no finite price supports it.

For $B>b_2$ the tighter budgets $B_n$ leave positive slack. With all slots active, only zero projections in injective blocks require perturbation. Orthogonality makes their extra squared losses additive in the scaled coordinates. Choosing their sum below $\min(B-B_n,1/n)$ and assembling yields feasible codes at every step. This proves the infimum and the right limit. A positive minimizing price forces every local deficit and the budget slack to vanish for attainment. At $F(B)=b_1$, restrict instead to the actual codes with $D_1=b_1$. An empty restriction excludes attainment. Otherwise the infimum $J$ of their second losses admits every $B>J$ and admits $B=J$ precisely when attained.

## Hard floor and work

At $D_2=b_2$ every small second target is exact. Each class must attain the full second trace bound, and every second column must equal its projection. Thus an inactive **second** slot requires zero projection. An inactive **first** slot simply contributes zero gain and imposes no orthogonality condition. Its absence from the active first Gram is essential.

Intersecting the available tie space with the inactive second constraints gives the stated closed face, provided the fixed directions survive and enough dimensions remain. In injective mode the individually possible active second nonzeros are jointly dense there by the product of frame polynomials. After maximizing active first gain, test all required nonzeros again on the smaller face. A failure here alone permits an approaching sequence on the preceding face, keeping every second prediction equal to its projection. Prohibited zero first predictions can be perturbed within the injective space. Exact equality forces all active first deficits to vanish as well. This distinguishes feasibility from attainment. Kernel mode needs only the closed constraints.

For feasibility alone a second Gram of rank at least $k$ forces injectivity because its projected columns span $k$ dimensions. In all other classes every second target fits with spare kernel. Each forced zero is therefore necessary, including those induced by earlier restrictions. At stabilization the dense choices in mandatory classes allow every remaining slot active. It then suffices to check that small rows and classes with a kernel can meet their required nonzeros. First slots may all be zero.

The tree recursion adds independent suprema and takes the conjunction of the flags. A tie favors an attainable option, which can never hurt after combining with another flag. There are finitely many patterns. Positive $s_c$ forces a second slot active. Activating an inactive first slot with $s_c>0$ strictly improves the supremum by at least $s_c$ because each previous zero prediction can be approximated with second predictions unchanged. If a slot meets one large class and has $s_c=0$, choose its bit after projection.

Sort and group neighborhoods, label components, and check each small row's component labels in $O(N_0\log(2+N_0))$ work besides reading scalar data. With adjacency lists each slot accumulates both child sums once. A class needs $2^{a_S}$ patterns including its parent bit when variable. Each pattern takes $O(r_S^3+r_S^2|S|+|S|)$ ordinary dense and spectral work by batching zero constraints and scanning projections. This supports the stated bound plus linear traversal. The original small replay scans classes to build each owner set. Its output checks decisions only. Exact comparisons, conditioning, construction costs and bit complexity require separate accounting.

## A jump with a strict zero-price threshold

Take $k=m=n_1=n_2=1$ with masses $1-u-v,u,v$ for $u,v>0$ and $u+v<1$. Set $X=i$ and $Y_t=Q_{it}/i$ in row $i$, where $Q_{it}$ is the indicated scalar target. Each local observation identifies its assigned index. Three shared indices and two indices per private field cost four bits in total. The incidence graph is a single path.

| Row | First slot | Second slot | First target | Second target |
|---|---|---|---:|---:|
| 1 | A | b | 1 | 1 |
| 2 | C | b | 1 | 0 |
| 3 | A | f | 0 | 1 |

At $D_2=0$ the first two rows force $b\ne0$ and $U_2=0$, losing $u$ on task one. Both $U_1$ and $U_3$ must be nonzero, so their common first slot cannot fit both first targets. Exchanging tasks gives the same obstruction with loss strictly above $v$ at $D_1=0$. For $t>0$ use $A=b=1$ and $C=f=1/t$.

| Shared words | $(D_1,D_2)$ |
|---|---|
| $(1,0,t)$ | $(u+vt^2,0)$ |
| $(1,t,t)$ | $(vt^2,ut^2)$ |
| $(1,t,0)$ | $(0,v+ut^2)$ |

Consequently $F(0)=u$ is unattained, $F(B)=0$ for every $B>0$, and attainment holds exactly for $B>v$. The reversed floor has $J=v$ unattained, strictly above $b_2=0$. The replay uses $(u,v)=(1/4,1/4)$ and $(1/3,1/5)$ to distinguish the two values. A natural follow-up asks how a common entry cap changes the two thresholds on this path.

## Exact checks and limits

The [original replay](../../shared/theory/check_signed_forest.py) matched its [saved output](../../shared/theory/check_signed_forest.txt). I checked the example losses and obstructions against the note. At the jump, killing $b$ costs $L^2/2$ in the first class. Keeping it active forces rank at most one in the second class, costing $1/4$. In the infeasible case two independent second targets force injectivity at a killed shared column. In the unattained case the tie plane must keep a nonzero projection of $e_2$, and its first loss $t^2/(2(1+t^2))$ tends to zero at the exact floor. In the missing-interior example the two forbidden lines occur together at $p=1/2$. In the failed graph example injectivity forces equal private vectors that the small row must distinguish.

The [independent program](check.py) imports no code under review. Its [transcript](check.txt) records the following checks.

* For targets on coordinate axes it enumerates every slot pattern, every possible rank and all coordinate subspaces. Projector diagonals lie in a unit cube sliced by a fixed integer sum. Its vertices are binary, since any two fractional entries can move in opposite directions. Coordinate subspaces realize those vertices and hence attain diagonal trace extrema. Zero constraints remove axes. After either optimization the union of visible axes over optimal coordinate choices gives simultaneous visibility. The cutoff tie allows one chosen direction with nonzero components on every tied axis whenever at least one direction is available. This also permits arbitrarily close perturbations of a maximizing plane within the preceding tie. The second implementation uses up to two ranks, sorted pairs of axis scores and pruned tree messages. It verifies the number of pattern evaluations.
* Both implementations agreed in all 96 original diagonal cases, with 29 attained, 35 approached only and 32 infeasible. Exchanging tasks gave 48, 48 and 0 respectively. The final command below also compares the original program's result on each of these 192 inputs with the independent answer. All agreed. Another 120 cases with seed `40977`, $k=1,2,3$ and stacked dimensions one through five gave 73, 42 and 5 respectively in the two independent implementations. These are table tests. Individual small-row unary terms can be paired with distinct isolated opposite-task zero slots.
* A source with four shared indices and $m=1,k=2,n_1=2,n_2=1$ has two classes of two rows each. The first class has conditional second frequencies $1/3,2/3$ and stacked means $e_1,e_2$. The second class sees only the shared second slot with mean zero. At the floor the first class needs that slot active. The second class must therefore use a rank at most one approximation to its first target $\operatorname{diag}(-1,1)$ with row masses $1/4$. This costs exactly $1/4$. The replay checks local encoders, both columns' losses, residuals $(5/98,1/196)$ and removal of the jump with extra second allowance $t^2/4$.
* With zero transmitted bits and posterior means $(1,0)$ and $(3/5,4/5)$ the residuals are both one. The program checks 16 leading-eigenvalue certificates and the endpoint $(41/25,1)$. The second mean line fails to be an eigenline at every finite price because the first Gram has a nonzero off-diagonal entry in the adapted basis.

These checks supplement the proof. The result contributes a sharp fixed-routing vector quantization and factor reuse theorem to GaugeFloors. The books have unrestricted real entries and the transform is the identity. The broader criterion still includes other quantization regimes, overload and more general rate and transform constraints. The theorem gives no optimal routing, precision guarantee or runtime speedup.

## Reproduction

Run from the project root. I used Python 3.11.15 and its standard library.

```sh
set -e -o pipefail
d=artifacts/tc-overnight/reviews/signed-floor
t=artifacts/tc-overnight/shared/theory
shasum -a 256 -c "$d/inputs.sha256"
(cd "$t" && shasum -a 256 -c SIGNEDSUMS)
(cd "$d" && shasum -a 256 -c SHA256SUMS)
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3.11 -B "$t/check_signed_forest.py" | diff -u "$t/check_signed_forest.txt" -
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
python3.11 -B - "$t" "$d" <<'PY'
from runpy import run_path
from sys import argv

original = run_path(argv[1] + "/check_signed_forest.py")
review = run_path(argv[2] + "/check.py")
for classes, small in review["original_instances"]():
    rows = [row for _, row in classes]
    for first in (set("acdef"), set("bhir")):
        assert original["check_floor"]((first, rows, small)) == review["compare"](2, first, classes, small)
PY
```
