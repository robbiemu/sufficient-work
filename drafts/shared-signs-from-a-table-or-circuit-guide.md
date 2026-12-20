# Can one mask flatten both sides of a product?

*An illustrated guide to [Shared signs for Hadamard transforms from a table or a linear circuit](shared-signs-from-a-table-or-circuit-v3.pdf) · [TeX](shared-signs-from-a-table-or-circuit-v3.tex) · [Executable examples][replay] · [Lean proof map][lean]*

A row of activations and a column of weights have a dot product of **4**. I can spread out the activations perfectly. I can spread out the weights perfectly. If I do both independently, their dot product becomes **16**.

What went wrong? We'll fix that example, then see how to choose signs for a whole matrix product, even if the transform arrives as a table we have never seen before. Keep the number 4 in mind. At the end we'll see what four-bit rounding does to that 4.

**For a short talk**, show Figures [1](shared-signs-from-a-table-or-circuit-figures/01-two-peaks.svg) and [2](shared-signs-from-a-table-or-circuit-figures/02-bank.svg), draw the two moves in [3](shared-signs-from-a-table-or-circuit-figures/03-grid.svg), point out the hidden peak in [4](shared-signs-from-a-table-or-circuit-figures/04-energy.svg), then show the arithmetic trick in [5](shared-signs-from-a-table-or-circuit-figures/05-residues.svg). Ask the audience to predict [the rounding result](shared-signs-from-a-table-or-circuit-figures/06-rounding.svg) before revealing it. Close with [Figure 7](shared-signs-from-a-table-or-circuit-figures/07-repair.svg) and ask why a repair to just one column still requires checking the other 127 vectors. The [speaker notes](#speaker-notes) give the transitions. The six questions have [worked answers](#worked-answers).

## 1. A row and a column

Draw a four-by-four square. Read across its rows to get a vector of length 16. Write $u=(1,1,1,1)^\top$ and $f=(1,1,1,-1)^\top$. For any columns $a,b$ of length four, $ab^\top$ means the square with row $i$ equal to $a_i$ times $b^\top$.

Make our activation $x$ and weight $y$ this way. Each $+$ stands for $1$ and each $-$ for $-1$.

$$
x=uu^\top=
\begin{pmatrix}
+&+&+&+\\+&+&+&+\\+&+&+&+\\+&+&+&+
\end{pmatrix},
\qquad
y=ff^\top=
\begin{pmatrix}
+&+&+&-\\+&+&+&-\\+&+&+&-\\-&-&-&+
\end{pmatrix}.
$$

The dot product adds the 16 cell-by-cell products. Ten agree, six disagree, so $x\cdot y=10-6=4$. Both vectors have length $\sqrt{16}=4$ in the Euclidean norm.

A **mask** multiplies each cell by a chosen sign. Then we mix the cells. For this example, apply the same four-entry Walsh transform to every row, then every column. The two calculations we'll need are

$$
W=\frac12\begin{pmatrix}
1&1&1&1\\1&-1&1&-1\\1&1&-1&-1\\1&-1&-1&1
\end{pmatrix},
\qquad Wu=(2,0,0,0)^\top,\qquad Wf=f.
$$

On a square $ab^\top$, mixing gives $(Wa)(Wb)^\top$. You can now do the whole sixteen-entry transform with those two calculations.

The **peak** is the largest absolute entry. With all plus signs, $x$ becomes a single 4 and fifteen zeros. The vector $y$ stays where it was, with peak 1. Using $y$ itself as the mask swaps those outcomes, since each sign squares to one.

> **Predict 1.** Give $x$ the mask $y$ and give $y$ the all-plus mask. How flat are the outputs? Why does their dot product change?

Try one common mask $s=uf^\top$ instead. It flips the last cell in every row. The two signed inputs are now $uf^\top$ and $fu^\top$.

![Three common masks applied to x and y. The all-plus mask gives peaks 4 and 1. Mask y swaps them. Flipping the last column gives peaks 2 and 2, with only one shared nonzero cell.](shared-signs-from-a-table-or-circuit-figures/01-two-peaks.svg)

*Figure 1. In the bottom row, the first output lives along the top edge and the second along the left edge. Their only common nonzero entry is the upper left. It contributes $2\times2=4$.*

Write $R=H\operatorname{diag}(s)$ for the common operation, where $H$ is the normalized sixteen-entry Walsh transform. Its columns are orthonormal, so $R^\top R=I$. That gives $(Rx)\cdot(Ry)=x\cdot y$ for **any** shared mask. Using two different masks can leave uncancelled signs in the dot product.

## 2. When does the whole table fit the budget?

The [H1 question][h1] gives us a bank of $m$ vectors of width $d$ and a $d$-by-$d$ transform $H$. We must pick **one sign per input position**, shared by all vectors, with

$$
\max_p |(Rx_i)_p|\le \|x_i\|_2\sqrt{\frac{2\log(4md)}{d}}
\quad\text{for every }i.
$$

Here $\log$ is the natural logarithm. Every vector gets its own scale. A zero vector stays zero. At $m=2,d=16$ the right side is $\sqrt{2\log(128)}\approx3.115$ for both inputs. Only the bottom row of Figure 1 meets both limits.

For a matrix product, collect **every row** of the left factor and **every column** of the right. Applying the same orthogonal operation to each keeps every output entry intact. For two 16-by-16 factors we have 32 vectors. The replay builds such a pair starting with $x$ and $y$. It multiplies each of them, entry by entry, by each of the sixteen Walsh sign patterns. These multipliers only permute the mixed outputs. Indeed, multiplying any two rows of the unscaled Walsh table entry by entry gives another row, with the bitwise exclusive-or of their zero-based indices. So the same peaks now cover all 32 vectors. Their limit becomes $\sqrt{2\log(2048)}\approx3.905$.

![Two 16 by 16 factors supply 16 rows and 16 columns. A highlighted column becomes one row of the bank. The bank has 512 numbers and the sign table has 256.](shared-signs-from-a-table-or-circuit-figures/02-bank.svg)

*Figure 2. Each factor supplies 256 numbers. The separate sign table describes the transform. The algorithm pays to read it.*

> **Predict 2.** In a product of shapes $M\times K$ and $K\times N$, how many vectors share the mask? If $M=1,K=512,N=2048$, does the transform table cost more to read than the two factors together?

The theorem selects the mask in $\widetilde O(d^2+md)$ exact-real operations, including setup. The tilde hides powers of $\log(4md)$. Reading the table costs $d^2$ and reading the bank costs $md$. **When $m\ge d$, the table is no larger than the bank.** The selection bound then meets the requested $\widetilde O(md)$ time. It still does if $d/m$ is only polylogarithmic. Computing the transformed vectors and multiplying the factors are separate work.

There are three different uses of the matrix here.

| Task | What the proof needs |
| --- | --- |
| Bound all peaks | Any square table $A$ of signs, with $H=A/\sqrt d$. Rows may repeat. |
| Preserve every dot product | Orthonormal columns of $H$. For a square sign table this is the Hadamard condition $AA^\top=dI$. |
| Recover hidden Walsh structure from a few changes | The [separate rank and reconstruction results][scope] also require the changed table to remain Hadamard. Even 16 flips at order 16 can otherwise give a difference of rank 16. |

The rest of the proof has to explain why the cost looks like **reading the two inputs**. With no Walsh structure, forming every output for every vector directly would already take order $md^2$ work.

## 3. Why a shared mask exists

For each nonzero vector divide by its norm to get $u_i$. Use zero for a zero vector. Temporarily leave off the factor $1/\sqrt d$. The quantity to control and its limit become

$$
z_{ip}=\sum_j A_{pj}u_{ij}s_j,\qquad
\lambda=\sqrt{2\log(4md)}.
$$

A positive peak and a negative trough are equally bad. For every vector $i$, output $p$ and sign $\sigma=\pm1$, give the event a score $e^{\lambda\sigma z_{ip}}$. If even one $|z_{ip}|$ reaches $\lambda$, one score reaches $e^{\lambda^2}$.

Imagine tossing a fair coin for each input position. Use those same tosses across the bank. Independence **between positions** gives

$$
\mathbb E\, e^{\lambda\sigma z_{ip}}
=\prod_j\cosh(\lambda u_{ij})
\le e^{\lambda^2/2}.
$$

The two exponential values at a single position average to $\cosh t=(e^t+e^{-t})/2\le e^{t^2/2}$. The squares of the normalized entries sum to at most one. Each table entry is a sign, which is all we used about $A$.

There are $2md$ scores. Their expected total is at most $2md\,e^{\lambda^2/2}=\tfrac12 e^{\lambda^2}$. **We start with a factor of two to spare.** Some mask must work.

This is the starting point of [Sao et al., Theorem 7.1][sao]. We can dispense with the coins. For the first position, compute the average total conditional on a plus and the average conditional on a minus. The smaller is at most their average. Keep that choice and repeat. This gives a deterministic algorithm, but it updates $2md$ scores for each of $d$ decisions. We've just recovered the expensive $O(md^2)$ method.

The new proof spends part of the factor of two to move **all unfinished positions at once**. It then needs a way to score those moves without writing down a length-$d$ coefficient list for each of the $2md$ scores.

## 4. Walk to the corners

Start every position at zero on a grid between $-1$ and $1$. When a position hits either endpoint it freezes. At each step we first find a direction $\xi$, a sign for each position. Then there are only **two** proposals for the whole vector. Every live position moves by $h\xi_j$, or every live position moves by $-h\xi_j$.

![Half-steps from one half, minus one half, minus one. Forward freezes both live positions. Backward returns them to zero. The third position stays frozen.](shared-signs-from-a-table-or-circuit-figures/03-grid.svg)

*Figure 3. Take toy steps of $1/2$. From zero visit $(1/2,-1/2,-1/2)$, then $(0,0,-1)$, then the starting point shown here. Open circles mark the old positions. This illustrates the grid rule. The proof uses much smaller steps.*

Measure unfinished work by the **gap** $\sum_j(1-s_j^2)$. A frozen coordinate contributes zero. Averaging the two proposals at a live position gives

$$
\frac{[1-(s_j+h)^2]+[1-(s_j-h)^2]}2
=1-s_j^2-h^2.
$$

> **Predict 3.** How can the average gap drop by $1/2$ when the backward move sends both live positions back to zero?

### Give the peaks and the gap one score

We must make progress without letting a peak escape. The proof keeps a positive upper bound $W_r$ for each of the $2md$ tests $r=(i,p,\sigma)$. Initially each is $1/(2md)$. At time $t$ choose the proposal with the smaller new value of

$$
\Psi_t=\sum_r W_r+\frac{(1-h^2)^{-t}}{10d}\sum_j(1-s_j^2).
$$

The increasing multiplier makes it more and more expensive to leave even one position unfinished. On average the decrease in the gap pays for this multiplier.

Here is what the other term buys. Put $b_{rj}=\sigma A_{pj}\tanh(\lambda u_{ij})$ if $|\lambda u_{ij}|<2$, and zero otherwise. The proof maintains

$$
2md\,W_r\ \ge\ \prod_j(1+b_{rj}s_j).
$$

At a final sign the right side, multiplied by $e^{\lambda^2/2}$, bounds the original exponential score. For a small entry this follows by factoring out $\cosh$. At the cutoff and above, $|v|\le v^2/2$ for $|v|\ge2$ pays for the entire entry in the exponential budget. That entry still counts in the original peak.

### Why the direction matters

For a live position let $c_j=b_{rj}/(1+b_{rj}s_j)$, and put $c_j=0$ for frozen positions. Suppress the row index for a moment. Moving by $t\xi$ multiplies this row's product by

$$
\prod_j(1+t c_j\xi_j)
=1+tZ+\tfrac12 t^2(Z^2-v)+\text{higher powers},
\qquad Z=\sum_j c_j\xi_j,\quad v=\sum_j c_j^2.
$$

Look at $t=+h$ and $t=-h$. **The linear terms cancel in the average. The squares survive.** A direction that lines up every term could give a huge square.

For example, two slopes of $1/2$ with direction $(+1,+1)$ give $Z^2-v=1/2$. Reversing just the second direction sign gives $Z^2-v=-1/2$. We have to choose one direction for **all** rows.

The algorithm rounds the slopes toward zero on a fine grid. Write $\widehat Z_r,\widehat v_r$ for the quantities from the rounded slopes. It asks for just two guarantees.

1. The weighted sum of $\widehat Z_r^2-\widehat v_r$ is at most zero, with weights $W_r$. This pays for the quadratic term **on average across the tests**.
2. Every $|\widehat Z_r|$ is bounded, even for a test with tiny weight. This controls the higher powers **one test at a time**.

The proof uses a computable upper bound for the multiplier through degree two, plus an explicit allowance for rounding and higher powers. It updates each $W_r$ with that bound. The allowance is small enough that $\Psi$ starts at $1.1$ and stays below $1.5$ through the scheduled steps. The smaller of two proposals always costs at most their average.

At the end a single live position would contribute more than $1.5$ by itself, so every position is a sign. Each final exponential score is bounded by

$$
e^{\lambda^2/2}\,2md\,W_r
<\tfrac34 e^{\lambda^2}.
$$

That proves the peak bound with room to spare. Section 2 of the paper gives the step size and all error allowances. We still owe the two direction guarantees and a way to compute them cheaply.

## 5. Build the direction two blocks at a time

Divide the rounded slopes by a common constant so each row has squared norm at most one. Start with one block per position. Merge adjacent blocks in pairs, doubling the block size at each level. Pad with zeros if needed. Within one test row let $a,b$ be the signed sums of two children. We can leave the right child's signs alone or reverse them. The two proposed parent sums are $a+b$ and $a-b$.

The elementary identity worth writing on the board is

$$
\frac{(a+b)^2+(a-b)^2}{2}=a^2+b^2.
$$

Call the sum of squared block sums in a row its **energy**. Suppose someone hands us a relative sign for each pair. Take that pattern and its complete reversal, which flips every right child again. Averaging the two energies gives the old energy in every row, even though all rows have to use the same pattern. Choose the lower **weighted total**. Repeating up the tree gives the first guarantee at the root.

> **Predict 4.** If the average energy of four rows stays at one, how large can the energy of a single row become?

![Energies of the four Walsh rows as adjacent blocks merge. They start at 1,1,1,1, then become 2,0,2,0 and finally 4,0,0,0.](shared-signs-from-a-table-or-circuit-figures/04-energy.svg)

*Figure 4. Use the four rows of $W$ from Section 1 with equal weights. Always keep the positive merge on a tie. The weighted test alone permits all the energy to land in one row.*

### Protect each row before choosing the cheaper reversal

The proof also tracks a **capped** energy. A small block contributes roughly its square. A large one contributes at most a small number $\eta$. Why cap a large value when we are worried about large values?

A cap lets us **count** dangerous children while keeping the effect of each sign choice small. The [polynomial in Section 3][tex] is designed for a specific range. Set $L=\lceil\log(64\cdot 2md)\rceil$, $\eta=1/(10^4L^4)$ and $D=16L/\eta$. For a squared block sum $v$ from zero to $4D^2$ the cap lies between zero and $\min(v,\eta)$. Throughout that range it contributes more than $\eta/2$ when $v\ge\eta$. If the total is at most 2, at most $4/\eta$ children can reach this threshold in a row.

Now track how far each child sticks out past magnitude one. If both children have magnitude at most $1/2$, their parent cannot stick out at all. Otherwise at least one child counts as dangerous. By the triangle inequality the parent's excess is at most the two old excesses plus one. So each level adds at most $4/\eta$ to the sum of excesses. There are at most $2L$ levels. Starting with zero excess, every proposed sum therefore has magnitude at most $1+8L/\eta\le D$. We know we are in range **before** the next cap evaluation. A single cap at the root would forget how a large sum got there.

### Where do the pair signs come from?

For each pair and row, write the two proposed capped values as $\mu+c$ and $\mu-c$. Their mean $\mu$ is at most the children's total cap because the cap is concave in the square, vanishes at zero and the two squares average to $a^2+b^2$. The difference term satisfies $|c|\le\eta/2$. We need a pattern $\tau$ of pair signs such that

$$
\left|\sum_{\text{pairs }j} c_{rj}\tau_j\right|\le\frac1{2L}
\quad\text{in every row}.
$$

The **inner walk** finds such a pattern. Its positions are pairs of blocks. Its answer is used for one level of one direction in the outer walk. The absolute value makes both $\tau$ and $-\tau$ safe. At most $2L$ levels add at most one to the starting cap of at most one. We are now free to choose the cheaper reversal for ordinary energy.

The inner walk only asks for **sums over subsets of pairs**. For any subset, sum the caps after positive merges, then after negative merges. Half the difference gives the required sum of $c$ values for every row.

How can so few subset requests suffice? Group the live pairs into bins, giving one step sign to each bin. Fix those signs one at a time by conditional averages, as in Section 3. Cycle through a predetermined list of groupings. To make the list, treat the bits of a pair index as polynomial coefficients and evaluate at each point of a small prime field. Two distinct indices land in the same bin only at roots of their difference polynomial. The chosen field makes that at most an $\eta$ fraction of the steps.

This matters because squaring a bin sum adds cross terms only for pairs that meet in that bin. Bounding each cross term in absolute value and counting **all** scheduled meetings still works when positions freeze early. Section 4 of the paper uses that bound to control the exponentials in the inner walk. Its gap term forces every pair to finish. The number of bins, steps and subset requests is polynomial in $L$.

## 6. How to do the arithmetic without expanding every row

All those requests have a common form. Choose disjoint blocks of positions and one pattern of signs. In every row, form the signed sum within each block, apply a polynomial, then add the results. We need the identity, the square and the polynomial cap. A polynomial is a sum of powers, so consider just one power at a time.

**First shortcut.** For a fixed input, orientation and position, the rounded slope has only two possible values, according to whether $A_{pj}$ is $+1$ or $-1$. Compute them both. If their integer numerators are $k_+,k_-$, the correct numerator is

$$
\frac{(k_++k_-)+(k_+-k_-)A_{pj}}{2}.
$$

We can store two arrays indexed by signed bank labels and positions, plus the original sign table. We never need the full array indexed by bank, output **and** position.

**Second shortcut.** Keep several integer calculations together using remainders. Here is the two-column example from Section 5 of the paper. Take

$$
A=\begin{pmatrix}1&1\\-1&1\end{pmatrix}.
$$

We want the two squared row sums, $2^2=4$ and $0^2=0$. Give the first row the code 3969 and the second row the code 1216. Modulo 64 the codes read as $(1,0)$. Modulo 81 they read as $(0,1)$. Each modulus selects its own row.

![Row codes 3969 and 1216 select separate remainders modulo 64 and 81. The packed columns 2753 and 5185 add to 7938. Its square has remainders 4 and 0.](shared-signs-from-a-table-or-circuit-figures/05-residues.svg)

*Figure 5. Read down the middle first, then check each colored column. We write $-1$ for the residue 80 modulo 81.*

The first column of $A$ asks for a difference of codes, $3969-1216=2753$. The second asks for a sum, $3969+1216=5185$. Add those packed columns and square once. Addition and multiplication respect both remainders, so the two answers come back separately. This is the Chinese remainder theorem at work.

> **Predict 5.** The packed columns form $A^\top E$ for the column of codes $E$. What answers do we get if we accidentally use $AE$?

Two details carry the time bound.

- **Recover signed answers uniquely.** If every answer has magnitude at most $\Lambda$, take pairwise coprime moduli strictly larger than $2\Lambda$. At modulus 6, $-3$ and $3$ look the same. At 7 they differ. The algorithm constructs the codes and decodes by a tree of products and remainders. It pays for the divisions using comparisons and subtractions. No digit extraction is free.
- **Pack one index.** For a table, pack the shorter of the $2m$ signed bank labels and the $d$ output labels. Call its size $a$, and the other size $b$. Packing costs order $da$ up to logarithmic factors. Each of the $b$ remaining labels needs a pass over the $d$ positions and recovery of $a$ answers. Thus $da+b(d+a)=d(2m+d)+2md$. The tree, degrees, walks and repeated requests add powers of logarithms. This gives $\widetilde O(d^2+md)$ in the paper's arithmetic model.

If we receive an **exact linear circuit** for $A$, pack the output labels. Run the circuit backwards, passing each weight to its predecessors multiplied by the corresponding edge coefficients. This computes $A^\top E$. For a circuit for $H$, multiply the reverse result by $\sqrt d$. The size $S$ counts the description, inputs, outputs, constants, gates and every wire incidence. Charge $P$ to obtain the circuit. The cost becomes $P+\widetilde O(S+md)$. A black box returning only forward products gives us no list of edges to reverse.

### What a verifier gets

The walk actually gives $|z_{ip}|<\lambda-\log(4/3)/\lambda$. That margin lets the verifier round each normalized input toward zero in steps of $1/Q'$, where $Q'=\lceil32d(1+\lambda)\rceil$. Compute the resulting signed sums $z'_{ip}$ with one degree-one request and check $|z'_{ip}|+d/Q'\le\lambda$. The extra $d/Q'$ covers all the rounding. The margin pays for that allowance and for the change in the sum itself.

This check is sufficient. A good mask found another way can miss it. In the [width-eight fixture][boundary] all 256 masks meet the original bound and 16 fail the rounded test.

The [Lean statements][statements] establish the constructed selectors, acceptance and bounds on the charged passes. The [product proof][product] separates the common mask from the orthogonality needed for dot products. Counting elementary operations within each pass is a written argument. Exact real operations can act on very long integer registers here. At $m=128,d=64$ the specified outer walk alone schedules about $2.18\times10^{99}$ steps. **The proof gives a complexity bound. Running this walk would be impractical even for that small example.**

## 7. Return to the dot product of 4

Suppose we want to store the transformed activation with four bits per entry. Keep the transformed weight exact. For this illustration put all 16 activations in one group, set the step to $0.9$ times the activation peak divided by 7, divide by the step, round to the nearest integer (ties to even), clip to $[-7,7]$ and multiply back by the step. Use exact arithmetic here.

For our shared mask $s$, the peak is 2. The only overlap is at the upper left, where 2 becomes $7\times(1.8/7)=1.8$. The dot product becomes $1.8\times2=3.6$.

Now flip the first two diagonal cells of $s$. The peaks are still 2 and 2, but the outputs overlap in eight cells. Six contribute $+1$ and two contribute $-1$ before rounding. In each of these cells the activation magnitude 1 rounds to code magnitude 4 and decodes to $36/35$. The dot product becomes $(6-2)\times36/35=144/35$.

Finally flip **all four** diagonal cells of the original $s$. Both peaks fall to 1, the smallest possible for vectors of norm 4 in 16 positions. Every activation entry now has magnitude 1, so every one shrinks by 10%. What happens to the dot product?

![The three masks preserve 4 before rounding. After rounding the original mask gives 3.6, two flips give about 4.114 and four flips give 3.6 even though the last mask has the lowest peaks.](shared-signs-from-a-table-or-circuit-figures/06-rounding.svg)

*Figure 6. The two-flip mask misses by $4/35$. The flattest mask misses by $2/5$, three and a half times as much. All three masks pass the peak test.*

**Try changing just one rule.** Use the full peak divided by 7 for the step. The three answers become $4,\ 32/7,\ 4$. At peak 2 the magnitude 1 lands halfway between codes 3 and 4, so the tie goes to the even code 4. The best of the three under 90% clipping now has the largest error.

H1 controls a maximum. The layer sees **where** the rounding residual lands and **how** the weight combines it. That is why [H2][h2] measures the output directly.

## 8. What would carry over to Qwen4?

The [Qwen4-35B-A3B BF16 configuration][bf16] and its [FP8 version][fp8] both give the shared expert and each routed expert an intermediate width of 512 and a hidden width of 2,048. The [down projection][model] takes the 512 numbers after the gated product and returns 2,048. A [router][qcard] selects eight of 256 experts per token, alongside a shared expert. Let $T$ count only the tokens actually processed by the expert under study.

| What we put in the bank | Width $d$ | Count $m$ | When does $m\ge d$? |
| --- | ---: | ---: | --- |
| Down projection, tokens and weight columns together | 512 | $T+2048$ | Even one token suffices |
| A single up projection, tokens and weight columns together | 2,048 | $T+512$ | From 1,536 tokens |
| Down activations alone, one mask shared over four groups of 128 | 128 | $4T$ | From 32 tokens |

For the first row, write the product as $(T\times512)(512\times2048)$. A library may store the second matrix transposed. Its 2,048 output channels supply 2,048 width-512 vectors. With one token, the per-vector peak bound is about $5.52$ times that vector's root mean square, or $0.244$ times its Euclidean norm.

For the last row, 32 tokens give 128 groups. Only the activation groups are in this bank. To preserve the exact product before rounding, apply the inverse transform to each group before using the original weight matrix, or transform the corresponding weight slices too. Falling below the simple size cutoff does not prove a lower bound.

**The guarantee is for the vectors supplied when the mask is chosen.** For example, fix a Walsh mask $s$. A future input equal to $s$ would turn into all plus signs before mixing and reach peak $\sqrt{512}\approx22.63$, far above $5.52$ for this unit-RMS input. A new token might pass a direct check with the existing mask. Choosing a fresh mask would cost another selection. Standard Walsh mixing already satisfies orthogonality and has a [simpler selector][walsh].

The [FP8 configuration][fp8] excludes the shared down projection from conversion. The [tensor index][index] lists inverse scales for 10,240 routed down projections. We used the same first-block BF16 routing for both sets of routed weights, reconstructing the FP8 weights in FP32. This comparison isolates the effect of changing the expert weights on fixed inputs. Native FP8 routing could differ.

## 9. What ran in practice?

Section 6 left us with a useful verifier and a walk far too long to run. **Try a cheap mask first.** Start with all plus signs and check every vector. If any fail, use the [coordinate rule][coordinate] to choose new signs for up to $\lceil m/d\rceil$ failing vectors. Apply those signs to **both** factors and check the entire bank again. Each repair keeps the earlier protected vectors and adds a batch. Stop as soon as the certificate passes.

### One failing column

Take [general-gauge trial 21][demo] from the experiments of Sao et al. Both factors are $64\times64$. Their 64 rows and 64 columns give $m=128$ at $d=64$. The allowed peak in units of each vector’s root mean square is

$$
\lambda=\sqrt{2\ln(4\cdot128\cdot64)}\approx4.560.
$$

On the supplied Paley × Walsh table, just one vector failed with all plus signs. Right column 35, counting from zero, reached **4.578**. Choosing new signs from that column alone, with the original bank’s limit, brought it down to **1.777**.

> **Predict 6.** The only failing column now passes. Can we stop?

![Across 128 vectors, column 35 falls from 4.578 to 1.777 times RMS and column 41 rises from 2.785 to 3.664. All final peaks are below 4.560.](shared-signs-from-a-table-or-circuit-figures/07-repair.svg)

*Figure 7. Each line follows one vector through the change of mask. The peak rose for 55 vectors. Column 41 now sets the maximum. The [executable example][demo] checks all 4,096 product entries exactly.*

We regenerated [199 products][sao-runs] and supplied two tables for each. The starting mask passed 396 times. A single repair sufficed in the other two cases. Meeting the peak bound leaves room to improve other objectives. On the authors’ leading error objective, each table beat their deterministic routine in only one of 100 dense square cases.

### A repair on Qwen4 weights

We ran the Qwen4-35B-A3B prefix through the first text block’s expert projections. [Expert 29][routes] received seven calibration tokens, so the down projection supplied $7+2048=2055$ vectors of width 512. A **weight** for output channel 1,423 triggered a repair. On the mixed table with BF16 weights, the largest peak fell from **5.799 to 5.495** against a limit of **5.523**.

Across [519 bank configurations][study], all 1,048 table–bank pairs passed. Of these, 992 included both operands. Fourteen routed experts received no calibration tokens. Their two weight settings and two tables account for the other 56 pairs. Weights triggered all 18 routed repairs, each in a bank that also contained activations. One repair came from a conservative rejection by the rounded check. The five shared-projection repairs occurred on a deliberately aligned stress table.

**What did it cost?** On one Spark CPU core, the [shared calibration bank][times] had 576 activations and 2,048 weights. Warm median selection on Walsh took **347 ms** with packed verification, **27 ms** with the same decisions checked densely and **945 ms** with full coordinate selection. On this bank, all plus signs passed immediately. A random draw with a dense check also took about 27 ms. These are calibration times after common setup. We did not time a decoder.

The [short path][algorithm] allows three repairs. The proof can then fall back to the expensive walk. Our implementation for widths up to 512 uses a slower full coordinate selector at that point. A [constructed bank at width 128][stress] forced all four checks to fail and reached that fallback. The wider test harness reports exhaustion after four failures. Every application pair in this experiment passed within two checks. A practical worst-case near-linear implementation remains open.

### Does a passing mask help after rounding?

Figure 6 warns us to measure the output. On the ordinary shared tables all plus signs already passed. We tried spending the repair budget **before** a rejection. With $m=2624$ and $d=512$ we can protect $\lceil2624/512\rceil=6$ rows. We picked activation rows 0, 96, 192, 288, 384 and 480, checked the resulting mask on all 2,624 vectors, then froze it. We coded both operands at four bits, one group of 512 per vector with clipping at 90% of its peak. We measured the shared down projection before the output gate.

[All three tables passed the peak check][layer]. We scored 12 positions per document. In a [post hoc comparison][parents], the frozen Walsh and Paley masks each beat their all-plus rotation on **all 768 held-out documents** by total squared output error. The two tables used the same documents. Across six domains the reduction in total squared error was **18.1–30.7%** versus plain rotation and **1.52–5.84%** versus the best of the cost-matched search winners in each domain. The latter comparison gives search the benefit of hindsight.

Mixed also beat plain in every domain, yet lost to the best matched search in all six. A separate [activation-only test][routed-errors] missed the target for the 99th percentile of error on routed documentation inputs. In [earlier Qwen2.5 tests][trial], the MLP mask passed all four comparisons on the full panel (layers 4 and 12, each on prose and code). When we split each comparison by prior use, [seven of 20 subgroup tests][exposure] exceeded the comparative 99th-percentile limit. The positive Qwen4 error result concerns one shared projection with both operands coded. The next experiment is to freeze the six-row rule before inspecting other layers.

## Speaker notes

| Show | What to say |
| --- | --- |
| 1 · Two peaks | “We can flatten each side perfectly and get the wrong answer. The same signs on both sides cancel. Watch the upper-left cell.” |
| 2 · The bank | “We get one vector per row and one per column. Once their count covers the inner dimension, we can afford to read the whole transform.” |
| 3 · Two moves | “The expected score starts at half the danger level. Move many signs a little. Average forward and backward to cancel the linear part.” |
| 4 · Four rows | “The squares survive. We choose the cheaper reversal for their weighted total. The cap keeps track of rows that the average could hide.” |
| 5 · Remainders | “The walks only ask for sums of powers. These two remainders let one square answer two questions. This is where exact arithmetic matters.” |
| 6 · Rounding | “The guarantee ends at the peak. Ask where the rounding error goes when the weights multiply it.” |
| 7 · Repair | “Column 35 suggested a new mask. Watch column 41 take the lead. Checking all 128 vectors is what lets us stop.” |
| Qwen4 · Six rows | “Six activations proposed the signs. We checked all 2,624 vectors. Then we froze the signs and measured four-bit error on other documents. Which comparison would you choose?” |

**Where to stop the claim.** For a raw arbitrary Hadamard and a very small bank, even reading the whole table can exceed the target. A fast circuit helps only if it is supplied or cheap enough to obtain. [Unrestricted H1 remains open][h1].

## Check the examples

From the repository root, with Python 3.11 or newer and no extra packages, run

```sh
python3 -B scripts/replay_shared_signs_guide.py
python3 -B artifacts/kh-sprint-2026-12-19/formalization/certificate_boundary.py
python3 -B artifacts/h1-qwen4/demo.py
python3 -B artifacts/h1-qwen4/verify.py
```

The [first script][replay] checks the displayed masks, the permutation of outputs and every entry of the square product under all five shared masks. Look for $18/5,\ 144/35,\ 18/5$ in the last three rounding cases. It checks both scale rules, the three steps to the illustrated grid point, the gap identity, the energy totals and the remainders. The [second script][boundary] checks the conservative certificate. Neither runs the enormous walk schedule. For the proof and independent integer replay, see the [formalization guide][lean] and [third-edition review][review].

The [third script][demo] replays Figure 7 from the stored binary64 factors. It prints both columns’ peaks and checks the product exactly. The [fourth][verify] counts table–bank pairs, checks the archived timings and recomputes the held-out comparisons, including failures. These commands require no model files. The [full replay][reproduce] explains how the activations and timings were obtained.

## Worked answers

1. **Two perfect peaks.** Both signed inputs are $y$. Mixing leaves $y$ unchanged, so both peaks are 1. Their dot product becomes $y\cdot y=16$. Independent masks erased the six disagreements.
2. **Count the vectors.** There are $M+N$ vectors of length $K$. At the given shape the bank contains $2049\times512=1{,}049{,}088$ numbers. The sign table contains $512^2=262{,}144$ entries. It is smaller even though there is only one activation row.
3. **Two live positions.** Each loses $h^2=1/4$ of gap on average. The gap goes from $3/2$ to either zero or two, giving mean one. The third position was frozen.
4. **All four units.** Nonnegative energies of mean one sum to four. In the top Walsh row the four halves become two ones and then a two. Its final square is four. Every other row ends at zero.
5. **A transpose matters.** The forward product gives $(5185,-2753)^\top$. Its entries sum to 2432. Squaring gives residues $(0,4)$, the right answers assigned to the wrong rows. The matrix in this example is nonsymmetric.
6. **The maximum moved.** Keep checking. The same new signs affect all 128 vectors. Column 41 rose from 2.785 to 3.664 times RMS. Only after checking every vector do we know that this new maximum is below 4.560.

[sao]: https://arxiv.org/html/2609.05641v1#S7
[h1]: ../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md
[h2]: ../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md
[scope]: ../artifacts/kh-sprint-2026-12-19/h1/scope.md
[tex]: shared-signs-from-a-table-or-circuit-v3.tex
[lean]: ../lean/WalshSigns/Scan/README.md
[statements]: ../lean/WalshSigns/Scan.lean
[product]: ../lean/WalshSigns/Scan/Product.lean
[walsh]: ../records/73193263-8646-4757-b4e3-57aab9e79b51.md
[boundary]: ../artifacts/kh-sprint-2026-12-19/formalization/certificate_boundary.py
[replay]: ../scripts/replay_shared_signs_guide.py
[trial]: ../artifacts/kh-sprint-2026-12-19/h2/README.md
[exposure]: ../artifacts/kh-sprint-2026-12-19/h2/exposure.md
[review]: ../records/c7f03a22-5ca7-434b-a25c-574c456eafae.md
[study]: ../artifacts/h1-qwen4/README.md
[sao-runs]: ../artifacts/h1-qwen4/README.md#the-authors-experiments
[routes]: ../artifacts/h1-qwen4/README.md#where-real-weights-needed-new-signs
[times]: ../artifacts/h1-qwen4/README.md#one-token-is-enough
[coordinate]: ../artifacts/h1-qwen4/fallback.md#input-and-rule
[algorithm]: ../artifacts/h1-qwen4/algorithm.md#pay-for-the-failing-rows
[stress]: ../artifacts/h1-qwen4/algorithm.md#an-exit-that-cannot-be-guaranteed
[layer]: ../artifacts/h1-qwen4/layer-error.md
[parents]: ../artifacts/h1-qwen4/layer-error.md#how-widely-did-the-gains-extend
[routed-errors]: ../artifacts/h1-qwen4/layer-error.md#what-happened-after-routing
[demo]: ../artifacts/h1-qwen4/demo.py
[verify]: ../artifacts/h1-qwen4/verify.py
[reproduce]: ../artifacts/h1-qwen4/reproduce.md
[qcard]: https://huggingface.co/Qwen/Qwen4-35B-A3B#model-overview
[bf16]: https://huggingface.co/Qwen/Qwen4-35B-A3B/blob/c93e56b88723044caa5fb44d752795e41f7a0cc8/config.json
[fp8]: https://huggingface.co/Qwen/Qwen4-35B-A3B-FP8/blob/96ea0a8503cae69ab63ba4710bce595e50d2998e/config.json
[index]: https://huggingface.co/Qwen/Qwen4-35B-A3B-FP8/resolve/96ea0a8503cae69ab63ba4710bce595e50d2998e/model.safetensors.index.json
[model]: https://github.com/huggingface/transformers/blob/3949eb255d59da5fcc314d7a328934064b588446/src/transformers/models/qwen4_moe/modeling_qwen4_moe.py#L643-L738
