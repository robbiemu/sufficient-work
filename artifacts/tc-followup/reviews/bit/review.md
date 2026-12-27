# One shared bit across several columns

**Verdict.** The theorem and scalar cap in [PR #22, section B](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8076557428), attributed to ChatGPT 6.3 Pro, hold under the stated assumptions, including equality at the thresholds. This independent Codex audit used the supplied text, the [scalar result](../../../tc-overnight/shared/theory/one-bit-moments.md) and the [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) at `8e0069e1566e73d77940a5c363b619a09b0ceaa7`. This settles a fixed ternary subproblem. General rates, transforms, clipping, vector and nested-lattice quantization remain open under that criterion.

## Statement checked

Let $(Z,S)$ have any finite law on $[3/4,1]\times\{\pm1\}^d$, with independent fair $R$. Target $(XS,X)$ for $X=RZ$, using expected squared errors summed across columns. Decode $(UV,UW)$ directly from fixed nonempty ternary scalar, row and scalar books whose cardinality product counts all triples and is at most two. Joint selectors see $(X,S,1)$. Separate selectors see only their corresponding factor. Source-independent randomization is allowed.

Write $K=\#\{i:S_i=-1\}$, $d_0=E[(1-Z)^2]$, $H=E[2Z-1]$, $A=4E[Z]=2H+2$, $C=4E[ZK]$. The constraint $D_2\le B$ is feasible exactly when $b=B-d_0\ge0$. For $d\ge2$ and $C\le H$, the minimum first excess $D_1-d\,d_0$ is

$$C-\max_{0\le f\le1,\ E[4Zf]\le b} E[4Z(2J-d)f].$$

Use $J=K$ and $f(Z,S)$ jointly, or $J=E[K\mid Z]$ and $f(Z)$ separately.

## Proof audit

Against magnitude $z$, excess over $(1-z)^2$ is zero for a correct sign, $h=2z-1$ for zero and $4z$ for a wrong sign. With shared signs and all-positive private words, flipping $R$ costs $4Z$ and saves $4Z(2K-d)$. Averaging flip probabilities over $R$ preserves both losses. Moving budget to a higher gain per unit cost improves the result, so take positive $2J-d$ in decreasing order and split the last mass as needed. All profitable mass fits at $b\ge C$ since $J>d/2\ge1$ there and $E[4ZJ]=C$.

* A missing sign costs at least $H/2$ per coordinate by symmetry. A constant costs at least $H$. Thus two deficiencies or one constant cannot improve on $C$. This covers bits spent only on $W$, shared books missing a sign, and zeros in a fixed first row. A separate $V$ bit cannot observe $R$ and costs at least $dH$.
* If both signs are available everywhere, the two first rows are antipodal. A mixed row misses at least one sign when $K=0$, costing at least $A-C>C$. For uniform rows, a constant second output forces $b\ge H$, allowing every profitable flip. In the opposite orientation, if $b<C$, the $4Z$-weighted mass of first rows agreeing with $R$ is at most $b$. The remaining rows give excess at least $d(A-b)-C>C$. For $b\ge C$ optimizing the first row alone suffices. Equal orientation yields the display.
* The remaining joint $V$ bit has constant second output, so $b\ge H$. After excluding constants, the single deficient coordinate contains zero and a sign. The row norms squared differ by one and $S\cdot(p-q)$ is odd for the two rows $p,q$. Thus $2Z|S\cdot(p-q)|>1$, forcing opposite minimizing choices for opposite $R$. Complete the zero to make the rows antipodal. If the completed choice at $R=1$ misses $m$ signs of $S$, including indicator $j$ at the filled coordinate, averaging costs $h/2+4Zm-2Zj\ge h/2+2Zm$. Mixed completions therefore cost at least $(H+A-C)/2>H$. Uniform completions cost at least $(H+M)/2\ge M$ for $M=4E[Z\min(K,d-K)]\le C$. The shared construction attains $M$ here. Case `tight` checks equality for the deficient book.

For $d=1$ the conditional cap $p(Z)=P(S=-1\mid Z)\le1/6$ implies $4Zp\le h$ and $Z(1-2p)\ge1/2$. Jointly the two excesses sum to at least $C$. A constant task or two missing signs cost at least $H$, and two full signs cost at least $\min(C,A-C)=C$ in total. Flipping on reversals attains first excess $(C-b)_+$. Separately a private bit cannot predict $R$, and for a shared bit $R$ is a nearest ternary value to the conditional mean, ties included. First excess $C$ is optimal even deterministically.

## Examples and limits

At $d=2,Z=1$, simultaneous reversals of probability $1/32$ give joint excess $(1/4-2b)_+$. Mutually exclusive reversals of probability $1/32$ each offer no gain. Both sources have the same column marginals and the same target and factor singular values by fixed magnitudes. Both separate curves stay at $1/4$. With varying $Z$, `several-slopes` gives joint gains per unit cost $3,1$ and separate gains $2,1/2$.

At the second floor, for either contract and any law in the model, the exact first excess is

$$\sum_i\min(C_i,A-C_i,H),\qquad C_i=4E[Z\mathbf1_{\{S_i=-1\}}].$$

Indeed the second prediction must be $R$. A shared bit then predicts $R$ times any fixed ternary row. A private second bit leaves a constant first row costing at least $dH$. Thus the baseline is optimal here exactly when every $C_i\le H$. At $Z=3/4$ reversing just one column with probability $p>1/6$ gives $C=3p>H=1/2$. Zeroing it wins, proving uniform sharpness for both thresholds. Individual laws may go further. In `outside-valid` both columns reverse together with probability $1/8$ at $Z=3/4$, and the full formula holds with $C=3/4>H$.

* In `columnwise` the atoms $(3/4,-+),(1,+-),(1,++)$ have weights $(4,3,17)/24$. Both $C_i=1/2<H=11/12$, yet $C=1$. Neither tail offers gains. Both contracts can drop column two and flip at $Z=3/4$, attaining excess $11/12$ at $b=1/2$. The floor condition alone fails at larger budgets.
* In `scalar-global` the atoms $(3/4,-),(3/4,+),(1,+)$ have weights $(3,9,4)/16$. Here $C=9/16<H=5/8$. Even without a conditional majority reversal, sending one only at $X=1$ and zero otherwise with $V=W=1$ gives both excesses $1/2$. The aggregate bound alone loses the scalar separate conclusion.
* In `randomized` both signs reverse at $Z=3/4$ with mass $1/8$, otherwise both are positive at $Z=1$. At $b=3/32$ flipping a quarter of the rare group achieves $9/16$ under either contract. Deterministic selectors attain only $3/4$.

## Exact verification

[Independent enumeration](check.py) checks [15 finite laws](check.txt) under each contract, with 108, 567 and 3,888 books for $d=1,2,3$. It groups direct squared losses by the active observation, discards dominated labels in each group and sums the remaining deterministic choices. The proposed curve is convex and nonincreasing, so testing those points bounds every randomized mixture. A single book attains all knots, covering interpolated budgets without mixing books. This checks new examples and the stated two-column pair. The reviewer's own seven-law replay was not run.

Run from the project root with Python 3.11.15 and the standard library.

```sh
bundle=artifacts/tc-followup/reviews/bit
shasum -a 256 -c "$bundle/inputs.sha256"
(cd "$bundle" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$bundle/check.py" | diff -u "$bundle/check.txt" -
```
