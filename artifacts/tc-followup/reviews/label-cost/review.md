# Can a random label pay for the wrong winner?

**Supported.** I checked the [random price proof](../../exact-set-random/README.md)
at [manifest](../../exact-set-random/SHA256SUMS)
`046d46d5e22f2c009383dc29c2a185f635e9b65fdaff083bcaf8be23dc2263fb`.
The sharp worst-case expected factor is $243/209$ for 16 of 64 under the
[ordered oracle](../../exact-set/README.md) with independent unrestricted
completions and positive query energy at every proper depth. This internal Codex review
covers unordered membership in [T1c1](../../../../records/5976515e-c00f-4a15-b71a-8b791824b963.md).
Update direction, restart charges and elapsed time remain separate.

## One round from any closed state

Every proper row can realize both signs, independently across rows.
Thus every sufficient transcript finishes one side. An outsider in $A$
still has upper key above $w$, and a winner in $B$ still has lower key
below $o$. Each test follows by counting the opposite rows. In particular
every intersection purchase is compulsory under either certificate.

Advancing other rows preserves each membership at fixed depth. Hence
any closed extension contains every forced step. Once a reference
purchase is present, all its ensuing closure steps can be replayed from
paid data. At the first missing step the reference row persists in $A$.
At closure it therefore ranks in the top $s$ by lower key. Every other
unfinished reference member ranks at least as high, and full members
persist. This proves equality of the two active sets.

The [transfer argument](../../exact-set-random/sampling.md) works even
if the round starts with extra purchases on either side. For a future
reference state, any missing physical voluntary purchase identifies the
label's row there by induction. It is also missing at the current replay
index. Once the reference contains all such purchases, it contains the
whole physical state by closure. From that first containment until the
row advances, membership persists, preserving its label. Thus the next
physical purchase preserves the induction at every index still missing
it. This also identifies a full designation with the terminal label.
Through the first reference state with all winner lower keys above $o$
only compulsory work was added. After it, the labels are fixed. Every
new optional payment therefore belongs to the designated winner.

Conditional on the panel and history **before** the draw, the reference
defines a fixed bijection preserving previously designated winners.
Fresh draws give a uniform permutation. To use a uniform pivot rank
after a possible early switch, expose the entire unswitched permutation
independently of the threshold.

In the [five-row example](audit.py) the initial IDs are $0,1,3$. The
reference moves to $0,2,4$ then $2,3,4$. True winner 3 leaves, then
returns carrying label 0. Choosing label 3 designates row 4 and pays
depths $(3,3,2,2,3)$ against compulsory depths $(3,3,2,2,2)$.

## Prices and sharpness

Let $p$ be the chance of finishing the 16 first on the base panel.
The base, small-group defect and large-group defect give excess
ratios at least $2(1-p)$, $17p/96$ and $49(1-p)/32$ respectively,
taking the worst fixed defect on each side. For a seed completing the
defective group first on the base, the path agrees through the changed
last purchase. Averaging its position over defect IDs charges a mean
$(s+1)/2$ full rows in addition to the compulsory opposite side. Even
on the base, leaving both sides unfinished admits a defect on one side
and a crossing on the other. This needs only finitely many witnesses.
Balancing the first two bounds forces $p=192/209$ at equality.

For the upper bound, if $y<z$, a surviving loser at $h=d(w_{\rm score})$
has positive visible dot by the open upper tag. Its actual score exceeds
$-Q_h$. At $g=d(-o_{\rm score})>h$ every winner first clears $o$,
and every loser has cleared $w$, including equality of numerical
endpoints via the open tags. This proves the savings inequalities even
with free blocks. A designated pivot stays in $A$, fixing the numerical
cut. When the threshold reaches $z$, excess is at most the smaller
of the pivot rank and $(s-z)_+$. Averaging saves $F_s(z)J_s(z)$
against $(s-z)_+$. The values of $J_s(s-C_s)$ are $2$ and $31/3$,
covering the two interval widths. For $x\ge y$ the opposite start adds
at most $p_t xF_t(x)$. In units of $1/209$ this is bounded by
$17\cdot16(16-x)/10$ for $s=16$. For $s=48$ it vanishes above $15/2$
and is at most $192\cdot11/2$ below. Both fit $34(s-x)$.

I also checked the [extension](../../exact-set-random/all-sizes.md).
When $x>y$, $z=y$ on the small side. Each nonpivot's chance of preceding
the pivot within the first $h$ places is $\sum_{j=1}^h(a-j)/(a(a-1))$
for $a>1$, at least $1/4$. For $a=1$ only the pivot contributes.
The fresh pass includes already full rows, so conditional expected
excess through the return is at most $(x+u_{\rm pivot})/2$. The convex combination
uses $H_b\le a$ and $H_b+1\le C_b$. In the reverse case $y>C_b$
precludes a return. The final quadratic increases to $15/8$ on $[0,1]$.

## Oracle and replay

Exact prefix dots and squared lengths with the query energy schedule
give numerical keys with attainment and ID tags. The reader retains
paid keys for replay. The switch compares numerical keys with remaining
query norms and uses the known common prices.
Attainment uses exact categorical sampling. A bounded number of fair bits
cannot realize $192/209$. Sharpness ranges over admissible queries and
panels for each schedule. For the fixed one-step query $(0,1)$ every
proper interval is $(-1,1)$ and every realized score lies inside, so
all readers must finish all rows and the factor is one.

Both source transcripts matched byte for byte. The [extra check](audit.py)
compares finite vector completions with tagged limits on 16,384 oriented
depth profiles including ties. It checks every next purchase against
compulsory depths and compares all 4,805 label choices from 1,922 closed
starts with a reference closing in reverse ID order. All passed.
Run from the repository root with Python 3.11.15 and assertions enabled.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/exact-set-random
r=artifacts/tc-followup/reviews/label-cost
shasum -a 256 -c "$r/inputs.sha256"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
python3.11 -B "$d/general.py" | cmp - "$d/general.txt"
python3.11 -B "$r/audit.py" | cmp - "$r/audit.txt"
~~~
