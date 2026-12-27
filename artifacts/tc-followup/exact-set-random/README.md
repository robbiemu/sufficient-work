# The price of always-correct random probes

**For 16 of 64 the sharp worst-case expected factor is $243/209$, about
1.163.** A deterministic reader needs a factor $4/3$. Both statements
compare continued candidate-block charges with the least sufficient
transcript on that same fixed panel. This note covers a single purchase
and every common ordered schedule in the [exact-set model](../exact-set/README.md).
A single switch suffices here. The [general proof](all-sizes.md) attains
the lower bound below for **every** $1\le k<n$ with at most two switches.

Keep independent unrestricted completions, positive readout lengths,
positive remaining query energy at every proper depth, exact keys with
attainment and ID tags, and a common nonnegative price schedule of positive
total. Normalize a row to cost one. The input is fixed before the coins.
Require the exact unordered full-gradient top set for every completion.
Query work, readouts, storage and the extra comparisons in this proof are
outside this ratio. This addresses the membership part of
[T1c1](../../../records/5976515e-c00f-4a15-b71a-8b791824b963.md).
The direction of an update and the cost of producing a model gradient
remain separate.

## Three fixed input families

Write $a=k\le b=n-k$ by reversing the entire key order if needed. Take
the [two extreme groups](../exact-set/README.md#a-sharp-deterministic-worst-case).
The query has head and last coordinate 1. The $a$ heads are $+1$, the
$b$ heads $-1$. All intervening entries vanish. In the base case the last
coordinate of every row equals its head. A defect changes just one last
coordinate to the opposite sign. It gives score zero and preserves the
answer.

Let $p$ be the probability of first finishing the $a$ group on the base
case. Finishing a group is necessary. The base optimum is $a$, so the
expected excess divided by optimum is at least $(1-p)(b-a)/a$. With a
uniform defect among the $a$ rows the $b$ opposite rows must all finish
and suffice alone. For each seed finishing the $a$ group first on the base
case, the order of its last-block purchases is unchanged through the
defect. Its mean position is $(a+1)/2$. Thus some fixed defect has excess
ratio at least $p(a+1)/(2b)$. Interchange groups for $(1-p)(b+1)/(2a)$.
These arguments also work for probability-one correctness by intersecting
the correctness events for the finitely many panels and one-row crossing
witnesses used here.

Set
$$
 C_a=(a+1)/2,\qquad C_b=\max\{(b+1)/2,b-a\},\qquad
 r=\frac{1}{b/C_a+a/C_b}.
$$
Balancing the bounds gives factor at least $1+r$. At $(16,48)$ the
binding inputs are the unchanged panel and the small-group defect,
giving $r=34/209$ and $p=192/209$. For example, paying 48 first on the
unchanged panel costs 32 extra against 16. Even a rare decision to start
that way matters.

## Spending one side in random order

Fix either direction. Call its selected group the winners of size $s$
and the other group the losers of size $t$. Let $w$ be the last winner
key and $o$ the best loser key. Use the score in this orientation, so the
bottom search negates scores and reverses priority. The
[ordered price proof](../reviews/ordered-price/review.md) gives two
prefix certificates. Completing winners costs $n-y$, completing losers
costs $n-x$. Here $x$ is the sum of **optional winner tails**, the costs
after each winner's first lower key above $o$. Similarly $y$ sums the
loser tails after the first upper key below $w$. The optimum is
$n-\max(x,y)$.

Let $A$ be the top $s$ by upper key and $B$ the bottom $t$ by lower key.
Any unfinished row of $A$ can advance within the first certificate. A
loser there still has upper key above $w$, since all winners have upper
key at least $w$. The reverse holds for $B$. An intersection row is
unfinished and mandatory in both certificates. Repeatedly advance such
rows to **close** a transcript. At closure $A$ is also the top $s$ by
lower key.

We need the following sampling fact. A reader can designate successive
true winners, each uniform among those undesignated, ending each round
with the chosen row full. It spends only within the first certificate
and **only the designated winner can cost optional work that round**.
In particular the rank $T$ of the last true winner is uniform on
$1,\ldots,s$, and by then the $s$th upper key equals $w$.

Here is the construction. A proof and a small example of changing rows
are in the [sampling lemma](sampling.md). Start each round closed.
Give the positions of $A$ distinct labels. Choose one label uniformly,
excluding previously designated full rows. Imagine a reference sweep
that advances the unfinished row of $A$ with smallest lower key and
closes again. Keep the labels of surviving IDs, matching departed labels
to newcomers in fixed order. Repeat until $A$ is full. From the actual
paid prefixes replay as many whole reference steps as possible. The
replayed and physical $A$ sets agree. Take the row carrying the chosen
label. If full, designate it and end the round. Otherwise advance it,
close and repeat the replay. Start a fresh reference sweep next round.
This uses no unpaid replies.

## An observable bound on savings

Write $Q_h$ for the remaining query norm after depth $h$, in the same
unnormalized score units as the endpoints. Write $c_h$ for cumulative
normalized price and $L$ for full depth. For a numerical score $u$ put
$$
 d(u)=\min\big(\{h<L:Q_h\le u\}\cup\{L\}\big),\qquad
 Z(u)=t(1-c_{d(u)}).
$$
Use $z=Z(w_{\rm score})$ in the analysis. In the reader use $\bar z$
computed from the numerical $s$th upper key. It decreases weakly, is at
least $z$, and equals $z$ by round $T$.

Two inequalities drive the switch,
$$
                  y\le z,\qquad (x-y)_+\le(s-z)_+ .
$$
Every proper upper score is at least $Q_h$, proving the first. If $y=z$,
the second follows from $x\le s$. Otherwise at $h=d(w_{\rm score})<L$
some loser still has upper key above $w$. Its visible dot is positive,
since a nonpositive dot gives an open upper end at $Q_h$. Its actual
score exceeds $-Q_h$, so $o_{\rm score}>-Q_h$. All winners have positive
dots from depth $h$ onward, since their scores reach $Q_h$. At
$g=d(-o_{\rm score})>h$ every winner first clears the lower test, using
the open lower end at $-Q_g$ if $g<L$. At that depth every loser clears
the upper test, since its dot must be negative if $g<L$. Thus
$x=s(1-c_g)$ and $y\ge t(1-c_g)$. This gives
$(x-y)_+\le(s-t)_+\le(s-z)_+$.

## A single switch

Start on the $a$ side with probability $p=rb/C_a$ and otherwise on the
$b$ side. Independently draw a threshold $\tau_s$. At each completed
round $j$, including zero, switch if
$$
                       \bar z\le\tau_s,\qquad j\le s-\bar z .
$$
On switching, finish with the opposite procedure using paid prefixes.
Otherwise finish the $s$ rounds. Either stop returns the true set.
The reader can draw from a finite distribution since $\bar z$ belongs
to the known list $t(1-c_h)$. Split each uniform interval at those
values and sample the resulting bins by length. Use the following
uniform thresholds at 16 of 64.

| Starting size $s$ | $C_s$ | Interval for $\tau_s$ |
|---:|---:|---:|
| 16 | $17/2$ | $[11/2,15/2]$ |
| 48 | $32$ | $[6,16]$ |

Suppose $x\ge y$. Without a switch the excess is $x-y$. Switching at
round $j$ costs at most $j$ extra, all optional work on the original
winners. Conditional on $\tau_s<z$ there is no switch. For
$\tau_s\ge z$ the excess is at most $\min(T,(s-z)_+)$. Indeed if
$T\le s-z$ the switch happens by $T$. Otherwise any switch still satisfies
the round cap and the no-switch bound suffices. This analysis can expose
the unswitched random order even when the reader stops early.

Write $F_s(v)=\Pr(\tau_s\ge v)$ and
$$
 J_s(v)=\frac1s\sum_{j=1}^s(s-v-j)_+.
$$
The expected excess on this branch is at most
$(s-z)_+-F_s(z)J_s(z)\le C_s$. For $z\ge s-C_s$ this is immediate.
When $F_s(z)=1$ use $\mathbb E T=(s+1)/2$. Between those cases
$F_s(z)$ is $(s-C_s-z)$ divided by the interval width, and
$J_s(z)\ge J_s(s-C_s)$. These last values are $2$ and $31/3$,
at least the corresponding widths.

On the opposite branch the original cheaper certificate would have
finished at optimum. Switching can spend at most $x$ extra and requires
its threshold at least $x$. The combined bound is therefore
$$
          p_s C_s + p_t x F_t(x) \le r t + r(s-x)
                              = r\,\mathrm{OPT},
$$
where $p_a=p,\ p_b=1-p$ and the starting sizes label the two branches.
For $s=16$ use $xF_{48}(x)\le16(16-x)/10$ and $p_{48}=17/209$.
For $s=48$ the term vanishes above $15/2$. Below it
$xF_{16}(x)\le11/2$ and $p_{16}=192/209$. This proves the claimed match.

The [general proof](all-sizes.md) sharpens the first estimate and caps
the cost of switching away from the cheaper side. At a balanced cut
$a=b$ the factor is $1+(a+1)/(4a)$, including $3/2$ for two rows.
The guarantee needs the stated common ordered price schedule and
unrestricted independent tails. It supplies no speed measurement or
optimality claim for a replay bank. A follow-up is whether unequal
per-row prices permit a similar exact comparison.

## Checks

This is an internal Codex derivation and computational check. The
[reader](check.py) receives only one next prefix at a time. The separate
full-data calculation checks membership, compulsory depths, payments
and uniformity over the possible label choices. It uses the archived
endpoint arithmetic. The checks include 7,296 orders on small panels
and both tight 64-row families. The [general replay](general.py)
integrates over the threshold bins and label choices on 640 additional
small inputs and cuts. It also reproduces the 22-row failure of omitting
the return using symmetry within the repeated row types.

From the repository root with Python 3.11.15, standard library and
assertions enabled, run

~~~sh
set -eo pipefail
d=artifacts/tc-followup/exact-set-random
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
python3.11 -B "$d/general.py" | cmp - "$d/general.txt"
~~~
