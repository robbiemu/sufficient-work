# Paying optional work on one uniform winner

Use the directional notation of the [random price proof](README.md).
Every proper purchase on a row in $A$ lies within the directional
certificate. The challenge is that a row in $A$ can be a true loser.
The procedure below samples a uniform true winner while paying optional
work only on that winner.

For instance take one of two rows, query $(1,2,1)$, rows $(1,-2,-1)$
and $(-1,2,1)$, head visible and two unit-price blocks. The initial
upper choice is row 0. Its first purchase moves its upper score to 1
open, and row 1 belongs to both active sets. Its mandatory first purchase
leaves row 1 above row 0 by both endpoints. The label transfers to row 1.
The last purchase on row 1 is optional, since its lower score $-1$ already
exceeds the actual outsider score $-4/\sqrt6$. Finishing row 0 blindly
would have paid for the wrong optional tail.

## Ordered prefixes

Fix a realized panel during the argument. Write $D\le E$ if every
purchased prefix in $D$ is present in $E$. At the same depth of a given
row, membership of that row in $A$ persists when other rows advance,
since upper keys can only fall. The same holds in $B$ by monotone lower
keys. A full row in $A$ must be a true winner and can never leave $A$.
A full row cannot be in the intersection.

**Closure.** Repeatedly advance any row in $A\cap B$. If a closed
transcript $E$ contains the starting transcript, it contains every
advance. Otherwise the first missing advance would be enabled in $E$
by persistence. Thus closure is unique. In particular a closed
transcript containing every voluntary block of a run and its starting
transcript also contains all its forced blocks.

## One round

Begin with a closed state $C_0$ and distinct labels on the rows of $A$.
Some full rows may have been designated in previous rounds. Pick a
uniform label among the others. Fix it throughout this round.

* The reference states $C_0,C_1,\ldots,C_m$ advance one unfinished
  member of $A$ with least lower key, then close. Stop building them
  when all of $A$ is full. Keep labels on surviving IDs between closed
  states. Match remaining labels to new IDs in increasing order.
* At physical state $D$, always closed, simulate the longest prefix
  $C_j\le D$. A reference step is possible exactly when its first
  purchase is present, by closure. Let $i_j$ carry the chosen label
  in $C_j$. If full in $D$, designate $i_j$ and end the round.
  Otherwise advance $i_j$ once in $D$, close, and repeat.

The replay needs no unseen replies. In fact $A(C_j)=A(D)$. This is
immediate if all are full. Otherwise the next reference row has the
same depth in both states. It persists in $A(D)$, hence in the top $s$
by lower key at closure. All unfinished members of $A(C_j)$ have lower
keys at least that high and full members persist by upper key. This
proves the equality and the legality of each voluntary purchase. There
are only finitely many blocks.

## Why the label works

For the fixed panel let $C_d$ be the first reference state in which all
unfinished members of $A$ have lower key above $o$. From $C_0$ through
$C_d$ every new reference purchase is mandatory. An earlier voluntary row is
either a loser still challenging $w$ or a winner still challenged by
$o$. At $C_d$ all of $A$ are the true winners. Their lower keys stay
above every loser, so each later closed reference state keeps those IDs
and labels.

It remains to check that advancing one label out of reference order
cannot send its optional payments to a different winner.
For each $u\ge j$ let $E_u$ be the **physical voluntary purchases so
far absent from $C_u$**, recorded by ID and block. The sets decrease
with $u$. By closure $E_u$ is empty exactly when $D\le C_u$.
Maintain the invariant that every purchase in $E_u$ is on $i_u$, the
chosen label's row in $C_u$. It holds initially.

At the current $D$ write $i=i_j$. For every $u\ge j$ with the same
depth of $i$ in $C_u$ as in $D$, or a smaller one, we claim $i_u=i$.
If $E_u$ is nonempty, a shared purchase in $E_u\subseteq E_j$ proves
this by the invariant. Otherwise take the first $v\ge j$ with
$D\le C_v$. For $v\le h\le u$ the depth of $i$ agrees with $D$,
so $i$ remains in $A(C_h)$ by persistence. If $v>j$ then the nonempty
$E_{v-1}$ already places the label on $i$ just before $C_v$. If $v=j$
the label starts there. In either case it stays there.

Consequently a voluntary purchase now on $i$ maintains the invariant
at every reference state still missing this purchase. Closing adds no
voluntary purchases, and the replay index can only increase. This
proves the invariant by induction. On designating a full row, the same
claim puts it on the terminal reference label. Whenever a voluntary
purchase is optional, $C_d$ lacks that block. If $j\le d$, the claim
at $C_d$ puts the payment on that same terminal label. For later $j$ the
labels are already fixed.

The terminal reference labels are a fixed bijection to true winners,
independent of this round's coin, preserving the previously designated
full winners. Thus a fresh uniform label in each round samples the true
winners uniformly without replacement, even conditional on the paid
history. Once a winner is designated it is full. Later rounds never
charge it again.
