# Many extensions can stop halfway

[Eriksson, Theorem 1.1](https://airr.science/papers/ARR-2026-79SY4NJKH18HF8DW/versions/v1/) estimates how many labelled short **partial** sign Hadamards there are. Its Theorem 1.5 already gives prefixes with no next row by taking an odd number of horizontal copies of a square Hadamard. That repetition alone cannot give a strictly rectangular example at a power-of-two width. Here we ask whether a prefix with many possible extensions at the widths of [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) must be useful for a square input.

We adapt a modular obstruction from [Zhou, Proposition 3.1, crediting Puniru](https://aixiv.online/pdf/2612.09653v1#page=2). That proof uses a functional modulo five to rule out a single extra sign row. Our functional modulo three forces a pair of entries in **every** extra row, limiting the total height. The construction, height bound and counting injection below are elementary. The numerical asymptotics invoke named preprints conditionally.

## A fixed prefix with exact maximum height

Let $d=16\cdot64^j$ for $j\ge1$. Write $W$ for the order-eight Walsh matrix, $V$ for its seven nonconstant columns, and $J$ for the eight-by-eight all-ones matrix. Form
$$
B=[J-2I\mid V\mid V\mid V\mid V],\qquad
G=[W\mid B\mid\cdots\mid B],\qquad P_d=[G\mid G],
$$
where $G$ uses $(d-16)/72$ copies of $B$. This is integral since $64\equiv1\pmod9$. The same formula defines $P_{16}$ with zero copies. The width-36 block has Gram
$$
BB^\top=4I+4J+4(8I-J)=36I,
$$
so $P_dP_d^\top=dI$. All columns of $B$ sum to six or zero. Only the two copies of the first column of $W$, at positions $a,b$, have sum nonzero modulo three. For any sign row $z$ orthogonal to $P_d$, summing its eight equations modulo three gives $8(z_a+z_b)\equiv0$, forcing $z_a=-z_b$.

Each new row normalized by $\sqrt d$ therefore contributes $4/d$ to the squared projection of $e_a-e_b$ onto the added row span. By orthogonality this totals at most two. At most $d/2$ rows can be added. This is attained by appending $[W_{d/2}\mid-W_{d/2}]$. Thus the maximum height is exactly $8+d/2<d$. Equivalently, any proposed full completion would give the two columns dot product $16-d$. At $d=16$ the same construction is square after extension, explaining the strict lower cutoff.

## How many short extensions can coexist with that obstruction?

Let $H(h,L)$ count labelled $h\times L$ sign tables of orthogonal rows. Let $E_d(t)$ count ordered extensions of the **same** eight fixed rows by $t$ more rows. Appending $[A\mid-A]$ gives $E_d(t)\ge H(t,d/2)$. We can avoid losing half the leading exponent.

For $1\le t\le d/128$, take the smallest $w=16\cdot64^i\ge2t$ with $i\ge0$. Then $w\le128t$ and $w<d$ (indeed $2t\le d/64$). After a fixed column permutation the prefix is $P_w$ followed by 36 groups, one for each column of $B$, repeated $L=(d-w)/36$ times apiece. Both powers are congruent to 16 modulo 144, so $4\mid L$. Use a fixed first $t$ rows of $[W_{w/2}\mid-W_{w/2}]$ on $P_w$. In each remaining group independently put any $t$ mutually orthogonal balanced sign rows of length $L$. Balance makes every new row orthogonal to the old rows there. Row Grams add and different choices give different extensions after undoing the permutation.

Normalizing the first row of a partial table to all ones by column signs has exactly $2^L$ preimages per normalized table. Removing this first row gives exactly the balanced choices. Hence
$$
E_d(t)\ \ge\ \left( H(t+1,L)/2^L \right)^{36}.
$$
This exact inequality does not require any asymptotic formula.

* Assuming [Eriksson, Theorem 1.1](https://airr.science/papers/ARR-2026-79SY4NJKH18HF8DW/versions/v1/), whenever $L/4\ge1024(t+1)^2\ln(t+1)$ in this range, $\log_2 H(t+1,L)\ge(t+1)L-O((t+1)^2\log L)$. Indeed the negative corrections of orders $(t+1)^3/L$ and $(t+1)^4/L^2$ fit this error. Thus $\log_2 E_d(t)\ge td-O(t^2\log d)$ since the fixed part costs $tw\le128t^2$ bits.
* [Blackthorn, Theorem 4.4(2)](https://hexagonmath.org/pdf/2612.00850v1#page=27) independently implies the same bound for $t+1\le c_* L/\log L$ with its absolute constant. Its extra error is $O(t+t^3/L)$. This covers $t=o(d/\log d)$ eventually, since $L=\Theta(d)$. Together with $E_d(t)\le2^{td}$ it gives $(1-o(1))td$ bits in this range. For sufficiently small fixed $c>0$ and $t=\lfloor cd/\log d\rfloor$ it gives $\Omega(d^2/\log d)$ bits.

This concerns leading logarithms. It establishes neither a nonvanishing failure fraction for uniformly sampled partial tables nor a positive number of square completions. It shows that the leading rate alone can be realized entirely by extensions of a fixed prefix which can never become square. A reverse use of partial counts for HS would need additional information about joint square completion and how queries elsewhere constrain the visible rows. [The companion example](prefix.md) examines that second condition.

## Replay

Run `python3 -B artifacts/h-followup/count_check.py`. It checks the endpoint at width 16, all pairs in a 520-row maximal extension at width 1,024 and a grouped extension at width 65,536. The tiny grouped case checks the factor $2^L$ by enumeration. No numerical check here verifies either preprint's analytic estimates.
