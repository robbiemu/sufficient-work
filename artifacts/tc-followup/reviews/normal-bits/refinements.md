# A narrower interval on the same public data

Use the weights, two public banks, notation and numerical envelope of the [reviewed construction](../../normal-bits/construction.md). Keep $1\le g\le128$, $m=64g$ and $k\ge584+4g$. All raw changes below fit in the original columns and use normal BF16 magnitudes in the envelope. They preserve the A8 codes and scales. Write $t=2^{-83}$ and let $M$ be the original number of consecutive gains. The [integer replay](check.py) gives the counts in [check.txt](check.txt).

## One shared change of gain

In the third high-drive column, change a prefix of $j$ of the 512 common drive entries from $8$ to $8-1/32$, with $0\le j\le512$. Both inputs are strictly inside the same rounding cell. Each of the 52 regular high-drive rows has $Q_7-Q_8=512$ and drive weight $15/16$. Its gain changes by $2\cdot512\cdot(15/16)(-1/32)$. The total per tile is $-1560j$. The low rows have zero weight on these addresses. The offset row has zero decoded product, so this column can change its baseline. The public prefix rule determines that change once $j$ is known.

Put $s=1560\cdot2^{83}$. Normalize the gain vector by subtracting the common value at private word zero and $j=512$, then divide by $t$. Its possible values are $\{0,\ldots,M-1\}^g+a s\mathbf1$ for $0\le a\le512$. A new cube meets the union of the earlier cubes exactly in its overlap with the immediate predecessor. Here $s<M$. The first-task vector count and the count for distinct second-task coordinates are respectively

$$
U=M^g+512\big[M^g-(M-s)^g\big],
\qquad
D=(M)_g+512\big[(M)_g-(M-s)_g\big].
$$

For the second formula restrict every overlap to tuples with distinct coordinates. Use the first containing cube for a normalized vector $v$. Its index is $a=\max(0,\lceil(\max_i v_i-M+1)/s\rceil)$. This recovers one canonical prefix $j=512-a$ and private words $v_i-as$. Across tiles of a single source, the gain spread is still $(M-1)t$. Even after the full shared decrease, the least first gain is greater than $85{,}766{,}148-640{,}000-798{,}720>63\cdot1{,}280{,}000$. The second gains stay negative. The original threshold argument therefore recovers both normalized vectors.

## More loss values at a fixed gain

Use the six low columns for digits 5 through 10. Five have A8 scale $1/32$ and the last has scale $1/8$. Initially all 512 shared high-drive coordinates on each column encode to zero and have raw value zero. Their weights vanish on the 11 low rows. The 52 regular high-drive rows and the extra offset row have $Q_7=Q_8=0$ in these columns. Changing these inputs can alter only a mask-independent loss.

For scale $s_a$ take the largest strictly interior positive BF16 value $x_* =255s_a/512$. Fill one coordinate after another from zero up to $x_*$ through the normal BF16 levels of magnitude at least $2^{-14}$. Complete one column before starting the next. A level increment is at most $2^{-12}$. Every original regular target in these columns is nonnegative and at most $7/32$ from the two positive private inputs. After the changes its magnitude stays below 31. Its increment has magnitude at most $(15/16)2^{-12}$. The offset row starts at zero and its magnitude stays below 33 by summing all 512 absolute weight bounds. A single step changes its target by at most $(129/128)2^{-12}$. The change in the total squared loss at a step has absolute value at most

$$
52g\cdot62(15/16)2^{-12}
+66(129/128)2^{-12}<102
$$

even at $g=128$. Every change lies on the $2^{-80}$ grid because all affected exact products are multiples of $2^{-40}$ and both decoded products vanish.

At the end of each column every regular target has increased by $512(15/16)x_*$. The endpoint increase in loss is at least $52g[512(15/16)x_*]^2$. The extra row's squared loss is nonnegative. The four original square-bearing columns are disjoint from this path and from the common prefix column. At every path state they supply a complete interval of $2^{90}$ consecutive $2^{-80}$ ticks, of physical width just under 1024. Neighboring intervals overlap. Summing the six endpoint bounds and including the original interval gives at least

$$
A=2^{90}+2^{80}\cdot52g
\left(512\frac{15}{16}\frac{255}{4096}\right)^2\frac{21}{16}
$$

consecutive offset labels, starting from the baseline at zero path and zero roots, for every canonical gain vector. The factor $21/16$ includes five columns at a quarter of the larger amplitude. A fixed first path state and choice of four roots for each reachable label gives a finite public family. Recover the label by subtracting the zero-path, zero-root all-/8 loss rebuilt from the canonical vector.

The resulting priced family has $A^2 U D$ distinguishable inputs. On the ordered subfamily the mask-only and priced interfaces distinguish $A D$ and $A^2 D^2/g!$ labels respectively. To see the latter, the distinct vectors have the same count for each coordinate ordering. Mask selection on this subfamily uses the longest affordable prefix. Storing the relevant labels attains the respective counts on those families. At $g=76$ the three worst-case caps are **15,914**, **7,957** and **15,545** bits.

## A closer baseline interval for the full fiber

Let $E_7,E_8$ denote losses with every tile set to the corresponding rule, and let $G=E_8-E_7$ be the sum of the decoded tile gains. In the whole scale envelope every /8 weight scale is an exactly shifted BF16 significand of magnitude at least $2^{-12}$, hence a multiple of $2^{-19}$. The all-zero row uses scale one. Therefore $Q_8\in2^{-41}\mathbb Z$, and

$$
E_8-\sum Q_8^2=\sum(Y^2-2YQ_8)\in2^{-80}\mathbb Z .
$$

With the banks public, $E_7$ has known residue $\sum Q_8^2-G$ modulo $2^{-80}$ after the tile gains have been read. A closed interval of span $w$ now needs at most $1+\lfloor w2^{80}\rfloor$ possible baseline indices. This gives 15,936 bits using the published fixed-bank intervals and 17,659 using the published uniform public intervals. Without a public bank $E_8$ itself lies on $2^{-82}\mathbb Z$, so $E_7$ has known residue $-G$ modulo $2^{-82}$. The same calculation gives 18,959 bits for the uniform standalone packet.

For the fixed bank, choose a public coefficient $c$ per task. Interval-bound

$$
E_7+cG=\sum\big[Y-(1-c)Q_7-cQ_8\big]^2+c(1-c)\sum(Q_7-Q_8)^2.
$$

Use the original cell extrema for each $Y$. The last term is known. Translate the resulting interval by $-cG$ before indexing the allowed residue for $E_7$. Among the 65 tested values $j/64$, the choices $25/64$ and $39/64$ give baseline capacities $60{,}940{,}541{,}493{,}670{,}821{,}391{,}624{,}640{,}395{,}829$ and $60{,}940{,}541{,}493{,}670{,}798{,}743{,}099{,}047{,}400{,}197$. Multiplying by the two original gain-vector capacities gives **15,929 bits** for all mask losses on the entire fixed fiber. Searching the coefficients and packing use public integer arithmetic in addition to the original table setup. The independently decoded examples include source values at the endpoints of public cells.
