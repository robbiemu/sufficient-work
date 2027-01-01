# One independent linear address bit still need not suffice

Take the [subspace example](subspace.md) in ordinary Walsh order at $n=16^k\ge4096$, $r=\sqrt n$. Thus the measured labels in each of the first $r/2$ eight-label blocks are $0,4$ for $R$ and $1,5$ for $T$ in the low bits. Let $A$ be those full blocks together, a frequency subspace. Use the same $D(x)=(-1)^{x_0x_1+x_2}$ as in [the row trials](trials.md).

Start at the unused row $f_2$ or its modulation $Df_2$. The nonzero responses of $FDf_2$ occupy exactly the four labels 4 through 7 with magnitudes $n/2$ by the two-bit bilinear sum. The first word fails at label $h=5$ and the second at $h=4$. Write $(-1)^b=f_2 f_h$ pointwise. Multiply the starting word by $(-1)^{bc}$ for **any affine binary function** $c$ of the physical column bits.

If the linear frequency of $c$ lies in $A$, both the new word and its modulation remain supported in $A$ in Walsh coordinates. The [four-role bound](spread.md) gives $E\ge n/4$.

Otherwise write
$$
         (-1)^{bc}=(1+f_2 f_h)/2+(-1)^c(1-f_2 f_h)/2 .
$$
The second term times the trial or its modulation stays outside $A$. In the previously failing response the first term gives precisely the row-$h$ coefficient of $D(f_2+f_h)/2$. This has magnitude $n/4$ since $D$ is balanced. Therefore $E\ge n/16>2(1+10^{-5})r$. In particular no such move passes. Multiple updates using this same fixed $b$ also combine to a single affine $c$.

The [order-256 test](column-bit.md) is below this boundary. The argument leaves open rechoosing the observed bit after new products, or combining several different observed and external bits. An unrestricted external character outside $A$ by itself gives zero on the example.
