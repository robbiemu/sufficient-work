# A compact certificate for omitted exponential mass

Consider a chronological sealed block of 128 original BF16 keys and one of the two native queries. The maximum original dot for that query is known exactly through the paid maximum procedure. Denote it by M. Let d_i be the original integer dot, u_i its paid sixteen-cell integer upper support, and e the exponent on the expanded dot grid. Put F=8192 and T=2^53. The scaled continuous weight in ticket units is f(Fd_i), where

$$ f(t)=T\exp\!\left((t-FM)2^e/\sqrt{128}\right). $$

The stored-index interface is identical to the frozen fine-cell reader. Let l_j,s_j be the block coordinate minimum and span, c_ij the sixteen-cell code, and m_j the stored signed residual mean. Define v_j=q_j s_j and p_i=F qᵀl+Σ_j [256(2c_ij+1)+m_j]v_j. The published uint16 radius R bounds the spectral norm of the normalized, mean-centred coordinate residual matrix D with `(Dv)_i = F d_i − p_i`. At any checkpoint let x_i=Fd_i−p_i and let Q=R²Σ_j v_j²−Σ_bought x_i². Then Q≥Σ_unknown x_i². A shared original K supplies both exact native dots. The 256-byte mean and 2-byte radius are constructed at seal time. The derivation, including per-entry rounding and zero-span coordinates, is in the frozen writer proof. [Writer proof](../aggregate-mass/proof.md)

## One outward baseline and a chord

Set z_i=F min(u_i,M). Let U_i be the paid integer upper at z_i. Let B_i be an integer upper at min(z_i,p_i) capped by U_i, G_i=U_i−B_i, and c_i=max(0,z_i−p_i). If c_i=0, set B_i=U_i. This row then contributes at most U_i for every feasible x_i. Otherwise set y_i=min(c_i,max(0,x_i))/c_i. Since Fd_i≤z_i and f is increasing, f(Fd_i)≤f(p_i+c_i y_i). The latter lies below the convex chord interpolating its endpoints. Interpolation has coefficients 1−y and y, both nonnegative, so replacing each endpoint by its upper integer ticket is valid even if their difference is not an upper bound on the true slope. Thus

$$ f(Fd_i)\le B_i+G_i y_i. $$

Let S_i=⌈2^64 G_i/c_i⌉, or zero on a saturated row. For any fixed nonnegative multiplier b_i, Cauchy–Schwarz gives

$$ \sum_i b_i f(Fd_i)\le \sum_i b_iB_i+2^{-64}\sqrt{Q\sum_i(b_iS_i)^2}. $$

All sums here are over unknown rows in this block. The issuer uses floor(weight)+1 capped at T as its directed upper ticket. It is at most the continuous ticket plus one, so adding Σ_i b_i and rounding the square-root term upward also bounds those integer upper tickets. Intersect with Σ_i b_i U_i. If Q=0 all unknown x_i=0. The stored B_i is computed with the same floor-plus-one ceiling convention (using a rigorous upper endpoint), so Σ_i b_i B_i alone suffices. The same is true when Σ_i b_i G_i=0. Each deleted row removes its slope square and its own cap, baseline and slack from the running sums.

## A row-specific quadratic and an additive energy price

For c_i>0 put t_i=c_i 2^e/√128≥0. For 0≤y≤1 the exponential power series gives

$$ e^{t_i y}\le 1+t_i y+(e^{t_i}-1-t_i)y^2, $$

because y^k≤y² for every integer k≥2. Multiplying by the exact f(p_i) and regrouping uses the three nonnegative interpolation coefficients 1−y², y² and y(1−y). We may upper-bound f(p_i), f(z_i) and t_i f(p_i) by B_i, U_i and ⌈t_i B_i⌉ respectively. If this last integer is at least G_i, the chord gives a valid linear bound instead. Consequently A_i=min(G_i,⌈t_i B_i⌉) satisfies

$$ f(Fd_i)\le B_i+A_i y_i+(G_i-A_i)y_i^2. $$

The upper B_i on an unsaturated row remains valid after clipping since U_i≥f(z_i)≥f(p_i). On a saturated row take y_i=A_i=G_i=0. Because Σ_i c_i² y_i²≤Σ_i x_i²≤Q, any λ≥0 gives

$$ \sum_i b_i f(Fd_i)\le \sum_i b_i B_i+\lambda Q+
 \sum_i\max_{0\le y\le1}\{b_i A_i y+[b_i(G_i-A_i)-\lambda c_i^2]y^2\}. $$

For λ=N/D with positive D, let a=b_i A_i, g=b_i G_i and V=N c_i²−D(g−a). When 2V≤Da the maximum occurs at y=1, with value g−N c_i²/D. This covers both convex polynomials and concave polynomials still increasing at one. Otherwise V>0 and the maximum occurs at y=Da/(2V), with value D a²/(4V). These expressions include zero linear coefficient and ties. The program rounds each row maximum upward independently and adds the ceiling-ticket slack Σ_i b_i. A deleted row subtracts exactly the same integer intercept that entered its block sum. Fixed prices are essential to that update.

For each block, head and multiplier, W=Σ_unknown b_i G_i and Q0 are fixed immediately after obtaining the paid maximum. Four rates λ=W/(2^j Q0), j∈{1,3,5,7}, are available when Q0>0. The minimum over their valid bounds, the chord and the cap sum remains valid. It uses only the sums for that block and the single row being deleted. The rate family is a registered computation choice. The proof needs no optimality of those four prices. The ordinary issuer uses b_i=1. The value-aware issuer obtains separate upper bounds for b_i=1 and for its paid outward norm b_i=s_i.

## Exact arithmetic and failure boundary

For n≥0, d>0, the least integer at least √(n/d) is zero when n=0, and 1+isqrt((n−1)//d) otherwise. This evaluates both the derivative ceiling and the common-slope square-root term, with all arguments formed as integers. An outward 160-fraction-bit upper on exp(−2^e/√128) initializes the compact positive-gap table. Each higher radix-256 factor is formed using upward integer multiplication at that precision. Multiplying digit factors upward and flooring that upper plus one, capped at T, encloses the true continuous and directed ticket. The 2,048 table entries each occupy 21 bytes, including the endpoint 2^160. The table is released after setup. No per-proxy exponential memoization is used.

The frozen reader checks compact native grids and widths. The new fused decoder explicitly verifies 15 Σ_j |v_j|<2^63, sufficient for all partial sums of sixteen-cell nonnegative codes. It decodes the exact original paid plane fields. Proxies must fit the signed ten-byte field. Budgets must fit 24 unsigned bytes. Aggregate field widths are sufficient for the maximum multiplier actually admitted and writes reject negative or out-of-range values. Integer arithmetic before encoding uses Python integers. A positive expanded gap of 2^64 or greater raises `Unsupported` before any certificate is returned. A finite BF16 fixture realizes a native gap of 2^55, native exponent −54 and expanded exponent −67. Its maximum and native caps exist, while the required expanded gap exceeds the fixed table. This is a supported-domain boundary of the implementation. [Executable edge cases](fixtures.py)

## Complete native decisions

The reader pays for the complete globally packed sixteen-cell index, the exact maximum procedure and all original tail rows. Original K probes follow decreasing maximum paid cap across the two heads with original ID ties. Each new K updates both still-active heads. The seed and all-bought gates are tested after every probe. At the first feasible checkpoint for a head, the issuer tests the actual seed and successive exact-score-sorted prefixes of the other bought rows, including ID tie breaks. It selects the first passing prefix without assuming monotonicity of the norm test. Known, unretained rows contribute their own original upper tickets. Only the union of the two issued V sets is loaded from original BF16 words. The ordinary gate is 39U≤A for omitted upper U and retained lower A. The value-aware gate uses the frozen original-weighted-RMS inequality and once-rounded rational FP32 mean, including its zero-residual fallback. The two targets have separate cold calls and separate V purchases. [Output and RMS proof](../local-envelope/proof.md)

The four-row fixture has x_i∈{−2,−1,0,1,2}, ticket 2^(2+x_i) and independent caps of 16. With unit multipliers and Q=1, enumeration attains 20, the quadratic certifies 30, the chord certifies 32, and the independent sum is 64. With Q=16, four maximal rows are feasible and all methods return 64. The fixtures also enumerate rational stationary-point cases and check both weighted and unweighted upper tickets through every deletion on four exact native patterns, including zero queries and zero spans. [Exact fixture results](fixtures.json)

SSA §5.7 previously bounds omitted exponential mass with a Bennett remainder, trace or full covariance, deterministic outlier peeling, and score bands. The quadratic remainder above is the same elementary exponential inequality with a row-specific endpoint. This development experiment studies its particular combination with paid fine-cell proxies, a purchased-row-depletable energy budget, fixed-price additive updates, and original-word output accounting. [Pinned SSA source, §5.7](https://github.com/jonsmirl/ssa/blob/0613e78d65db5b90ddba840d069fa66307faefed/paper/subquadratic_attention.md#57-certifying-omitted-mass-and-attention-output-error)
