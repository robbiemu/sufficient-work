# Recovering every mask loss when prices tie

On the fixed 76-tile bank, any oracle returning one optimal shared mask and its exact first loss at every rational second-loss ceiling determines both losses of every mask. The oracle may choose a different tied optimum at each call. This is a statement about exact query answers over the full public fiber. [Public ranges](capacity.py) · [Oracle checks](ties.py)

Let $a_i$ be the decrease in first loss on switching tile $i$ from /8 to /7, and let $p_i$ be the increase in second loss. The public cell extrema give $a_i>80{,}192{,}465$ and $p_i>80{,}192{,}465$. Within a source, the common part of the first gain cancels in a difference between tiles, giving $\max_i a_i-\min_i a_i<1{,}277{,}318$. Compare any $j$ switches with any $j-1$ switches. Removing their intersection leaves $h+1$ on one side and $h$ on the other, with $h\le\min(j-1,76-j)\le37$. The extra gain is at least $\min_i a_i-h(\max_i a_i-\min_i a_i)>0$. Every optimum therefore has the largest affordable count.

Write $\beta_j$ for the least ceiling at which the returned count reaches $j$, and $f_j$ for the first loss there. Infeasibility supplies the lower boundary for $j=0$. Count monotonicity lets the reader locate each $\beta_j$ by binary search. Each ceiling needed is an integer in $2^{-88}$ loss units. Source and decoded weights have magnitude below 2 and activations below 16. Each residual has magnitude below $2\cdot896\cdot2\cdot16<2^{16}$. There are fewer than $2^{18}$ squared residuals. Thus 138 binary decisions per count suffice, followed by a read at the threshold.

Order the tiles by increasing $p_i$ and, within each equal price, decreasing $a_i$. At $\beta_j$ any affordable $j$-tile set must attain the sum of the $j$ smallest prices. All cheaper tiles are forced. Within the last price group the best first loss takes the largest remaining first gains. Consequently the $j$th pair in the order is

$$
(\beta_j-\beta_{j-1},\ f_{j-1}-f_j).
$$

At the end of a run of identical pairs, every tile in that run is selected and every later tile is excluded. The mask there is unique. Subtract the preceding run's final mask to identify all labels with this pair. The baseline pair is $(f_0,\beta_0)$. Subtracting the recovered first gains and adding the recovered second prices gives the two losses of any switched set. This argument works for every sequence of legal tie choices. Thus the number of mutually distinguishable tables is the same for both interfaces. Its exact integer value remains open.

For three identical $(p_i,a_i)=(1,5)$, the witness after one switch can be $\{1\}$ and after two switches $\{2,3\}$. Using the final mask of the run assigns the common pair to all three tiles. Strict count preference matters. With prices $(3,1,2)$ and first gains $(2,1,1)$, a ceiling three above the empty-set baseline makes $\{1\}$ and $\{2,3\}$ equally good. The minimum first gain then equals its spread. Three tiles are the first size allowing such a count tie with positive gains and prices. [Exhaustive small cases](ties.py)
