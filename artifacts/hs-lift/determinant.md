# Flat directions under the determinant sign law

Let $T$ be a fixed real $d\times d$ matrix with
$\|T\|\le 1-\gamma$ in operator norm, where $0<\gamma<1$.
Draw a diagonal sign matrix $D$ with
$$
       \Pr(D)=2^{-d}\det(I-DT),\qquad Z=(I-DT)^{-1}.
$$
For the [initial two-table call](whole.md) one can take
$T=(1-\gamma)KH^\top$. Here we use the determinant of the
whole matrix, so the signs can be dependent.

For every fixed real unit vector $u$,
$$
       \mathbb E Z=I,\qquad
       \operatorname{Var}(u^\top Zu)
            \le \frac{2\|u\|_\infty}{\gamma^3}.
$$
There is also a simultaneous entry bound. Suppose $1/\gamma$
is at most polylogarithmic in $d$ and $H$ is any fixed normalized
sign Hadamard. For every fixed $0<\eta<1/4$,
$$
       \max_{j,k}|(H^\top Z)_{jk}|\le d^{-1/4+\eta}
$$
except with probability smaller than every fixed inverse power
of $d$ for all sufficiently large orders.

## Removing one row sign

The determinant is positive by continuity from $T=0$ along
the segment to $T$, since the norm bound ensures invertibility.
Its uniform mean is one by multilinearity in the signed rows.
Write $A=Z-I$. We have
$$
    \|Z\|\le 1/\gamma,\qquad \|A\|=\|ZDT\|\le 1/\gamma,\qquad
    Z+Z^\top-I=Z(I-DTT^\top D)Z^\top\succeq0 .
$$
In particular $Z_{ii}\ge1/2$.

Write $Z^{(i)}$ for the inverse with $D_{ii}$ replaced by zero.
Its row $i$ is $e_i^\top$. For fixed other signs, the row
$\det(I-DT)e_i^\top A$ is affine in $D_{ii}$ by the adjugate
formula. It vanishes at zero. Thus under the stated law
$$
              \mathbb E[e_i^\top A\mid (D_{jj})_{j\ne i}]=0 .
$$
This gives $\mathbb E Z=I$. Moreover the columns of
$Z-Z^{(i)}$ are multiples of $Ze_i$, since multiplying by
$I-DT$ leaves a matrix supported on row $i$. Reading that row
of the difference gives
$$
            Z-Z^{(i)}=\frac{Ze_i\,e_i^\top A}{Z_{ii}}.             \tag{1}
$$

Set $X=u^\top A u$ and $X^{(i)}=u^\top(Z^{(i)}-I)u$.
Since $X^{(i)}$ is fixed given the other signs, (1) gives
$$
 \begin{aligned}
  \mathbb E X^2
    &=\sum_i u_i\,\mathbb E[(Au)_i(X-X^{(i)})]\\
    &=\sum_i u_i\,\mathbb E\!\left[(Au)_i^2
                       \frac{u^\top Ze_i}{Z_{ii}}\right]
      \le 2\|u\|_\infty/\gamma^3 .
 \end{aligned}
$$
The last step uses $|u^\top Ze_i|\le1/\gamma$ and
$\|Au\|^2\le1/\gamma^2$.

## Summing higher moments along a row

Now fix a column $u$ of $H$. Put
$$
 X_k=u^\top A e_k,\qquad X_k^{(i)}=u^\top(Z^{(i)}-I)e_k,\qquad
 q_i=u^\top Ze_i=X_i+u_i,\qquad
 M_p=\mathbb E\sum_k |X_k|^p .
$$
We have $M_2\le\gamma^{-2}$. For even $p\ge4$, centering one
row as before yields
$$
    \mathbb E X_k^p
       =\sum_i u_i\,\mathbb E\!\left[
             A_{ik}\big(X_k^{p-1}-(X_k^{(i)})^{p-1}\big)\right] .
$$
By (1), $|X_k-X_k^{(i)}|\le2|q_i A_{ik}|$. Use
$|z^{p-1}-(z-w)^{p-1}|\le C_p(|w||z|^{p-2}+|w|^{p-1})$,
where constants denoted $C_p$ may change with the bound.
Flatness of $u$ gives
$$
 M_p\le \frac{C_p}{\sqrt d}\,\mathbb E
  \sum_{i,k}\left(
     |q_i| A_{ik}^2 |X_k|^{p-2}
      + |q_i|^{p-1}|A_{ik}|^p
             \right).
$$
For the first term sum over $i$ first. Each column of $A$ has
squared norm at most $\gamma^{-2}$ and $|q_i|\le\gamma^{-1}$,
giving $\gamma^{-3}M_{p-2}$ before the prefactor. For the second
term sum over $k$ first. Each row satisfies
$\sum_k|A_{ik}|^p\le\gamma^{-p}$. Also
$$
      \mathbb E\sum_i |q_i|^{p-1}
         \le \gamma^{-1} C_p\left(M_{p-2}+d^{1-(p-2)/2}\right)
$$
by $q_i=X_i+u_i$. Consequently
$$
      M_p\le C_p\gamma^{-(p+1)}d^{-1/2}
                        \left(M_{p-2}+d^{2-p/2}\right).
$$
The summation over the whole row allows the same moment at
order $p-2$ to bound both contributions. Induction gives
$M_p\le C_p\gamma^{-O(p^2)}d^{-(p-2)/4}$ since
$2-p/2\le-(p-4)/4$ for $p\ge4$.

Apply Markov's inequality with threshold
$\frac12d^{-1/4+\eta}$ and sum over the $d$ choices of $u$.
The probability that any $|X_k|$ exceeds this threshold is at
most $C_p\gamma^{-O(p^2)} d^{3/2-p\eta}$. Taking $p$ arbitrarily
large but fixed proves the entry bound, since adding back
$u_k$ costs only $d^{-1/2}$.

## A boundary in the standard basis

For $T=tI$ with $t=1-\gamma$, the signs are independent with
$\Pr(D_{ii}=1)=(1-t)/2$. Each diagonal of $Z$ takes values
$1/(1-t)$ and $1/(1+t)$, of mean one. For flat $u$ this gives
$\operatorname{Var}(u^\top Zu)=t^2/(d(1-t^2))$. Every entry
of $H^\top Z$ is bounded by $1/(\gamma\sqrt d)$. Yet each
standard-basis diagonal of $Z+Z^\top-I$ reaches
$(1+t)/(1-t)$ with probability $\gamma/2$. Controlling the
flat directions alone therefore leaves the output peaks in a
general common-reply construction to be checked.
