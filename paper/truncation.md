# A threshold-dependent truncation bound for positive weighted chi-square tails

ByronLi0207 · quadTail

## Positive mixture

Let $Q=\sum_i w_i X_i$ with $w_i>0$ and independent
$X_i\sim\chi^2_{\nu_i}$, $\nu_i>0$. Pool equal weights by adding their
degrees of freedom. Set $b=\min_i w_i$, $\theta=2b$, $r_i=\nu_i/2$,
$r=\sum_i r_i$ and $p_i=1-b/w_i$. Write $p_*=\max_i p_i$.
The count $N$ is a sum of independent negative binomial counts with shapes
$r_i$ and failure probabilities $p_i$. Its probability generating function
and domain on the positive axis are

$$
G(v)=\sum_{k\ge0} a_kv^k
    =\prod_i\left(\frac{1-p_i}{1-p_iv}\right)^{r_i},
\qquad 0\le v<1/p_*,
$$

with $1/p_*=\infty$ when $p_*=0$. The mixture $Q\mid N=k\sim
\mathrm{Gamma}(r+k,\theta)$ gives the original distribution because its
marginal moment generating function is

$$
(1-\theta t)^{-r}G((1-\theta t)^{-1})
  =\prod_i(1-2w_it)^{-r_i},\qquad t < (2\max_i w_i)^{-1}.
$$

This representation is the positive-scale case of the Ruben mixture.
Logarithmic differentiation of $G$ gives
$G'(v)/G(v)=\sum_{j\ge1} b_jv^{j-1}$, where $b_j=\sum_i r_ip_i^j$.
Equating coefficients yields

$$
a_0=\prod_i(1-p_i)^{r_i},
\qquad
a_k=\frac{1}{k}\sum_{j=1}^{k}b_j a_{k-j}.
$$

The implementation evaluates this positive recurrence with log-sum-exp.
When one distinct $p_i>0$ remains, it uses the negative binomial ratio
$a_k/a_{k-1}=p_i(r_i+k-1)/k$. When $p_*=0$, only the $k=0$ term
survives. The general recurrence costs $O(n^2+dn)$ for $n$ coefficients
and $d$ distinct scales, with $O(n+d)$ coefficient storage. A single
active scale takes linear work for the coefficient sequence.

## Joint bound and optimizer

Let $x=q/\theta$, $S_a(x)=P(\mathrm{Gamma}(a,1)>x)$ and
$L_n=\sum_{k=0}^{n-1}a_kS_{r+k}(x)$. Then $P(Q>q)=L_n+R_n$ with
$R_n=P(N\ge n,Q>q)$. For $t\ge0,\ z\ge1,\ u=1-\theta t>0$ and
$v=z/u<1/p_*$, conditioning on $N$ gives

$$
\mathbb E[z^N e^{tQ}]=u^{-r}G(v),\qquad
R_n\le \exp[-x(1-u)]z^{-n}u^{-r}G(v)=B_n(u,v).
$$

The inequality follows by comparing $z^Ne^{tQ}$ with $z^ne^{tq}$
on the omitted event. Since $z=uv$, the feasible domain becomes
$1\le v<1/p_*$ and $1/v\le u\le1$. The log objective is

$$
\log B_n(u,v)=h_n(v) + j_n(u),\quad
h_n(v)=\log G(v)-n\log v,\quad
j_n(u)=-x(1-u)-(r+n)\log u.
$$

The unconstrained minimum of $j_n$ on $0<u\le1$ is
$u_0=\min(1,(r+n)/x)$. The minimum of $h_n$ is attained at $v=1$
when $\mu(1)\ge n$, otherwise at $\mu(v)=n$, where

$$
\mu(v)=\frac{vG'(v)}{G(v)}=\sum_i\frac{r_ip_iv}{1-p_iv}.
$$

If this count minimizer is at least $1/u_0$, the separate optima are
feasible and minimize the joint objective. Otherwise the constrained
minimum is on $u=1/v$. To see this, for each $v$ the optimal $u$ is
$\max(u_0,1/v)$. On $v\ge1/u_0$, $h_n$ is increasing. On the
remaining region, the objective on $u=1/v$ is
$\log G(v)+r\log v-x(1-1/v)$. Its derivative with respect to $\log v$
is $\mu(v)+r-x/v$, which increases in $v$. At the junction it equals
$\mu(1/u_0)-n$ when the junction is feasible. The root, or the boundary
$v=1$ when the derivative is already nonnegative, gives the minimum.

The implementation uses bounded root solves in $\log v$. A feasible
value gives a valid analytical bound even if the root solve fails.
In that case a zero tilt can be used. The joint rule always takes the
smaller computed value of the joint bound and the mass bound. A finite
iteration cap returns the last interval and a status.

## Alternative stopping rules

The **mass rule** uses $B_n=P(N\ge n)$ for a single active scale through
the beta-function identity for the negative binomial tail. In the general
case it bounds that mass by $\inf_{1\le v<1/p_*}\exp h_n(v)$.
For $x>r+n$, any count tilt $v>1$ admits
$1/v\le u<1$ sufficiently close to 1 with $j_n(u)<0$.
Thus the joint rule can strictly improve the count Chernoff bound when
the count-only minimizer satisfies $v>1$.

The **ratio rule** uses a geometric remainder when it can establish
a uniform ratio below one. Let $A=\sum_{i:p_i>0}r_i$. By expanding the
product defining $G$ into multi-indices $\boldsymbol m$, with coefficient
$c_{\boldsymbol m}$ at total count $k$, we get

$$
(k+1)a_{k+1} =
\sum_{|\boldsymbol m|=k}c_{\boldsymbol m}
     \sum_{i:p_i>0}(r_i+m_i)p_i
\le p_*(A+k)a_k .
$$

Indeed, $(m_i+1)c_{\boldsymbol m+\boldsymbol e_i}=
(r_i+m_i)p_ic_{\boldsymbol m}$, and summing the left side counts a
coefficient of total degree $k+1$ with total factor $k+1$.
For $a\ge1$, the defining gamma integral implies
$S_a(x)\ge x^{a-1}e^{-x}/\Gamma(a)$. The gamma recurrence then gives
$S_{a+1}(x)/S_a(x)\le1+x/a$. Since $r+n>1$ for $n\ge1$, for all
$k\ge n$ the consecutive survival terms $T_k=a_k S_{r+k}(x)$ satisfy

$$
\frac{T_{k+1}}{T_k}\le
\rho_n=p_*\max\!\left(1,\frac{A+n}{n+1}\right)
       \left(1+\frac{x}{r+n}\right).
$$

If $\rho_n<1$, $R_n\le T_n/(1-\rho_n)$. The ratio rule uses the smaller
of this bound and the mass bound. When $\rho_n\ge1$ it uses the mass bound.
Its extra evaluation of $T_n$ is work even though that term is not
included in $L_n$.

## A continuous comparison

For $w=(1.5,2,3)$, $\nu=(20,60,140)$, every $q\in[5990,6010]$ can meet
the $10^{-8}$ truncation target by $n=1286$ using the joint bound.
At this term count a single feasible tilt $v=19/10,\ u=7/10$ proves the
claim across the interval. Let $q_0,q_1$ be the two endpoints.
For fixed $u,v$, the bound decreases with $q$, as does $L_n(q)$. Thus
$B_n(u,v;q_0)/L_n(q_1)$ is an upper bound for the joint rule's relative
bound throughout the interval. For any checkpoint $k\le n$, the omitted
mass is at least $a_n$ while $L_k(q)\le L_n(q_0)$, so
$a_n/L_n(q_0)$ lower-bounds the relative mass bound. Finally,
$\rho_k(q)\ge\rho_n(q_0)>1$ over the same domain, so the ratio rule must
fall back to mass.

The [proof script](../validation/prove_range.py) checks these comparisons
with exact rational arithmetic. It uses the finite integer-shape gamma
survival polynomial, a rational coefficient recurrence and rational Taylor
enclosures of the exponential factors. [The table](../validation/range_proof.csv)
reports the margins. This is a term-count comparison. The scalar and batched
benchmarks measure elapsed time separately, including the cost of choosing a
bound. For the near-equal two-exponential example, the ratio rule can use
fewer terms than joint stopping.

## Interpretation and scope

The analytical interval is $[L_n,\min(1,L_n+B_n)]$. For $L_n>0$,
both $(P(Q>q)-L_n)/L_n$ and $(P(Q>q)-L_n)/P(Q>q)$ are bounded by
$B_n/L_n$. A reported log interval is the floating-point evaluation of
these endpoints. Convergence concerns truncation. Gamma survival,
coefficient arithmetic and the optimizer can introduce rounding errors.
Equal weights and support cases omit no series terms. Wide weight spectra
can make the common scale too small for a practical expansion.

For comparison, earlier gamma-mixture truncation analysis controls omitted
coefficient mass uniformly in the threshold. The pointwise joint rule also
uses the threshold in the event being bounded. [Ruben's mixture](https://doi.org/10.1214/aoms/1177704580)
· [Prior omitted-mass analysis](https://arxiv.org/html/2611.08689v1#S3.SS3)
· [Generalized chi-square methods](https://arxiv.org/abs/2404.05062)
