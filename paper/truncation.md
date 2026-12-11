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
For $a>1$ and $x>0$, integrate the unnormalized gamma tail by
parts. Keeping terms through index $d=\min(3,\lfloor a\rfloor-1)$ gives

$$
\begin{split}
P_4(a,x)&=\sum_{j=0}^{d} x^{-j}\prod_{\ell=1}^j(a-\ell),\\
\Gamma(a,x)&=e^{-x}x^{a-1}P_4(a,x)
 +\left(\prod_{\ell=1}^{d+1}(a-\ell)\right)\Gamma(a-d-1,x).
\end{split}
$$

The empty product is one. The coefficient of the residual integral is
nonnegative, including at noninteger shapes, because $a\ge d+1$ and
$\Gamma(b,x)=\int_x^\infty e^{-t}t^{b-1}\,dt>0$ for finite $b$ and $x>0$.
Then the normalized gamma recurrence yields

$$
\frac{S_{a+1}(x)}{S_a(x)}
 =1+\frac{e^{-x}x^a}{\Gamma(a+1)S_a(x)}
 \le 1+\frac{x}{aP_4(a,x)}.
$$

At fixed $x$, every included term grows with $a$ and new terms enter
with a positive sign. The bound on the gamma ratio therefore decreases
with $a$. Setting $a=r+n>1$ and combining it with the mixture coefficient
bound gives a uniform bound for $k\ge n$, where $T_k=a_k S_{r+k}(x)$.

$$
\frac{T_{k+1}}{T_k}\le \rho_n(x)
 =p_*\max\!\left(1,\frac{A+n}{n+1}\right)
       \left(1+\frac{x}{(r+n)P_4(r+n,x)}\right).
$$

If $\rho_n<1$, the envelope is $R_n\le T_n/(1-\rho_n)$. The ratio rule
takes the smaller of this envelope and the mass bound, and uses the mass
bound alone when $\rho_n\ge1$. Its bound can evaluate the first omitted
gamma survival as well as its coefficient. The first-order alternative
uses only the leading term of $P_4$. [Incomplete-gamma recurrence](https://dlmf.nist.gov/8.8.E6),
[Integration-by-parts expansion](https://dlmf.nist.gov/8.11.E2)

## Two continuous comparisons

The [exact rational checker](../validation/prove_range.py) compares the
joint, mass and four-term ratio rules at the same relative target
$10^{-8}$ across $q\in[5990,6010]$. The checker combines finite Erlang
survival polynomials, a rational coefficient recurrence and Taylor
enclosures of positive exponentials. It verifies inequalities before
rounding the margins for display. [Proof table](../validation/range_proof.csv)

With $w=(1,2,4)$ and $\nu=(2,2,2)$, the joint rule can pass by $n=2651$.
A single feasible tilt $v=133283/100000,\ u=177/200$ suffices.
The fixed-tilt bound and $L_n$ each decrease with $q$, so the upper
bound at the left endpoint divided by the partial sum at the right
endpoint bounds the relative error across the interval. For $k\le n$,
the omitted mass is at least $a_n$ and $L_k(q)\le L_n(5990)$.
This gives a lower bound on the mass rule's relative bound. In addition,
$\rho_k(q)\ge \rho_n(5990)>1$, so the ratio rule falls back to mass.

With $w=(1.5,2,3)$ and $\nu=(20,60,140)$, the sharper ratio rule can
pass by $n=1168$ across the interval. The earlier first-order comparison
for these weights gave an advantage to joint stopping. At integer shape
the gamma survival equals $e^{-x}H_a(x)$, where
$H_a(x)=\sum_{j=0}^{a-1}x^j/j!$. If $b<a$, then $H_a/H_b$ increases with
$x$. Each term of $(H_a-H_b)/H_b$ is a monomial with degree higher than
that of $H_b$, divided by $H_b$. Thus $T_n/L_n$ increases with $x$.
The envelope's factor $\rho_n(x)$ also increases with $x$, since the
polynomial $P_4(r+n,x)$ decreases with $x$. It suffices to check the right
endpoint of the interval.

At the midpoint of the second example, even the optimized joint bound
fails at this cap. To check this, bracket the unique count optimizer
$v^*$ by rational values $v_0<v^*<v_1$ using the count mean.
The count factor is bounded below by $G(v_0)/v_1^n$.
Multiply it by the minimum of the gamma part at $u=(r+n)/x$ to
lower-bound the joint bound. The mass fallback also fails there, as the
omitted mass contains $a_n$. The result describes stopping work.
The benchmarks time each rule's complete call, including its bound evaluation.
[Paired benchmark](../validation/paired_work.csv)

### A tighter ratio on the log-concave domain

When each active negative-binomial shape is at least one, its adjacent
coefficient ratio $p_i(r_i+k)/(k+1)$ is nonincreasing in $k$. Independent
convolution preserves log-concavity, so the ratios $a_{k+1}/a_k$
are also nonincreasing. For every real $a>0$ and $x>0$, write

$$
I_a(x)=\int_0^\infty e^{-t}(1+t/x)^{a-1}\,dt,\qquad
S_a(x)=\frac{e^{-x}x^{a-1}}{\Gamma(a)} I_a(x).
$$

The gamma recurrence gives
$S_{a+1}(x)/S_a(x)=1+x/\{a I_a(x)\}$. At fixed $x$,
the integrand increases with $a$, so $a I_a(x)$ increases and the
survival ratio decreases along any sequence $a=r+k$ with $r>0$.
It follows that the product terms $T_k=a_k S_{r+k}$ are log-concave
in $k$ whenever the active count shapes are at least one.
[Incomplete-gamma recurrence](https://dlmf.nist.gov/8.8.E6),
[Convolution theorem](https://doi.org/10.1016/0095-8956%2874%2990071-9)

The tight ratio rule uses $T_{n+1}/T_n$ as an additional candidate for
the geometric envelope. This branch requires active count shapes at
least one after pooling equal weights. It accepts positive real
degrees of freedom and reserves the four-term and mass bounds when
consecutive component shapes cannot be resolved as unit increments.
It evaluates the candidate from differences of the coefficient
and survival logs, with padding to reduce sensitivity to cancellation
when the ratio is nearly one. The geometric denominator is evaluated
as $\log(1-\exp(\log\rho_n))$ using stable log-domain operations.
The four-term and mass bounds remain available for every call.
The padding addresses the log subtraction in binary64. The component
survival and coefficient calculations remain subject to roundoff.
The tight rule can evaluate up to two terms beyond the partial sum at
each checkpoint.

The continuous joint comparison is against the mass and four-term rules.
For the same spectrum, $w=(1,2,4)$ and $\nu=(2,2,2)$, the adjacent
envelope meets $10^{-8}$ at $q=6000$ with a cap of 2,550 included terms,
and at $q=6010$ with a cap of 2,540. The exact rational check also
lower-bounds the optimized joint and mass bounds at those caps and
checks that the four-term ratio falls back to mass. Both examples
show where the new tight ratio rule certifies within a budget that
the joint rule exhausts. [Proof table](../validation/range_proof.csv)

At $q=6000$, changing the degrees of freedom to $(2.01,2,2)$ or
$(2.1,2,2)$ preserves the tight rule's ability to meet $10^{-8}$
within 2,550 terms. An independent regression reference conditions on
the first Gamma variable and integrates the survival of the remaining
two exponentials. Exponential tilting evaluates each finite Gamma
integral using a Gamma distribution function.
[Fractional-shape regression](../tests/test-ratio-tight.R)

## Interpretation and scope

The analytical interval is $[L_n,\min(1,L_n+B_n)]$. For $L_n>0$,
both $(P(Q>q)-L_n)/L_n$ and $(P(Q>q)-L_n)/P(Q>q)$ are bounded by
$B_n/L_n$. A reported log interval is the floating-point evaluation of
these endpoints. Convergence concerns truncation. Gamma survival,
coefficient arithmetic and the optimizer can introduce rounding errors.
Equal weights and support cases omit no series terms. Positive finite
thresholds are evaluated when their normalized value $x=q/(2b)$ is in
the normal double range and below $2^{26}$. This guard avoids coarse
absolute spacing at high normalized thresholds and subnormal loss at
the lower end. Outside that range, the initial probability interval is
$[0,1]$. The status stays `numeric_limit` if the split fallback cannot
tighten that interval. A failure to represent a component half-degree, weight
ratio or shape sum is also reported as a numerical limit.

The normalization cutoff also limits one specific error. With weights
and shapes held fixed, let $x$ and $\hat x$ be the exact and rounded
normalized thresholds. For a gamma component of shape $a$, the hazard
is the reciprocal of
$\int_0^\infty e^{-t}(1+t/x)^{a-1}\,dt$. For $a\ge1$ this reciprocal
is at most one. For $a<1$, using $\log(1+t/x)\le t/x$ gives an upper
bound of $1+(1-a)/x$. The mixture hazard is a survival-weighted mean of
the component hazards and every shape is at least $r$. Integration
therefore bounds the change in log survival due to threshold
normalization alone by

$$
|\hat x-x| + \max(0,1-r)\,|\log(\hat x/x)|.
$$

Below the upper cutoff, the normalization's absolute rounding is less
than $2^{-27}$ with binary64 round-to-nearest. This calculation holds
the mixture law fixed. Coefficients, summed shapes and numerical gamma
survival evaluations have independent rounding errors. Wide weight spectra
can make the common scale too small for a practical expansion.

## Tails near one and spread weights

For $S_r(x)>1/2$ the partial sums of the upper-tail series approach a
number near one, and their rounding is absolute. The lower tail has the
same mixture form,

$$
P(Q\le q)=\sum_{k\ge 0}c_k\,F_{r+k}(x),
$$

with $F_a$ the gamma distribution function. Since $F_a(x)$ decreases in
$a$, the omitted part after $n$ terms is at most $M_nF_{r+n}(x)$. When
$F_r(x)<1/2$ the implementation sums both series and reports the
intersection of the two intervals for the log upper tail. The lower-tail
interval is $[\log(1-C_n-M_nF_{r+n}(x)),\,\log(1-C_n)]$ with $C_n$ the
partial sum. Its relative rounding is multiplied by the odds
$C/(1-C)$ in the log upper tail, which is small exactly where the
upper-tail series is poorly conditioned. An upper-tail endpoint replaces
a lower-tail endpoint only if it improves on it by more than $16\epsilon$.

A smallest weight $b$ far below the others makes the normalized threshold
$q/(2b)$ and the mean of the mixing count large, and the series can stop
at the term limit or leave the supported range. Write $Q=bX+R$ with $X$
the chi-square variable of the smallest weight and $R$ the remainder.
Since $bX\ge 0$, and since $Q>q$ requires $R>q-t$ or $bX>t$,

$$
P(R>q)\;\le\;P(Q>q)\;\le\;P(R>q-t)+P(bX>t),\qquad 0<t<q .
$$

Both sides need only the series for $R$. The implementation applies this
when $b$ is at most one sixteenth of the next weight and the series
left the row open. It takes $t$ so that $P(bX>t)$ is near
$\text{rel_tol}$ or its square root times the lower bound, keeps the
smaller upper bound, and intersects with the series interval. The width
is roughly $t$ times the hazard of $R$ at $q$, so the tolerance is met
only when $b$ is very small. The status `split` marks these rows, and
`tolerance_met` reports the final width. For $q=1000$ and weights
$(1,100,10000)$ with two degrees of freedom each, the series reaches
5000 terms with probability bounds $[0.348,1]$ and the split bounds
give $[0.9608,0.9618]$. The closed form is $0.96087$.

## Precision reserve and decisions

A positive truncated remainder can be smaller than the spacing of the
computed log tail. If the computed upper endpoint coincides with a
negative lower endpoint despite a positive remainder bound, QuadTail
widens that upper endpoint in floating arithmetic. The flag
`tolerance_met` continues to describe omitted terms.

The separate guarded endpoints use an additive reserve in natural-log
units. For binary64 epsilon $\epsilon$, the reserve is

$$
g=\epsilon\,\{\hat x + \max(0,1-r)\}
   +8\epsilon\max(1,|\hat\ell_{\rm lo}|,|\hat\ell_{\rm hi}|).
$$

The first term covers the fixed-law threshold perturbation described
above. The second reserves several local floating-point spacings.
For a series with $n$ included coefficients $c_0,\dots,c_{n-1}$ the
reserve has a third term,

$$
g_{\rm sum}=\max\Bigl\{4\,\delta_n,\;
   \epsilon\Bigl(4(n+8)+\bigl(\textstyle\sum_{k<n}(\log c_k)^2\bigr)^{1/2}\Bigr)\Bigr\}.
$$

Here $\delta_n$ is the measured defect of the coefficient total. In exact
arithmetic $\log\sum_{k<n}c_k$ lies between $\log(1-M_n)$ and zero,
with $M_n$ the bound on the omitted mass, and $\delta_n$ is the distance
of the computed value from that range. It is observable once $M_n$ is
below the rounding it is meant to show. The second argument is a
random-walk scale for rounding in the recurrence, whose steps have
absolute error near $\epsilon|\log c_k|$.
`precision_limited` marks a reserve at least $\log(1+\text{rel_tol})$.
The general weighted-mixture reserve is diagnostic. Error from summing
shapes, evaluating gamma tails, accumulating coefficients and
optimizing a tilt need not be contained by it.

There is a certified special case. With one weight and two degrees of
freedom, the log upper tail is exactly $-x$, so the implementation uses
$-\hat x$ directly. Scaling the weight by two is exact when it is
representable. If that would overflow, the implementation divides by the
weight and halves the normal result. Thus for accepted normal
$\hat x$, round-to-nearest gives
$|\hat x-x|\le\epsilon\hat x$. The spacing reserve exceeds the rounding
loss from the arithmetic that constructs the guarded endpoints. Taking
the minimum of the upper log endpoint and zero preserves inclusion.
In this case and at exact support the result marks `roundoff_certified`.
[Exponential special value](https://dlmf.nist.gov/8.4.E5)

The installed R predicate uses only guarded intervals explicitly
certified by the support or exponential calculation. For a supplied
`log_alpha` it compares directly to that binary64 log cutoff. For
a binary64 probability $\alpha=m2^e$, the predicate decodes the
mantissa and exponent directly from the bytes and normalizes
$1\le m<2$. To enclose $\log m$ and $\log 2$, it uses the first
20 terms of $2\sum_{j\ge0} t^{2j+1}/(2j+1)$ with $t=(m-1)/(m+1)$.
The omitted tail is at most $2(1/3)^{41}/(41(1-1/9))$.
The numerator of $t$ is exact by Sterbenz's lemma. In the normal
range the arithmetic error of each positive term is bounded by fewer
than 200 unit roundoffs, including the errors in $t$, its powers and
the denominator. The positive sum adds at most 20 more unit roundoffs.
Underflowed powers contribute less than 40 minimum normal doubles.
Both logarithmic sums are below one. Combining them as
$\log m + e\log 2$, a reserve of
$512\epsilon(1+|e|)$ also covers their final scaling, addition and
endpoint rounding. The decision abstains when the certified tail
and cutoff intervals overlap. [Precision audit](../validation/precision_audit.csv)

## Independent mixture verification

The optional [Arb verifier](../validation/certify_tail.py) reads the
exact binary64 inputs as rationals, evaluates the positive recurrence
and normalized incomplete gamma functions with ball arithmetic, and
bounds the omitted terms. It takes the smaller upper bound from the
omitted coefficient mass and finitely many feasible forward tilts.
For the latter, the rational witnesses have
$1<v<1/p_*$ and
$u=\min(1,\max(1/v,(r+n)/x))$, so feasibility is independent of
numerical optimization. The lower endpoint also uses the largest
individual component survival bound. Closed forms are used for
two exponentials, and gamma survival directly for equal scales.
The probability or log cutoff comparison takes place before
serialization. The returned logarithmic endpoints are converted
outward and checked against their Arb bounds. An unresolved interval
produces an undecided result. [Arb arithmetic](https://python-flint.readthedocs.io/en/latest/arb.html),
[Verified cases](../validation/tail_certificates.csv)

For comparison, earlier gamma-mixture truncation analysis controls omitted
coefficient mass uniformly in the threshold. The pointwise joint rule also
uses the threshold in the event being bounded. [Ruben's mixture](https://doi.org/10.1214/aoms/1177704580),
[Prior omitted-mass analysis](https://arxiv.org/html/2611.08689v1#S3.SS3),
[Generalized chi-square methods](https://arxiv.org/abs/2404.05062)

## SKAT export calculation

Let `W` be the dosages with Beta(1, 25) weights, `r` the null model
residuals and `P` the projection that removes the null model covariates.
The CSV export computes `Q = ||W' r||^2 / (2 s^2)` and takes the retained
eigenvalues of `W' P W / 2` as the null weights. It estimates `s^2` by
dividing the residual sum of squares by the residual degrees of freedom,
in squared trait units. The export writes Q to both `Q` and `statistic`.
[SKAT statistic](https://github.com/cran/SKAT/blob/master/R/SKAT_Linear.R),
[SKAT weight filter](https://github.com/cran/SKAT/blob/master/R/Function.R)
