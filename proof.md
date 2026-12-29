# How many relaxation rates maximize a pulsar glitch overshoot?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal contributions. A proposed problem and partial results for review.

## 1. The model and the open question

In a linear model of a neutron star, an observable component of inertia fraction $2/3$ exchanges angular momentum with rigid reservoirs of combined inertia fraction $1/3$. Take angular velocities relative to steady spin down. Write $x$ for the observed change, $w$ for a reservoir change, and $E$ for averaging over the reservoirs by their shares of the **reservoir** inertia. Normalize the maximum allowed initial excess lag to one. With constant relaxation rates $r$ the equations are
$$
 2\dot x=E[r(w-x)],\qquad \dot w=r(x-w),\qquad
 x(0)=0,\quad w(0)=\ell .
$$
Use any finite collection with positive weights, subject to
$$
 1\le r\le3,\quad 0\le\ell\le1,\quad E\ell=4/5,\quad
 Er=2,\quad E[(r-2)^2]=\sigma^2,\qquad 0<\sigma<1.
$$
The asymptotic observed change is $\alpha=4/15$. Define $M(\sigma)$ as the supremum of $x(t)-\alpha$ over all these data and $t\ge0$. Write $M_k$ for the same supremum with at most $k$ distinct rates. Combining equal rates by conditional averaging of $\ell$ leaves $x$ unchanged.

**Open problem.** Does $M(\sigma)=M_3(\sigma)$ for every $0<\sigma<1$?

**Results here.** A maximizing system exists and has finitely many rates even if arbitrary probability measures are allowed. At the maximum the larger initial lags go to the faster reservoirs. We prove
$$
 M(\sigma)\sim\frac{\sigma^3}{15\sqrt5},\qquad
 M_2(\sigma)\sim\frac{\sigma^3}{30\sqrt2}
 \qquad(\sigma\downarrow0).
$$
In fact every optimizer uses exactly three rates for sufficiently small $\sigma$. One is the slow endpoint $r=1$ and the other two approach 2. At the opposite end, $M_2=0<M_3$ exactly when $\sigma^2\ge19/40$.

The choice of inertia and rate window puts the rare slow response and ordinary small rate spread on the same scale at the peak. The next sections make this balance explicit. This is a dimensionless test case of the linear model, with no claim that these parameter values have been inferred for a particular star.

\newpage

## 2. Attainment and positive overshoot

Allow a probability measure $\mu$ on $[1,3]\times\{0,1\}$ by splitting each intermediate lag into the corresponding two populations. Conservation gives $2x+Ew=4/5$. In the inertia inner product with weights $2/3,d\mu/3$, the generator is bounded, self-adjoint and nonpositive. For
$$
 V=\big(2(x-\alpha)^2+E[(w-\alpha)^2]\big)/3
$$
we have $V'=-2E[r(w-x)^2]/3\le-2V$, since the mean minimizes squared distances. This proves uniform convergence of $x$ to $\alpha$. At any bounded time, $x(t)$ is weakly continuous in $\mu$, jointly with time. Indeed every coefficient in the exponential series depends on finitely many continuous moments, and the generators are uniformly bounded in the supremum norm. The feasible measure set is weakly compact by compactness of the underlying space and continuity of the constraints. Any positive supremum is thus attained at a finite positive time.

### A positive construction for every variance

For $0<\sigma\le1/2$ use
$$
 (r,\ell)=(2-2\sigma,0),\ (2+\sigma/2,1)
$$
with weights $1/5,4/5$. For $1/2<\sigma<1$, take rates $1,2+j,3$ with
$$
 j=(2-5\sigma^2)/3,\qquad
 p_1=1/5,\quad p_3=\frac{\sigma^2-j}{2(1-j)},\quad p_2=1-p_1-p_3 .
$$
Only the slowest has lag zero. The displayed weights are positive, $-1<j<1$, and substitution gives the required moments.

For either construction transform the equations in time, with variable $s$. Then
$$
 \widehat x(s)=\frac{E[\ell r/(s+r)]}{s(2+E[r/(s+r)])}.
$$
There is a simple root of the parenthesis between each consecutive pair of negative rates and another to their left, by strict decrease and the pole limits. These exhaust its roots. At the root nearest zero, say $-\lambda$, the numerator is strictly positive since the lowest rate is uncharged. The derivative of the full denominator is positive there. Thus the slowest exponential in $x-\alpha$ has positive coefficient and $M_3>0$.

### The rate variance alone does not prescribe the peak

At fixed moments the denominator of the transform still depends on the entire distribution. Maximizing a linear integral with three prescribed moments therefore does not immediately give a three-rate reduction. We next derive exact tests for two rates and for the placement of the initial lags.

\newpage

## 3. Two rates and optimal allocation

### Exact threshold for any two-rate overshoot

Write $v=\sigma^2$. For two distinct rates, the equations for mean and variance require
$$
 r_1=2-u,\quad r_2=2+v/u,\quad p=\Pr(r=r_1)=v/(u^2+v),\qquad v\le u\le1 .
$$
Let $\lambda$ be the unique root in $(r_1,r_2)$ of
$$
 D(z)=2+\frac{pr_1}{r_1-z}+\frac{(1-p)r_2}{r_2-z}.
$$
By the transform in Section 2 an overshoot is possible precisely when the numerator at $-\lambda$ can be positive. In fact the two exponential coefficients sum to $-\alpha$, so a nonpositive slow coefficient precludes any overshoot.

For fixed rates the numerator there is largest at the lowest possible lag on $r_1$. When $p\le1/5$ take this lag zero. Otherwise take $\ell_1=1-1/(5p)$ and $\ell_2=1$. Then the numerator is $-2+r_1/(5(\lambda-r_1))$, positive exactly when $\lambda<11r_1/10$. If $11r_1/10<r_2$, strict increase of $D$ on the gap allows the test
$$
 D(11r_1/10)=\frac{2(11u^2+8u-40v)}{10v+11u^2-2u}.
$$
For $v\ge19/40$ we have $p>1/5$, $11r_1/10<r_2$ and the numerator in this test is nonpositive. For $v<19/40$ take $u=1$. Either $p\le1/5$ or the test gives a strict overshoot. This proves the stated threshold, including equality.

### Initial lags at a positive optimum

Fix the rate marginal. Let $P(t)$ be the observed coordinate of the evolution from unit initial observed velocity and zero elsewhere. Then $P(0)=1$ and $P'(t)<0$, by self-adjointness and the nonconstant initial state. By the same symmetry the observed response to the initial reservoir data is
$$
 x(t)=\tfrac12 E[\ell H_r(t)],\qquad
 H_r(t)=\int_0^t r e^{-r(t-s)}P(s)\,ds.
$$
At a peak time $T$ of an optimal system the lag must fill the highest $H_r(T)$ values first, by linearity and the fixed total lag. Since $\dot H_r=r(P-H_r)$ and $\dot x(T)=0$, the cutoff can be taken at or below $P(T)$. Indeed a strict lower bound above $P(T)$ on the filled values would make $\dot x(T)<0$. Now
$$
 H_r(T)-P(T)=e^{-rT}\left[-1-\int_0^T e^{rs}P'(s)\,ds\right].
$$
The bracket increases strictly in $r$, hence $H_r$ rises strictly while below $P(T)$ and cannot return below it. Thus all faster rates are filled before slower ones, with at most one rate of partial filling.

\newpage

## 4. Expansion at small variance

Write $\delta=r-2$, $e_j(t)=e^{-jt}$, and use causal convolution $*$. Conservation turns the observable equation into
$$
 \dot x=4/5-3x+\tfrac12 E[\delta w].
$$
With $x_0=\alpha(1-e_3)$ and $z=x-x_0$, variation of constants gives
$$
 z=F+K*z,\qquad F=E F_{r,\ell},\qquad K=E K_r ,
$$
$$
 F_{r,\ell}=\tfrac12\delta\big[(\ell-\alpha)G_r-\alpha r J_r\big],\qquad
 K_r=\tfrac12\delta r G_r,\quad G_r=e_3*e_r,\quad J_r=e_3*e_r*e_3 .
 \tag{1}
$$
Indeed $w=\ell e_r+r e_r*x$. For $r<3$ we have
$$
 G_r=\frac{e_r-e_3}{3-r},\qquad
 J_r=\frac{e_r-e_3-(3-r)t e_3}{(3-r)^2}.
$$
At 3 use the convolution itself. We give bounds uniform over the measures. Constants implicit in $O$ and $\lesssim$ are absolute.

### Separate ordinary spread from a rare slow component

Use subscripts $C$ and $S$ on expectations to restrict integration to $r\ge3/2$ and $r<3/2$ without renormalizing. Define
$$
 v_C=E_C[\delta^2]/\sigma^2,\qquad
 m=E_C[\delta(\ell-4/5)]/\sigma\le(2/5)\sqrt{v_C}.
$$
The inequality follows by Cauchy–Schwarz, since $E[(\ell-4/5)^2]\le4/25$. On $C$ the kernels in (1) and any fixed number of rate derivatives are bounded by constants times $e^{-5t/4}$. This follows by absorbing polynomial factors in $t$ into the exponential margin. Taylor expansion of the bracket at $r=2$ thus gives
$$
 E_C F_{r,\ell}=\tfrac12\sigma m e^{-2t}
       +O\big(\sigma(1+t)e^{-3t}+\sigma^2 e^{-5t/4}\big).
$$
Here the coefficient of $e^{-2t}$ in the bracket at $r=2$ is $\ell-3\alpha=\ell-4/5$. On $S$ the mass is at most $4\sigma^2$, and $G_r,J_r=O(e^{-t})$. Therefore
$$
 |F|\lesssim\sigma e^{-2t}+\sigma^2 e^{-t},\qquad
 |K|\lesssim\sigma^2 e^{-t}.
$$
For the latter expand $rG_r$ around 2 on $C$ and use $E_C\delta=-E_S\delta=O(\sigma^2)$.

\newpage

## 5. The sharp asymptotic peak

In the time norm $\|f\|_*=\sup_{t\ge0}e^{t/2}|f(t)|$, convolution by $K$ has norm at most $\int_0^\infty e^{t/2}|K(t)|\,dt=O(\sigma^2)$. The geometric series for its inverse correction yields
$$
 z=F+O(\sigma^3 e^{-t/2}).
$$
For the slow part, the coefficient of $e^{-rt}$ in $F_{r,\ell}$ on $S$ is
$$
 \frac{2-r}{2(3-r)}\left(\frac{4/5}{3-r}-\ell\right).
$$
After division by $\delta^2$ the contribution is at most
$$
 \frac{2e^{-rt}}{5(2-r)(3-r)^2}\le\tfrac1{10}e^{-t}
 \qquad(t\ge4).
$$
The logarithmic derivative in $r$ is $-t+1/(2-r)+2/(3-r)<0$ there. The other terms on $S$ integrate to $O(\sigma^2(1+t)e^{-3t})$.

At times with $y=e^{-t}/\sigma$ confined to a compact subinterval of $(0,\infty)$ we get
$$
 \begin{aligned}
 \frac{x(t)-\alpha}{\sigma^3}
 &\le-\tfrac4{15}y^3+\tfrac12 m y^2+\tfrac1{10}(1-v_C)y+o(1)\\
 &\le\tfrac1{10}y-\tfrac16 y^3-\tfrac1{10}y(\sqrt{v_C}-y)^2+o(1).
 \end{aligned} \tag{2}
$$
The errors are uniform. No larger limit escapes this scale. In fact the crude bounds give $-4y^3/15+O(y^2+y+\sqrt{\sigma y})$ for the scaled excess. The maximum in (2) is $1/(15\sqrt5)$ at $y=1/\sqrt5$, $v_C=1/5$.

### Attaining the leading term

Place mass $p=4\sigma^2/5$ at $(1,0)$. Of the remainder put $a=1/5-p$ at lag zero and $b=4/5$ at lag one. Set $s=1-p$ and $D=s(\sigma^2-p)-p^2$. Choose their respective offsets from 2 as
$$
 \delta_-=(p-\sqrt{bD/a})/s,\qquad
 \delta_+=(p+\sqrt{aD/b})/s .
$$
For small $\sigma$ these are admissible and the moments hold by substitution. Their ratios to $\sigma$ tend to $-2/\sqrt5$ and $1/(2\sqrt5)$ respectively. Consequently $v_C\to1/5$ and $m\to(2/5)/\sqrt5$. The slow contribution attains the coefficient used above, so taking $y=1/\sqrt5$ proves the first equivalent.

\newpage

## 6. Two rates at small variance and finite attainment

If both rates lie in $C$, the maximum of the leading upper bound in (2) with $v_C=1$ is $1/60$. If one rate lies in $S$, the only rate in $C$ has offset $O(\sigma^2)$ by the mean condition, hence $m=O(\sigma)$. The remaining bound
$$
 -4y^3/15+y/10
$$
has maximum $1/(30\sqrt2)>1/60$ at $y=1/(2\sqrt2)$. It is attained to leading order by mass $\sigma^2/(1+\sigma^2)$ at $(1,0)$ and the rest at rate $2+\sigma^2$ with lag $(4/5)(1+\sigma^2)$. This proves the second equivalent.

### A quadratic majorant at the optimum

Fix any $0<\sigma<1$ and an optimizer in the measure formulation with peak time $T$. On this finite time interval the convolution inverse $\mathcal R=(I-K*)^{-1}$ exists for all such data by the Volterra series, whose terms in operator norm are bounded by $(T\sup|K|)^j/j!$. Define
$$
 W_\ell(r)=\big[\mathcal R(F_{r,\ell}+K_r*z)\big](T).
$$
For any other feasible measure $\nu$, differentiate the integral equation along $(1-\epsilon)\mu+\epsilon\nu$. The right derivative of the objective at fixed $T$ is $\int W\,d(\nu-\mu)$, nonpositive by optimality. Hence $\mu$ also maximizes the linear functional given by $W$.

There is a polynomial
$$
 Q_\ell(r)=\lambda_0+\lambda_1\delta+\lambda_2\delta^2+\lambda_3\ell \tag{3}
$$
majorizing $W_\ell$ with equality throughout the support. Indeed take the compact convex hull of $(\delta,\delta^2,\ell,W_\ell(r))$ and support its upper boundary at the optimum. The moment vector $(0,\sigma^2,4/5)$ is interior to its projection, since the first two moments range over $m^2\le v\le1$ for $-1\le m\le1$ and the lag mean varies independently. Thus a supporting plane from above has nonzero last coefficient, giving (3). The nonnegative gap has zero integral, hence vanishes on the support.

Each $W_\ell$ is entire in $r$ by (1) on a finite interval. We next check that neither can be a polynomial of degree at most two. This will force the contact sets to be finite by analyticity.
\newpage

## 7. Finitely many contacts and the small-variance support

Write $L=\mathcal R e_3$. Integration by parts gives
$$
 W_\ell(r)=\tfrac12\delta\big[(x-\alpha)*L+
        e_r*(\ell L-\dot x*L)\big](T).
$$
Here $x(0)=0$, $L(0)=1$ and $\dot x(0)=E[r\ell]/2>0$. In the convolution with $e_r$ the second factor starts as $1+O(t)$ for $\ell=1$ and as $-\dot x(0)t+O(t^2)$ for $\ell=0$. For $r=-N$ the integral is therefore $e^{NT}$ times $1/N+O(N^{-2})$ or $-\dot x(0)/N^2+O(N^{-3})$, respectively, by integrating against $e^{-Nt}$ on $[0,T]$. This excludes a polynomial in both cases. Every optimizer in the split measure problem is finitely supported, so the finite problem attains the same optimum.

### Where contacts are necessary

Take any sequence of optimizers with $\sigma\downarrow0$. The uniqueness of the maximum in (2) and the matching construction force
$$
 e^{-T}/\sigma\to1/\sqrt5,\quad v_C\to1/5,\quad m\to2/(5\sqrt5).
$$
Equality in the limiting Cauchy–Schwarz estimate means
$$
 E\left[\left(\frac{\delta\,\mathbf1_C}{\sigma}
       -\frac{\sqrt5}{2}(\ell-4/5)\right)^2\right]\to0 .
$$
This follows by expanding the square. Each lag has mass bounded away from zero and the slow set has mass $O(\sigma^2)$. Thus there are contacts of lag zero and one in $C$ with
$$
 \delta_-/\sigma\to-2/\sqrt5,\qquad
 \delta_+/\sigma\to1/(2\sqrt5). \tag{4}
$$
There must also be at least one contact in $S$ since $1-v_C\to4/5$.

### Derivative estimates

For $j=0,1,2$ we have uniformly for $1\le r\le3$
$$
 \partial_r^j W_\ell(r)=\partial_r^j F_{r,\ell}(T)+O(\sigma^{3/2}). \tag{5}
$$
Indeed the kernels and their rate derivatives are bounded in $\|\cdot\|_*$ and in the integrable norm with weight $e^{t/2}$ by (1). Also $\|z\|_*=O(\sigma)$ and $\|\mathcal R-I\|=O(\sigma^2)$ by Section 5. Evaluation at $T$ contributes $O(\sqrt\sigma)$. On $C$, (5) gives $\sup |W_\ell''|=o(\sigma)$ by the stronger exponential decay of the individual kernels there.

\newpage

## 8. Why the optimizer has exactly three rates

At the two contacts (4) we need a sharper first derivative estimate:
$$
 W_\ell'(2+\delta_\pm)=\tfrac1{10}\sigma^2(\ell-4/5)+o(\sigma^2).
$$
For $F_{r,\ell}$ this follows directly from (1), since $|\delta_\pm|T=o(1)$ and $e^{-2T}\sim\sigma^2/5$. In the correction the factor $\mathcal R-I$ contributes $O(\sigma^{5/2})$ by the same norms as before. For $r=2+O(\sigma)$ we have $|\partial_r K_r(t)|\lesssim e^{-3t/2}$. Convolve this with
$$
 |z(t)|\lesssim\sigma e^{-2t}+\sigma^2e^{-t}+\sigma^3e^{-t/2}
$$
from Sections 4–5. At $T$ the bound is $O(\sigma e^{-3T/2}+\sigma^2 e^{-T}+\sigma^3 e^{-T/2})=o(\sigma^2)$.

The two contacts are interior, so $Q_\ell'=W_\ell'$ there. Subtracting gives
$$
 \lambda_2\sim\frac{\sigma}{10\sqrt5},\qquad
 \lambda_1=O(\sigma^2).
$$
The two value equations and (5) then give $\lambda_0,\lambda_3=o(\sigma)$. On $C$ each gap $Q_\ell-W_\ell$ is now strictly convex, since $W_\ell''=o(\sigma)$. A nonnegative strictly convex function has at most one zero. Thus (4) accounts for all contacts in $C$.

On $S$, $Q_\ell\ge c_0\sigma$ for some constant $c_0>0$, since $|\delta|\ge1/2$. By (5), at any contact $F_{r,\ell}(T)\ge c_0\sigma/2$ for small $\sigma$. The slow coefficient in Section 5 excludes $\ell=1$, as its coefficient is negative and the other terms are $O((1+T)e^{-3T})$. For $\ell=0$, differentiating the same explicit exponential expression yields
$$
 \partial_r F_{r,0}(T)=-T F_{r,0}(T)+O(\sigma)
$$
uniformly on $S$. Indeed the coefficients and their first derivatives are bounded, $e^{-rT}\le e^{-T}=O(\sigma)$ and $(1+T)^2e^{-3T}=o(\sigma)$. An interior contact would therefore have $|W_0'|\gtrsim T\sigma$ while $|Q_0'|=O(\sigma)$, impossible as $T\to\infty$. Only the endpoint $r=1$ remains.

This gives exactly three rates for every optimizer along every such sequence, eventually. A contradiction sequence proves the claim for all sufficiently small $\sigma$.

\newpage

## 9. Scope and checks

The exact three-rate theorem gives no explicit upper cutoff for $\sigma$. At larger variances the curvature estimates of Sections 7–8 may fail. Sections 2 and 6 guarantee a finite maximizer but do not bound the number of contacts uniformly by three. Section 3 constrains the lags and does not determine the number of distinct rates.

### A single peak at the optimum

After finite attainment and sorting have been proved, one can check that each maximizing trajectory has exactly one peak. Split the cutoff atom if necessary. In order of increasing decay rate $\lambda$, the sign of the exponential coefficient is the sign of $E[\ell r/(r-\lambda)]$ by Section 2. It is positive for $\lambda$ below the first rate carrying unit lag. Above the last rate carrying zero lag the same quantity equals
$$
 -2+E[(1-\ell)r/(\lambda-r)],
$$
strictly decreasing there. The two ranges cover every root, since there is no root at a reservoir rate. Thus, ignoring zeros, the signs change at most once from positive to negative. Both signs occur by overshoot and the negative initial excess. In $\dot x$ the positive terms therefore all decay faster than the negative ones. The ratio of their total to the absolute total of the negative terms decreases strictly to zero, starting above one since $\dot x(0)>0$. This proves the assertion.

### Physical connection

[Ashton et al.](https://arxiv.org/abs/1907.01124v1) report a transient frequency overshoot in the 2016 Vela glitch. [Pizzochero, Montoli and Antonelli](https://arxiv.org/abs/1910.00066v2), Eq. (1), and [Montoli et al.](https://arxiv.org/abs/2005.01594v2), Eqs. (1)–(4), use an observable component coupled to two superfluid components and analyze the overshoot. Our question retains the linear coupling, subtracts a steady spin-down solution with the post-trigger coefficients, and allows an arbitrary finite number of reservoirs. Two reservoir rates correspond to three components including the observable one.

The chosen parameters make the observable perturbation of the single-rate model decay at rate 3, reservoirs near the mean relax at rate 2, and the slow boundary has rate 1. At times of order $\log(1/\sigma)$ the background term $e^{-3t}$, ordinary covariance term $\sigma e^{-2t}$ and rare slow term $\sigma^2e^{-t}$ can all be of order $\sigma^3$. This is why collapsing a narrow rate distribution directly to its mean can miss the peak.

### Verification

The rational examples include pairs of two- and three-rate systems down to $\sigma=10^{-32}$ and three larger spreads. In the small three-rate cases the fast offset is a rational approximation to $\sigma/(2\sqrt5)$, and the weights and other offset are set to match both moments exactly.

For the generator $A$ in the original velocity coordinates, $P=I+A/3$ is stochastic. The checker uses
$$
 e^{tA}=e^{-3t}\sum_{j\ge0}\frac{(3t)^j}{j!}P^j .
$$
After degree $N$ with $N+2>3t$ the first omitted Poisson weight divided by $1-3t/(N+2)$ bounds the missing observed velocity, since all initial velocities lie in $[0,1]$. Enclosing balls certify positive overshoots at the supplied times. Separate calculations use interlacing of the poles and partial fractions. These checks give feasible lower bounds, without a claim of optimality at any specified nonzero variance.
