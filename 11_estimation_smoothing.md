# Chapter 11 — Estimation: Smoothing and Splines

> **⏭️ SKIPPABLE for the theory spine (practitioner branch).** Off both the FDA and
> EFDA critical paths — nothing in Ch12–Ch18 depends on it. It *is*, however, how
> you turn real noisy, discrete sensor data into functions, so a **practitioner**
> should read its concrete core — basis expansion, the smoothing spline (Thm 3.2),
> and GCV / cross-validation (Thm 4.1) — even while skipping it on a theory-first
> pass. Dependency note: it pulls in Ch8's Cameron–Martin material (Ch8 Ex 6.1), so
> those two defer together.

*Every chapter so far assumed we possess the curves $X_i$ themselves. We do not. An
instrument returns **noisy values on a finite grid**: $y_{ij} = X_i(t_{ij}) +
\varepsilon_{ij}$. Recovering the underlying function is the estimation problem of
FDA, and it is genuinely ill-posed — infinitely many functions pass through any
finite set of noisy points. The resolution is to impose **smoothness**, and there
are two routes: expand in a moderate basis, or use a rich space with a **roughness
penalty**. The second route is, beautifully, the RKHS representer theorem of
Chapter 8 in disguise: smoothing splines are the penalized least-squares solution,
computable as a finite linear system. We develop both, the bias–variance tradeoff
that governs the smoothing parameter, the rigorous reason derivatives must be
regularized (Chapter 6's unbounded $D$), and how smoothing feeds functional PCA.*

**Prerequisites.** [Chapter 3](03_hilbert_spaces.md) (projection),
[Chapter 4](04_orthonormal_fourier.md) (basis expansions),
[Chapter 6](06_operators_riesz.md) (the unbounded derivative),
[Chapter 8](08_rkhs.md) (RKHS, the representer theorem, the Cameron–Martin penalty
$\int(f')^2$), [Chapter 10](10_karhunen_loeve_fpca.md) (fPCA). Undergraduate
statistics: least squares, bias, variance, mean-squared error.

> **The spine of the chapter.** A **linear smoother** $\hat f = S y$ (Theorem 2.2)
> covers both routes. The **smoothing spline** (Theorem 3.2) is the representer
> solution of penalized least squares — RKHS regularization made concrete. The
> **bias–variance tradeoff** (§4) governs the single tuning knob (basis size $K$ or
> penalty $\gamma$), chosen by **cross-validation**. And Chapter 6's unbounded
> derivative becomes the practical imperative "smooth before you differentiate"
> (§5).

---

## 0. Orientation

The theory of Chapters 9–10 takes the random functions $X_i$ as given. Between
that theory and a dataset stands an estimation problem: from noisy, discretely
sampled measurements, reconstruct each curve (and its derivatives, mean, and
covariance) well enough that the downstream analysis is trustworthy. The difficulty
is that the problem is **ill-posed** — and Chapter 6 already told us why: evaluation
and differentiation are not continuous on $L^2$, so naive interpolation amplifies
noise without bound. The cure is **regularization**: restrict to smooth functions,
either by limiting the number of basis terms or by penalizing roughness. Both yield
*linear smoothers*, both have a tuning parameter trading bias against variance, and
the penalty route is exactly the RKHS theory of Chapter 8. We treat one curve at a
time (§1–§5), then assemble the sample-level pipeline feeding fPCA (§6).

---

## 1. The observation model

### Definition 1.1 (discrete noisy observations)
For a curve $f = X_i$ on $[a,b]$, we observe
$$
y_{j} = f(t_{j}) + \varepsilon_{j}, \qquad j = 1,\dots, p,
$$
at design points $t_1 < \cdots < t_p$, with errors $\varepsilon_j$ i.i.d., mean
$0$, variance $\sigma^2$. The **dense** regime has many points per curve (a fine
grid); the **sparse** regime has few, irregularly placed (common in longitudinal
data). Our goal is an estimate $\hat f \approx f$.

> **Reading (why this is hard, and the role of Chapter 6).** Infinitely many
> functions interpolate any finite data set, and among them are arbitrarily wild
> ones — the noise can be matched exactly by a sufficiently oscillatory curve.
> Choosing the *interpolant* is choosing to believe the noise. Chapter 6 made the
> danger quantitative: evaluation and differentiation are unbounded on $L^2$, so
> high-frequency components carry little $L^2$ energy yet huge pointwise/derivative
> effect — exactly where noise hides. Estimation must therefore *suppress* high
> frequencies, i.e. impose smoothness. Every method below is a way of doing so.

---

## 2. Basis expansion: linear smoothers

The first route fixes a finite basis and fits by least squares.

### Definition 2.1 (basis-expansion estimator)
Choose basis functions $\psi_1, \dots, \psi_K$ (Fourier, B-splines, wavelets,
…; Chapter 4) and model $f = \sum_{\ell=1}^K a_\ell \psi_\ell$. The least-squares
coefficients minimize $\sum_j (y_j - \sum_\ell a_\ell\psi_\ell(t_j))^2$; with the
$p\times K$ design matrix $\Psi_{j\ell} = \psi_\ell(t_j)$, assumed of **full column
rank** $K \le p$ (true e.g. for B-splines or the Fourier basis evaluated at enough
distinct points, and what makes $\Psi^\top\Psi$ invertible),
$$
\hat a = (\Psi^\top\Psi)^{-1}\Psi^\top y, \qquad \hat f = \sum_\ell \hat a_\ell \psi_\ell .
$$

### Theorem 2.2 (basis expansion is a linear smoother)
The fitted values are $\hat y = H y$ with **hat matrix** $H = \Psi(\Psi^\top\Psi)^
{-1}\Psi^\top$, an orthogonal projection of rank $K$ (so $\operatorname{tr}H = K$);
and the estimated curve is linear in the data, $\hat f(t) = \sum_j S(t, t_j)\,y_j$
for weights $S(t,t_j) = \psi(t)^\top(\Psi^\top\Psi)^{-1}\Psi^\top \mathbf e_j$,
where $\psi(t) = (\psi_1(t),\dots,\psi_K(t))^\top$.

*Proof.* $\hat y = \Psi\hat a = \Psi(\Psi^\top\Psi)^{-1}\Psi^\top y = Hy$; $H$ is
symmetric, $H^2 = H$ (it is the projection onto the column space of $\Psi$,
Chapter 3), so $\operatorname{tr}H = \operatorname{rank}H = K$. The curve estimate
substitutes $\hat a$: $\hat f(t) = \psi(t)^\top\hat a = \psi(t)^\top(\Psi^\top\Psi)
^{-1}\Psi^\top y$, linear in $y$. $\blacksquare$

> **Reading (the tuning knob is $K$).** This is projection (Chapter 3) onto a
> $K$-dimensional model space, evaluated at noisy data. The number of basis
> functions $K$ controls smoothness: small $K$ gives a smooth but possibly biased
> fit (the model space may not contain $f$); large $K$ chases the noise (high
> variance). The bias is the approximation error of the $K$-dimensional subspace
> (Chapter 4, Bessel tail); the variance grows with $K$ (Exercise 2). The art is
> choosing $K$ — or, better, decoupling smoothness from basis size, which the
> penalty route does next.

### Example 2.3 (the sample mean and the regression line are smoothers)
Two familiar estimators are the smallest cases of Definition 2.1. With the single
basis function $\psi_1 \equiv 1$ ($K = 1$), $\Psi = \mathbf 1$ (the all-ones
column), $\Psi^\top\Psi = p$, and
$$
\hat a_1 = \frac1p\sum_j y_j = \bar y, \qquad \hat f \equiv \bar y, \qquad
H = \tfrac1p\,\mathbf 1\mathbf 1^\top \ (\operatorname{tr}H = 1):
$$
the flattest possible smoother — all bias toward a constant, minimal variance.
With $\psi_1 \equiv 1$, $\psi_2(t) = t$ ($K = 2$), the estimator is ordinary
least-squares regression of $y$ on $t$: $\hat f$ is the familiar fitted line, $H$
the regression hat matrix with $\operatorname{tr}H = 2$. Every curve estimate in
this chapter is these examples with a richer dictionary. $\square$

> **Exercise 1.** Verify $H = \Psi(\Psi^\top\Psi)^{-1}\Psi^\top$ is a projection
> ($H^2 = H = H^\top$) and $\operatorname{tr}H = K$, and identify the linear-smoother
> weights $S(t,t_j)$.
>
> **Exercise 2 (\*necessary).** For an orthonormal design ($\Psi^\top\Psi = p\,I$), show
> $\operatorname{Var}\hat a_\ell = \sigma^2/p$, so the total estimation variance
> $\sum_\ell \operatorname{Var}\hat a_\ell = K\sigma^2/p$ grows linearly in $K$ —
> the variance half of the tradeoff.

---

## 3. Roughness penalties and smoothing splines

The second route keeps a rich space and penalizes roughness, so smoothness is
controlled by a continuous knob $\gamma$ rather than the integer $K$.

### Definition 3.1 (penalized least squares / smoothing spline)
The **smoothing spline** estimate minimizes, over a Sobolev space of functions with
square-integrable second derivative,
$$
J_\gamma(f) = \sum_{j=1}^p \big(y_j - f(t_j)\big)^2 \;+\; \gamma \int_a^b \big(f''(t)\big)^2\,dt ,
\qquad \gamma > 0.
$$
The first term rewards fidelity to the data; the second penalizes roughness; the
**smoothing parameter** $\gamma$ sets the balance.

### Theorem 3.2 (the smoothing spline is the RKHS representer solution)
The minimizer of $J_\gamma$ exists, is unique, and is a **natural cubic spline**
with knots at the design points $t_1,\dots,t_p$. Equivalently: the penalty $\int
(f'')^2$ is (a seminorm coming from) the squared norm of a reproducing kernel
Hilbert space $H$ (Chapter 8), and by the **representer theorem** (Theorem 7.1 of
Ch. 8) the minimizer lies in the $p$-dimensional span of the kernel sections
$K(\cdot, t_j)$:
$$
\hat f = \sum_{j=1}^p c_j\, K(\cdot, t_j), \qquad (\mathbf K + \gamma I)\,c = y \ \text{(up to the polynomial null space)},
$$
where $\mathbf K = (K(t_i,t_j))$. In particular $\hat f = S_\gamma y$ is again a
**linear smoother**.

Because $\int(f'')^2$ vanishes on the lines, it is a *semi*norm; the representer
theorem needs the following extension, which we prove.

### Lemma 3.3 (representer theorem with an unpenalized null space)
*Let $H_1$ be an
RKHS on $X$ with kernel $K_1$, let $N$ be a finite-dimensional space of functions
on $X$ with $N \cap H_1 = \{0\}$, and consider functions $f = f_0 + f_1$ with
$f_0 \in N$, $f_1 \in H_1$ (the decomposition is unique). For any loss $L$ and
strictly increasing $\Omega$, every minimizer of*
$$
J(f) = L\big(f(t_1),\dots,f(t_p)\big) + \Omega\big(\|f_1\|_{H_1}\big)
$$
*has $f_1 \in \operatorname{span}\{K_1(\cdot,t_1),\dots,K_1(\cdot,t_p)\}$; i.e.
$\hat f = (\text{element of } N) + \sum_j c_j K_1(\cdot,t_j)$.*

*Proof.* Suppose $f = f_0 + f_1$ and decompose $f_1 = f_\parallel + f_\perp$ with
$f_\parallel$ the projection onto $M := \operatorname{span}\{K_1(\cdot,t_j)\}$
(closed: finite-dimensional, Corollary 6.4 of Ch. 2) and $f_\perp \in M^\perp$
(Theorem 4.3 of Ch. 3). By the reproducing property of $H_1$, $f_\perp(t_j) =
\langle f_\perp, K_1(\cdot,t_j)\rangle = 0$ for every $j$, so the loss term
depends on $f$ only through $f_0 + f_\parallel$; and Pythagoras gives
$\|f_1\|_{H_1} \ge \|f_\parallel\|_{H_1}$ with equality iff $f_\perp = 0$, so
$\Omega$ strictly increasing forces $f_\perp = 0$ at any minimizer — exactly the
argument of Theorem 7.1 of Ch. 8, applied to the $H_1$-component alone.
$\blacksquare$

*Proof of Theorem 3.2.* The penalty $\Omega(f) = \int(f'')^2$ is the squared
$H_1$-seminorm of a second-order Sobolev-type RKHS decomposition: functions with
$f'' \in L^2$ split as (line) $+$ ($H_1$-part), where $N$ = lines (the null space
of $f \mapsto f''$) and $H_1$ is an RKHS whose kernel is the Green's-function
kernel of the second-derivative operator — a construction we **cite**; its
first-order sibling, the penalty $\int(f')^2$ with null space the constants
and kernel $\min(s,t)$, was verified by hand in Example 6.1 of Chapter 8. With
loss $L(f(t_1),\dots,f(t_p)) = \sum_j(y_j - f(t_j))^2$ and $\Omega(r) = \gamma
r^2$, Lemma 3.3 gives $\hat f = (\text{line}) + \sum_j c_j K_1(\cdot,t_j)$;
substituting reduces $J_\gamma$ to a finite quadratic in the coefficients whose
minimizer solves $(\mathbf K + \gamma I)c = y$ up to the null-space part
(Exercise 4, exactly as in kernel ridge regression). That this minimizer is a
natural cubic spline with knots at the $t_j$ is the classical
Schoenberg–Reinsch theorem, which we also cite. Thus the smoothing spline
exists, is unique (the criterion is strictly convex in the coefficients for
$\gamma > 0$), and is a linear smoother $\hat f = S_\gamma y$. $\blacksquare$

> **Reading (Chapter 8 cashed in).** This is the payoff of reproducing kernel
> theory. The infinite-dimensional problem "find the best-fitting smooth function"
> collapses to solving the $p\times p$ linear system $(\mathbf K + \gamma I)c = y$ —
> the representer theorem in action. *Smoothing splines, kernel ridge regression,
> and Gaussian-process regression are the same computation* with different kernels.
> The penalty $\int(f'')^2$ is literally the RKHS norm, so "penalize roughness" =
> "stay small in the RKHS" = "prefer the smooth functions the kernel favors"
> (Chapter 8, §5: the RKHS norm divides by eigenvalues, penalizing high-frequency
> components — exactly noise suppression).

> **In practice (penalized basis form).** Computationally one often combines both
> routes: expand in a rich B-spline basis $\{\psi_\ell\}$ and minimize $\|y - \Psi
> a\|^2 + \gamma\, a^\top\Omega a$ with roughness matrix $\Omega_{k\ell} = \int
> \psi_k''\psi_\ell''$, giving $\hat a = (\Psi^\top\Psi + \gamma\Omega)^{-1}\Psi^\top
> y$ and $\hat f = S_\gamma y$, $S_\gamma = \Psi(\Psi^\top\Psi + \gamma\Omega)^{-1}
> \Psi^\top$. Here $K$ is taken large (smoothness comes from $\gamma$, not $K$) —
> the "penalized spline" of applied FDA.

### Example 3.4 (one data point, worked in closed form)
Take the first-order penalty $\gamma\int_0^1 (f')^2$ on the Cameron–Martin space
(Chapter 8, Example 6.1: kernel $K(s,t) = \min(s,t)$, functions with $f(0)=0$)
and a single observation $y_1$ at $t_1 \in (0,1]$. The representer solution is
$\hat f = c_1\min(\cdot, t_1)$ with $(\mathbf K + \gamma I)c = y$ reading
$(t_1 + \gamma)\,c_1 = y_1$:
$$
\hat f(t) = \frac{y_1}{t_1 + \gamma}\,\min(t, t_1)
$$
— a ramp rising to the height $\hat f(t_1) = \frac{t_1}{t_1+\gamma}\,y_1$, then
constant. Every feature of the theory is visible: the estimate lives in the span
of the kernel sections (a piecewise-linear function, Exercise 5); as $\gamma \to
0$ it interpolates ($\hat f(t_1) \to y_1$); as $\gamma \to \infty$ it shrinks to
$0$, the null element; and in between, the data value is **shrunk** by the
factor $t_1/(t_1+\gamma) < 1$ — regularization trading fidelity for smoothness.
$\square$

> **Exercise 3.** Show the limiting behavior: as $\gamma \to 0$, $\hat f$
> interpolates the data (the penalty vanishes, fidelity dominates); as $\gamma \to
> \infty$, $\hat f$ tends to the least-squares fit within the penalty's null space
> (functions with $f'' \equiv 0$, i.e. straight lines).
>
> **Exercise 4 (\*necessary).** With kernel penalty $\gamma\|f\|_{H}^2$ and $\hat f = \sum_j c_j
> K(\cdot,t_j)$, substitute into $J_\gamma$ and derive $(\mathbf K + \gamma I)c =
> y$ (reusing Exercise 10 of Chapter 8).
>
> **Exercise 5.** For the first-order penalty $\gamma\int(f')^2$ (the
> Cameron–Martin RKHS, kernel $\min(s,t)$), argue the minimizer is a **linear**
> interpolating spline (piecewise linear), the order-one analogue of the cubic
> spline.

---

## 4. The bias–variance tradeoff and choosing the smoothing parameter

Every linear smoother $\hat f = S_\gamma y$ faces the same tension. Decompose the
mean-squared error at a point (or integrated over $t$):
$$
\mathbb{E}\big[(\hat f(t) - f(t))^2\big]
= \underbrace{\big(\mathbb{E}\hat f(t) - f(t)\big)^2}_{\text{bias}^2}
+ \underbrace{\operatorname{Var}\hat f(t)}_{\text{variance}} .
$$

- **Undersmoothing** (small $\gamma$, large $K$): low bias, high variance — the
  estimate tracks the noise.
- **Oversmoothing** (large $\gamma$, small $K$): low variance, high bias — genuine
  features are flattened.

The **effective degrees of freedom** $\operatorname{df}(\gamma) = \operatorname{tr}
S_\gamma$ interpolates between these (it equals $K$ for the projection smoother and
decreases from $p$ toward the null-space dimension as $\gamma$ grows). Choosing
$\gamma$ is choosing where on the tradeoff to sit.

### Theorem 4.1 (leave-one-out cross-validation shortcut)
For a linear smoother $\hat y = S y$ arising from a quadratic criterion (the
projection and penalized smoothers of §2–§3 — the identity is a property of such
smoothers, not of arbitrary linear maps $S$), the leave-one-out cross-validation
score
$$
\mathrm{CV}(\gamma) = \frac1p\sum_{j=1}^p \big(y_j - \hat f^{(-j)}(t_j)\big)^2
= \frac1p\sum_{j=1}^p \left(\frac{y_j - \hat f(t_j)}{1 - S_{jj}}\right)^2,
$$
where $\hat f^{(-j)}$ is the fit omitting the $j$-th point — computable from the
single full fit, without refitting $p$ times.

*Proof.* We need to show $y_j - \hat f^{(-j)}(t_j) = (y_j - \hat f(t_j))/(1 -
S_{jj})$ for each $j$.

*Step 1 (the self-consistency property).* The leave-one-out fit equals the full
smoother applied to the modified data $y^*$ defined by $y^*_j := \hat
f^{(-j)}(t_j)$ and $y^*_i := y_i$ for $i \ne j$. To see this, suppose $f$ is any
candidate. Since $\hat f^{(-j)}$ minimizes the leave-one-out criterion
$\sum_{i\ne j}(y_i - f(t_i))^2 + \gamma\,\Omega(f)$,
$$
\sum_i (y^*_i - f(t_i))^2 + \gamma\Omega(f)
= \sum_{i\ne j}(y_i - f(t_i))^2 + \gamma\Omega(f)
+ \big(\hat f^{(-j)}(t_j) - f(t_j)\big)^2
$$
is at least $\sum_{i\ne j}(y_i - \hat f^{(-j)}(t_i))^2 + \gamma\Omega(\hat
f^{(-j)}) + 0$, with equality at $f = \hat f^{(-j)}$. So $\hat f^{(-j)}$
minimizes the full criterion for the data $y^*$; since that criterion has a
unique minimizing fit (it is strictly convex in the coefficient vector, for
both the projection and penalized smoothers), $\hat f^{(-j)} = $ the smoother
applied to $y^*$.

*Step 2 (the algebra).* By Step 1 and linearity of the smoother,
$$
\hat f^{(-j)}(t_j) = (S y^*)_j = \sum_i S_{ji} y^*_i
= (Sy)_j - S_{jj}\,y_j + S_{jj}\,\hat f^{(-j)}(t_j)
= \hat f(t_j) - S_{jj}\,y_j + S_{jj}\,\hat f^{(-j)}(t_j) .
$$
Solving for $\hat f^{(-j)}(t_j)$ and subtracting from $y_j$:
$$
y_j - \hat f^{(-j)}(t_j) = \frac{y_j - \hat f(t_j)}{1 - S_{jj}} .
$$
Thus each leave-one-out residual is computable from the single full fit, and the
displayed CV formula follows by summing. $\blacksquare$

> **In practice (GCV and the headline rate).** Replacing each $S_{jj}$ by the
> average $\operatorname{tr}(S_\gamma)/p$ gives **generalized cross-validation**,
> $\mathrm{GCV}(\gamma) = \frac{p\,\|y - S_\gamma y\|^2}{(p - \operatorname{tr}
> S_\gamma)^2}$, minimized over $\gamma$ — the standard automatic choice
> (Craven–Wahba). The theory delivers a headline rate: if $f$ has $m$ square-
> integrable derivatives and the smoothing parameter is chosen optimally, the
> integrated MSE decays at the **nonparametric rate** $p^{-2m/(2m+1)}$ (Stone) — by
> balancing a bias of order $\gamma^{2}$-ish against a variance of order
> $\sigma^2\operatorname{df}/p$ (Exercise 8). Smoother truth $\Rightarrow$ faster
> estimation, but never the parametric $p^{-1}$ — the price of nonparametric
> generality.

> **Exercise 6.** Show $\operatorname{df}(\gamma) = \operatorname{tr}S_\gamma$ is
> decreasing in $\gamma$ for the penalized smoother, ranging from $p$ (at $\gamma=0$,
> interpolation) down to the dimension of the penalty null space (as $\gamma \to
> \infty$).
>
> **Exercise 7.** Derive the leave-one-out identity $y_j - \hat f^{(-j)}(t_j) =
> (y_j - \hat f(t_j))/(1 - S_{jj})$ for a linear smoother.
>
> **Exercise 8 (\*necessary).** Balance a squared bias $\sim h^{2m}$ against a variance $\sim
> \sigma^2/(ph)$ over the bandwidth $h$ to derive the optimal $h \sim p^{-1/(2m+1)}$
> and the nonparametric MSE rate $p^{-2m/(2m+1)}$.

---

## 5. Why differentiation demands regularization

Derivatives are scientifically central in FDA — growth *velocity* and
*acceleration*, reaction *rates* — and Part III's SRVF transform uses $\sqrt{|f'|}$.
But Chapter 6 (Example 1.8) proved differentiation is an **unbounded** operator: it
amplifies high frequencies without limit, precisely the frequencies where noise
concentrates.

### Proposition 5.1 (finite differencing amplifies noise)
For the naive derivative estimate $\widehat{f'}(t_j) = (y_{j+1} - y_j)/h$ on a grid
of spacing $h$,
$$
\operatorname{Var}\big(\widehat{f'}(t_j)\big) = \frac{2\sigma^2}{h^2} \xrightarrow[h\to0]{} \infty .
$$

*Proof.* $y_{j+1} - y_j = (f(t_{j+1}) - f(t_j)) + (\varepsilon_{j+1} -
\varepsilon_j)$; the deterministic part is fixed, and $\operatorname{Var}
(\varepsilon_{j+1} - \varepsilon_j) = 2\sigma^2$, so dividing by $h$ gives variance
$2\sigma^2/h^2$. $\blacksquare$

> **Reading (smooth, then differentiate).** A finer grid (smaller $h$) makes naive
> differentiation *worse* — the opposite of the deterministic intuition that finer
> grids are better. This is Chapter 6's unboundedness made statistical: there is no
> bounded way to read off $f'$ from noisy values. The remedy is to **differentiate
> a smooth estimate**, $\widehat{f'} = (\hat f)'$, where $\hat f$ is a spline or
> penalized fit: the penalty $\int(f'')^2$ (or higher) directly controls derivative
> roughness, and the smoother's regularization bounds the otherwise-unbounded
> operation. The practical rule "never difference raw functional data — smooth
> first" is a theorem, not a heuristic.

> **Exercise 9.** Confirm Proposition 5.1, and explain why this makes a *finer*
> grid worse for naive differentiation while a *coarser* one increases bias —
> another bias–variance tradeoff, resolved by smoothing.

---

## 6. From individual curves to the sample: smoothing meets fPCA

The estimation of single curves feeds the population analysis of Chapters 9–10.

### The two-step pipeline
1. **Smooth** each observed curve: $\hat X_i = S_i\,y_i$ (a linear smoother per
   curve, §2–§3), yielding estimated functions $\hat X_1,\dots,\hat X_n \in L^2$.
2. **Analyze**: compute the sample mean $\bar{\hat X}_n$ and covariance
   $\widehat{\mathcal C}_n$ from the $\hat X_i$, then run functional PCA (Chapter 10).

### Proposition 6.1 (smoothing acts on the covariance by $S\mathcal C S^*$)
If a common linear smoother $S$ is applied to each curve, the covariance operator
of the smoothed data is $S\mathcal C S^*$; in particular smoothing both reduces
noise and biases the estimated eigenstructure toward smoother eigenfunctions.

*Proof.* For $\hat X = S X$, $\operatorname{Cov}(\hat X) h = \mathbb{E}[\langle SX -
S\mu, h\rangle(SX - S\mu)] = S\,\mathbb{E}[\langle X-\mu, S^*h\rangle(X-\mu)] =
S\mathcal C S^* h$. $\blacksquare$

> **In practice (dense vs sparse; PACE; regularized fPCA).** Two refinements the
> theory motivates. **(i) Sparse data (PACE).** When each curve has too few points
> to smooth individually, smooth the **covariance surface** $c(s,t)$ directly by
> 2D smoothing of the raw cross-products $\{(y_{ij}-\bar y)(y_{ik}-\bar y)\}$,
> pooling information across curves; estimate scores by conditional expectation
> (best linear unbiased prediction), the **PACE** method. **(ii) Regularized
> fPCA.** Add a roughness penalty to the eigenfunctions themselves, so estimated
> principal components are smooth — important when noise would otherwise produce
> wiggly $\hat e_k$. Both keep the consistency of Chapter 10 (Theorem 4.2) while
> respecting that we never observe the curves exactly.

> **Exercise 10.** Prove Proposition 6.1, and deduce that if $S$ is an orthogonal
> projection onto a smooth subspace $M$, then $S\mathcal C S^*$ has range in $M$ —
> the estimated eigenfunctions are forced to be smooth.

---

## 7. What we built, and the bridge to Chapter 12

We turned noisy discrete measurements into functions and their derivatives:

- the **observation model** and its ill-posedness, rooted in Chapter 6's unbounded
  evaluation/differentiation (§1);
- **basis-expansion smoothers** $\hat f = Hy$, linear in the data, tuned by $K$
  (§2);
- **smoothing splines / roughness penalties** as the **RKHS representer solution**
  (Theorem 3.2) — $(\mathbf K + \gamma I)c = y$, kernel ridge with a smoothness
  kernel — tuned by the continuous $\gamma$ (§3);
- the **bias–variance tradeoff**, effective degrees of freedom, and
  **cross-validation** (GCV) for choosing the smoothing parameter, with the
  nonparametric rate $p^{-2m/(2m+1)}$ (§4);
- the rigorous **"smooth before you differentiate"** principle (§5);
- the **smoothing + fPCA pipeline** and its refinements (PACE, regularized fPCA)
  (§6).

Part II is now complete in its descriptive arc: we can estimate curves, means,
covariances, derivatives, and principal components from real, noisy, discrete data.

**But the geometry is still $L^2$.** Chapter 10, §7 already warned that the $L^2$
geometry — on which every method of Part II rests — misrepresents curves that differ
in **timing**: a single time-shift inflates the fPCA spectrum without bound, and the
mean curve blurs misaligned features. No amount of better smoothing fixes this; it
is a defect of the *ruler*, not the *estimate*. Chapter 12 confronts it head-on:
the **registration problem**. We will define **phase** (timing) and **amplitude**
(shape) variation precisely, demonstrate that the $L^2$ distance is not invariant to
warping the time axis and therefore cannot measure shape, and set up the demand for
a warping-invariant geometry. That demand is answered in **Part III** by the
Fisher–Rao metric and the square-root velocity transform — for which, notably, the
*derivatives* we learned to estimate here are exactly the raw material.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** $H = \Psi(\Psi^\top\Psi)^{-1}\Psi^\top$ satisfies $H^\top = H$ and
$H^2 = \Psi(\Psi^\top\Psi)^{-1}\Psi^\top\Psi(\Psi^\top\Psi)^{-1}\Psi^\top = \Psi
(\Psi^\top\Psi)^{-1}\Psi^\top = H$, so it is the orthogonal projection onto the
column space of $\Psi$ (dimension $K$), giving $\operatorname{tr}H = K$. The curve
estimate $\hat f(t) = \psi(t)^\top(\Psi^\top\Psi)^{-1}\Psi^\top y = \sum_j S(t,t_j)
y_j$ with $S(t,t_j)$ the $j$-th entry of $\psi(t)^\top(\Psi^\top\Psi)^{-1}\Psi^\top$.
$\blacksquare$

**Exercise 2.** With $\Psi^\top\Psi = pI$, $\hat a = \tfrac1p\Psi^\top y$, so
$\operatorname{Var}\hat a_\ell = \tfrac1{p^2}\sum_j \psi_\ell(t_j)^2\sigma^2 =
\tfrac{\sigma^2}{p^2}(pI)_{\ell\ell} = \tfrac{\sigma^2}{p}$. Summing over $\ell$,
the total coefficient variance is $K\sigma^2/p$: variance grows linearly in the
number of basis functions. $\blacksquare$

**Exercise 3.** As $\gamma \to 0$, the penalty $\gamma\int(f'')^2$ vanishes and
$J_\gamma$ is minimized by any $f$ with $\sum_j(y_j - f(t_j))^2 = 0$, i.e. an
interpolant (the spline interpolant). As $\gamma \to \infty$, finite $J_\gamma$
forces $\int(f'')^2 \to 0$, i.e. $f'' \equiv 0$ (a straight line), and among lines
$J_\gamma$ selects the least-squares line. $\blacksquare$

**Exercise 4.** With $\hat f = \sum_j c_j K(\cdot,t_j)$, the reproducing property
gives $\hat f(t_i) = \sum_j c_j K(t_i,t_j) = (\mathbf K c)_i$ and $\|\hat f\|_H^2 =
c^\top\mathbf K c$. So $J_\gamma = \|y - \mathbf K c\|^2 + \gamma\,c^\top\mathbf K
c$; setting the gradient to zero, $-2\mathbf K(y - \mathbf K c) + 2\gamma\mathbf K c
= 0$, i.e. $\mathbf K(\mathbf K + \gamma I)c = \mathbf K y$, giving $(\mathbf K +
\gamma I)c = y$ when $\mathbf K \succ 0$ (kernel ridge regression). $\blacksquare$

**Exercise 5.** The penalty $\int(f')^2$ is the squared norm of the Cameron–Martin
RKHS (Chapter 8, Example 6.1), whose kernel is $\min(s,t)$. By the representer
theorem the minimizer is $\hat f = \sum_j c_j\min(\cdot,t_j)$, a sum of functions
each piecewise linear with a single break at $t_j$ — hence $\hat f$ is **piecewise
linear** (a linear spline) with possible kinks at the design points, the
first-order analogue of the natural cubic spline produced by $\int(f'')^2$.
$\blacksquare$

**Exercise 6.** For $S_\gamma = \Psi(\Psi^\top\Psi + \gamma\Omega)^{-1}\Psi^\top$,
diagonalize the penalty in the metric of $\Psi^\top\Psi$: there are Demmler–
Reinsch values $d_\ell \ge 0$ with $\operatorname{tr}S_\gamma = \sum_\ell
\frac{1}{1 + \gamma d_\ell}$, each term decreasing in $\gamma$. At $\gamma = 0$ this
is $K$ (or $p$ for an interpolating spline); as $\gamma \to \infty$ only the
null-space terms ($d_\ell = 0$) survive, giving the null-space dimension (e.g. $2$
for the cubic penalty, the dimension of lines). $\blacksquare$

**Exercise 7.** Let $\hat y = Sy$ and define the leave-one-out fit $\hat
f^{(-j)}$. The leave-one-out fit equals the full fit applied to the modified data
$y^*$ with $y^*_j = \hat f^{(-j)}(t_j)$ and $y^*_i = y_i$ ($i\ne j$) — this is
the self-consistency property proved as Step 1 of Theorem 4.1 (minimality plus
uniqueness of the quadratic fit). Then $\hat f^{(-j)}(t_j) = (Sy^*)_j =
\sum_i S_{ji}y^*_i = \hat f(t_j) - S_{jj}y_j + S_{jj}\hat f^{(-j)}(t_j)$; solving,
$\hat f^{(-j)}(t_j)(1 - S_{jj}) = \hat f(t_j) - S_{jj}y_j$, whence $y_j - \hat
f^{(-j)}(t_j) = (y_j - \hat f(t_j))/(1 - S_{jj})$. $\blacksquare$

**Exercise 8.** With the modeled orders given in the statement — squared bias
$\sim h^{2m}$ and variance $\sim \sigma^2/(p h)$ for a bandwidth $h$, where $m$
derivatives of the truth control the bias order — minimize $h^{2m} +
\sigma^2/(ph)$ over $h$: differentiating, $2m\,h^{2m-1} = \sigma^2/(p h^2)$,
giving $h \sim p^{-1/(2m+1)}$ and MSE $\sim p^{-2m/(2m+1)}$ — the nonparametric
rate. It approaches the parametric $p^{-1}$ only as $m\to\infty$ (infinitely
smooth truth). $\blacksquare$

**Exercise 9.** $\widehat{f'}(t_j) = (y_{j+1}-y_j)/h$; the noise part is
$(\varepsilon_{j+1}-\varepsilon_j)/h$ with variance $2\sigma^2/h^2 \to \infty$ as
$h\to0$ — finer grids worsen naive differentiation. A coarser grid (larger $h$)
shrinks the variance but the divided difference approximates $f'$ only to $O(h)$, so
bias grows: a bias–variance tradeoff in $h$, best resolved by differentiating a
smoothed fit rather than the raw data. $\blacksquare$

**Exercise 10.** For $\hat X = SX$ (centered), $\langle\operatorname{Cov}(\hat X)h, g
\rangle = \mathbb{E}[\langle SX, h\rangle\langle SX, g\rangle] = \mathbb{E}[\langle
X, S^*h\rangle\langle X, S^*g\rangle] = \langle\mathcal C S^*h, S^*g\rangle =
\langle S\mathcal C S^*h, g\rangle$, so $\operatorname{Cov}(\hat X) = S\mathcal C
S^*$. If $S = P_M$ is the projection onto $M$, then $S\mathcal C S^* = P_M\mathcal C
P_M$ has range in $M$, so all eigenfunctions with nonzero eigenvalue lie in $M$ —
they are as smooth as $M$. $\blacksquare$

---

← [Chapter 10: Karhunen–Loève & functional PCA](10_karhunen_loeve_fpca.md) · [README](README.md) · → [Chapter 12: The registration problem](12_registration_problem.md) *(Part II → Part III)*
