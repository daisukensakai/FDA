# Chapter 9 — Random Functions

*Part II turns the geometry of Part I into statistics. The leap is simple to state
and rich in consequence: **a datum is now a random element of a Hilbert space.** A
growth curve, a spectrum, a temperature record — each is a single draw of a random
function $X$ taking values in $L^2[0,1]$. This chapter builds the first two moments
of such an object: the **mean function** $\mu = \mathbb{E}X$ and the **covariance
operator** $\mathcal C$. The central discovery is that $\mathcal C$ is exactly a
compact, positive, self-adjoint operator with finite trace — precisely the class
the spectral theorem diagonalizes. Diagonalizing it (Chapter 10) is functional
PCA. We also prove the laws of large numbers that make the sample mean and
covariance consistent estimators, so the theory is not merely descriptive but
inferential.*

**Prerequisites.** Part I, especially [Chapter 6](06_operators_riesz.md) (Riesz
representation, integral and Hilbert–Schmidt operators, positivity),
[Chapter 7](07_compact_spectral.md) (compact/spectral, trace), [Chapter 8](08_rkhs.md)
(positive-definite kernels, Mercer). Undergraduate probability: probability space,
random variable, expectation, variance, covariance, independence, the law of large
numbers on $\mathbb{R}$.

> **The spine of the chapter.** The **covariance operator** $\mathcal C$ (Definition
> 3.1) has three properties, each a one-line computation: it is **self-adjoint and
> positive** because $\langle \mathcal C h, h\rangle = \operatorname{Var}\langle
> X,h\rangle$ (Theorem 3.3), and **trace-class** because $\operatorname{tr}\mathcal
> C = \mathbb{E}\|X-\mu\|^2$ = total variance (Theorem 3.4). Trace-class $\Rightarrow$
> Hilbert–Schmidt $\Rightarrow$ compact, so Chapter 7 applies — that is the whole
> setup for functional PCA. The **law of large numbers** (Theorem 5.2) then makes
> $\bar X_n \to \mu$ and $\widehat{\mathcal C}_n \to \mathcal C$, closing the loop
> from data to estimate.

---

## 0. Orientation

In multivariate statistics a datum is a random vector $X \in \mathbb{R}^d$, summarized
to second order by its mean $\mu \in \mathbb{R}^d$ and covariance matrix $\Sigma \in
\mathbb{R}^{d\times d}$; PCA diagonalizes $\Sigma$. Functional data analysis is the
same story with $\mathbb{R}^d$ replaced by $H = L^2[0,1]$: the datum is a random
function, the mean is a function, the covariance is an **operator**, and functional
PCA diagonalizes that operator. Everything transfers — but two things need care,
and getting them right is this chapter:

1. **What is the expectation of a random function?** ($\mathbb{E}X$ must be an
   element of $H$, defined so that it behaves like an average — §2.)
2. **Why is the covariance operator diagonalizable?** (Because it is compact,
   positive, self-adjoint, and trace-class — §3, the linchpin for Chapter 10.)

Throughout, $(\Omega, \mathcal F, \mathbb P)$ is a probability space, $H =
L^2[0,1]$ (with real scalars, as functional data are real), and $\mathbb E$ is
expectation. Expectation *is* a Lebesgue integral (over $\Omega$), so the
convergence theorems of Chapter 5 §4 and Fubini–Tonelli (Ch. 5, Facts 4.5 — stated
there for a probability space paired with an interval as well) apply to $\mathbb E$
verbatim; we use them, often by name, throughout this chapter. The running example
is **Brownian motion**, whose covariance operator
we have already met three times (Chapters 6–8) and now recognize as the covariance
of an actual random function.

---

## 1. Random elements of a Hilbert space

### Definition 1.1 (random function / random element)
A **random function** (random element of $H$) is a map $X : \Omega \to H$ such
that, for every $h \in H$, the real-valued map $\omega \mapsto \langle X(\omega),
h\rangle$ is a random variable (measurable). Equivalently — viewing $X$ as a
**stochastic process** $\{X(t) : t \in [0,1]\}$ with $X(t) = X(\cdot)(t)$ — we
require joint measurability in $(t,\omega)$, so that $\langle X, h\rangle =
\int_0^1 X(t)h(t)\,dt$ is a random variable.

> **Reading.** Two equivalent pictures: $X$ as a single random *point* in the
> function space $H$ (the "functional" view), and $X$ as a *process* $X(t)$
> indexed by $t$ (the "stochastic process" view). The functional view makes the
> geometry of Part I available; the process view makes pointwise intuition
> available. They agree for separable $H$ (which $L^2[0,1]$ is, Chapter 5) — the
> measurability conditions coincide (a theorem of Pettis we use without proof).
> We move freely between them.

### Definition 1.2 (second-order random function)
$X$ is **second-order** (has finite total variance) if
$$
\mathbb{E}\|X\|^2 = \mathbb{E}\int_0^1 X(t)^2\,dt = \int_0^1 \mathbb{E}\,X(t)^2\,dt < \infty,
$$
the interchange by Tonelli (the integrand is nonnegative). **This is the standing
assumption of all of Part II.** It guarantees $X \in H$ almost surely and, by
Cauchy–Schwarz, $\mathbb{E}\|X\| \le (\mathbb{E}\|X\|^2)^{1/2} < \infty$
(Exercise 1).

### Example 1.3 (Brownian motion as a random function)
Standard **Brownian motion** $W = \{W(t) : t\in[0,1]\}$ has $W(0)=0$, independent
increments, and $W(t)-W(s) \sim \mathcal N(0, t-s)$. It is a random element of
$L^2[0,1]$, and it is second-order:
$$
\mathbb{E}\|W\|^2 = \int_0^1 \mathbb{E}\,W(t)^2\,dt = \int_0^1 t\,dt = \tfrac12 < \infty .
$$
We will see its mean is $0$ and its covariance kernel is $\min(s,t)$ — the kernel
of Chapters 6–8. $\square$

### Example 1.4 (a finite random function)
Take orthonormal $\varphi_1,\dots,\varphi_m \in H$ and independent scalar random
variables $Z_1,\dots,Z_m$ with $\mathbb{E}Z_k = 0$, $\operatorname{Var}(Z_k) =
\sigma_k^2$. Then $X = \sum_{k=1}^m Z_k\varphi_k$ is a second-order random function
($\mathbb{E}\|X\|^2 = \sum_k \sigma_k^2 < \infty$). This is a *finite Karhunen–
Loève* model; the general case (Chapter 10) lets $m = \infty$. $\square$

> **Exercise 1 (\*necessary).** Show $\mathbb{E}\|X\|^2 < \infty$ implies $\mathbb{E}\|X\| <
> \infty$ and $X \in H$ a.s. (Hint: Cauchy–Schwarz / Jensen for the first;
> $\|X\|^2 < \infty$ a.s. for the second.)

---

## 2. The mean function

### Definition 2.1 (mean element)
The **mean** of a second-order random function $X$ is the unique element $\mu =
\mathbb{E}X \in H$ satisfying
$$
\langle \mu, h\rangle = \mathbb{E}\,\langle X, h\rangle \qquad \text{for all } h \in H .
$$

### Proposition 2.2 (existence; pointwise form)
The mean exists, is unique, and satisfies $\|\mu\| \le \mathbb{E}\|X\|$ and
$\mu(t) = \mathbb{E}\,X(t)$ for a.e. $t$.

*Proof.* The map $\ell(h) = \mathbb{E}\langle X, h\rangle$ is linear and bounded:
$|\ell(h)| \le \mathbb{E}|\langle X,h\rangle| \le \mathbb{E}(\|X\|\,\|h\|) =
(\mathbb{E}\|X\|)\,\|h\|$, using $\mathbb{E}\|X\| < \infty$. By the Riesz
representation theorem (Theorem 4.1 of Ch. 6) there is a unique $\mu \in H$ with
$\ell(h) = \langle \mu, h\rangle$, and $\|\mu\| = \|\ell\| \le \mathbb{E}\|X\|$. For
the pointwise form, Fubini (Ch. 5, Facts 4.5; justified by
$\mathbb{E}\int|X(t)h(t)|\,dt \le
\mathbb{E}(\|X\|\|h\|) < \infty$) gives $\langle\mu,h\rangle = \mathbb{E}\int X(t)
h(t)\,dt = \int \mathbb{E}[X(t)]\,h(t)\,dt$ for all $h$. The function $t \mapsto
\mathbb{E}X(t)$ lies in $H$ (by Jensen, $\int (\mathbb{E}X(t))^2\,dt \le \int
\mathbb{E}[X(t)^2]\,dt = \mathbb{E}\|X\|^2 < \infty$), so $\mu - \mathbb{E}X(\cdot)
\in H$ is orthogonal to every $h \in H$ — in particular to itself — giving
$\mu = \mathbb{E}X(\cdot)$ in $H$, i.e. $\mu(t) = \mathbb{E}X(t)$
a.e. $\blacksquare$

> **Reading.** The mean function is exactly what you would draw: the pointwise
> average curve $\mu(t) = \mathbb{E}X(t)$. The abstract definition via Riesz is the
> price of working in $L^2$, where "pointwise" is delicate — but it pays off by
> placing $\mu$ in $H$ with all the geometry of Part I, e.g. $\mu = \mathbb{E}X$ is
> the projection-of-the-mean facts of Chapter 3 writ probabilistic. As in Chapter 3
> (Example 5.5), **the mean is the natural center**; we routinely *center* the data,
> $X^c = X - \mu$, so that $\mathbb{E}X^c = 0$.

> **Exercise 2.** Verify the Fubini step in Proposition 2.2 and conclude $\mu(t) =
> \mathbb{E}X(t)$. For Brownian motion, deduce $\mu \equiv 0$.

From now on, unless stated otherwise, $X$ is centered ($\mu = 0$); for general $X$,
replace $X$ by $X - \mu$ everywhere.

---

## 3. The covariance operator

### Definition 3.1 (covariance operator and kernel)
For a centered second-order random function $X$, the **covariance operator**
$\mathcal C : H \to H$ is defined by
$$
\langle \mathcal C h, g\rangle = \mathbb{E}\big[\langle X, h\rangle\,\langle X, g\rangle\big]
= \operatorname{Cov}\big(\langle X,h\rangle,\, \langle X,g\rangle\big),
\qquad h,g \in H,
$$
and the **covariance kernel** is $c(s,t) = \operatorname{Cov}(X(s), X(t)) =
\mathbb{E}[X(s)X(t)]$.

### Theorem 3.2 ($\mathcal C$ is the integral operator with kernel $c$)
$\mathcal C$ is the Hilbert–Schmidt integral operator with kernel $c$:
$$
(\mathcal C h)(s) = \int_0^1 c(s,t)\, h(t)\, dt .
$$

*Proof.* Using $\langle X,h\rangle = \int X(t)h(t)\,dt$ and Fubini (Ch. 5, Facts
4.5 — applicable because two Cauchy–Schwarz steps bound the triple absolute
integral: $\mathbb{E}|X(s)X(t)| \le \sigma(s)\sigma(t)$ with $\sigma(t) :=
(\mathbb{E}X(t)^2)^{1/2}$, and $\iint \sigma(s)\sigma(t)|h(t)||g(s)| \le
\mathbb{E}\|X\|^2\,\|h\|\,\|g\| < \infty$),
$$
\langle \mathcal C h, g\rangle = \mathbb{E}\Big[\int X(t)h(t)\,dt \int X(s)g(s)\,ds\Big]
= \iint \mathbb{E}[X(s)X(t)]\,h(t)g(s)\,dt\,ds
= \int g(s)\Big(\int c(s,t)h(t)\,dt\Big)ds,
$$
which is $\langle T_c h, g\rangle$ for the integral operator $T_c$. As this holds
for all $g$, $\mathcal C = T_c$. Since $c \in L^2([0,1]^2)$ (Exercise 4), $T_c$ is
Hilbert–Schmidt (Theorem 7.2 of Ch. 6). $\blacksquare$

### Theorem 3.3 (self-adjoint and positive)
$\mathcal C$ is self-adjoint and positive. Moreover, for every $h$,
$$
\langle \mathcal C h, h\rangle = \operatorname{Var}\big(\langle X, h\rangle\big) \ge 0 .
$$

*Proof.* The kernel is symmetric, $c(s,t) = \mathbb{E}[X(s)X(t)] = c(t,s)$, so
$\mathcal C = T_c$ is self-adjoint (Example 5.3 of Ch. 6). Positivity is the
displayed identity: $\langle \mathcal C h, h\rangle = \mathbb{E}[\langle X,h
\rangle^2] = \operatorname{Var}(\langle X,h\rangle) \ge 0$ (variance, since $\langle
X,h\rangle$ has mean $\langle\mu,h\rangle = 0$). $\blacksquare$

> **Reading (the statistical meaning of the spectrum).** The identity $\langle
> \mathcal C h, h\rangle = \operatorname{Var}\langle X, h\rangle$ is the heart of
> functional PCA. Read $\langle X, h\rangle$ as "the value of the linear feature
> $h$ on the random curve" — a weighted average, a contrast, a score. Then $\langle
> \mathcal C h, h\rangle$ is the **variance of that feature**. By the Rayleigh
> characterization (Theorem 5.1 of Ch. 7), the top eigenfunction $e_1$ of $\mathcal
> C$ **maximizes $\operatorname{Var}\langle X, h\rangle$ over unit $h$** — it is the
> direction in function space along which the data vary most. That is exactly the
> defining property of the first principal component. Chapter 10 makes this
> official.

> **Exercise 3.** Prove directly from Definition 3.1 that $\mathcal C$ is
> self-adjoint and positive, and verify $\langle\mathcal C h, h\rangle =
> \operatorname{Var}\langle X, h\rangle$.

### Theorem 3.4 (trace-class; trace = total variance)
$\mathcal C$ has finite trace, and
$$
\operatorname{tr}\mathcal C := \sum_k \langle \mathcal C e_k, e_k\rangle
= \mathbb{E}\|X\|^2 = \int_0^1 c(t,t)\,dt = \int_0^1 \operatorname{Var}(X(t))\,dt ,
$$
for any orthonormal basis $(e_k)$ — the **total variance** of $X$. In particular
$\mathcal C$ is Hilbert–Schmidt, hence **compact**.

*Proof.* For an orthonormal basis $(e_k)$, $\langle \mathcal C e_k, e_k\rangle =
\mathbb{E}[\langle X, e_k\rangle^2]$, so by Tonelli and Parseval,
$$
\sum_k \langle \mathcal C e_k, e_k\rangle = \mathbb{E}\sum_k \langle X, e_k\rangle^2
= \mathbb{E}\|X\|^2 < \infty .
$$
The pointwise form $\mathbb{E}\|X\|^2 = \int_0^1 \mathbb{E}[X(t)^2]\,dt = \int_0^1
c(t,t)\,dt$ is Definition 1.2. Finite trace implies $\sum_k \lambda_k < \infty$
(eigenvalues are $\langle\mathcal C e_k,e_k\rangle$ in the eigenbasis), so
$\sum_k\lambda_k^2 \le (\sum_k\lambda_k)^2 < \infty$, i.e. $\mathcal C$ is
Hilbert–Schmidt; by Theorem 1.8 of Chapter 7 it is compact. $\blacksquare$

> **Reading (the linchpin of Part II).** Collecting Theorems 3.2–3.4: the
> covariance operator is **compact, positive, self-adjoint, trace-class**, with
> trace equal to the total variance $\mathbb{E}\|X - \mu\|^2$. This is *precisely*
> the hypothesis of the spectral theorem (Chapter 7, Theorem 4.1). Therefore
> $\mathcal C$ has an orthonormal basis of eigenfunctions $e_k$ with eigenvalues
> $\lambda_1 \ge \lambda_2 \ge \cdots \ge 0$ summing to the total variance. Chapter
> 10 names the $e_k$ the **principal component functions** and the $\lambda_k$ the
> **component variances** — and that is functional PCA. Every property we needed was
> earned in Part I; here we only had to recognize the covariance operator as a
> member of the right class.

### Example 3.5 (Brownian covariance, again)
For Brownian motion, $c(s,t) = \operatorname{Cov}(W(s), W(t)) = \min(s,t)$ (since
for $s \le t$, $\operatorname{Cov}(W(s),W(t)) = \operatorname{Var}(W(s)) +
\operatorname{Cov}(W(s), W(t)-W(s)) = s + 0$). So the covariance operator is the
$\min(s,t)$ operator of Chapters 6–8. Its trace is $\int_0^1 \min(t,t)\,dt =
\int_0^1 t\,dt = \tfrac12 = \mathbb{E}\|W\|^2$ (Example 1.3), and its eigenpairs are
$\lambda_k = ((k-\tfrac12)\pi)^{-2}$, $e_k = \sqrt2\sin((k-\tfrac12)\pi t)$
(Chapter 7, Example 6.1). The principal components of Brownian motion are sine
waves, with variances $\lambda_k$ decaying like $k^{-2}$. $\square$

> **Exercise 4 (\*necessary).** Show $c \in L^2([0,1]^2)$ under $\mathbb{E}\|X\|^2 < \infty$, so
> that $\mathcal C$ is Hilbert–Schmidt. (Hint: by Cauchy–Schwarz, $c(s,t)^2 \le
> c(s,s)c(t,t)$, so $\iint c^2 \le (\int c(t,t)\,dt)^2 = (\mathbb{E}\|X\|^2)^2$.)
>
> **Exercise 5.** For the finite random function $X = \sum_{k=1}^m Z_k\varphi_k$
> (Example 1.4, independent $Z_k$, $\operatorname{Var}Z_k = \sigma_k^2$), show
> $\mathcal C = \sum_k \sigma_k^2\langle\cdot,\varphi_k\rangle\varphi_k$: the
> $\varphi_k$ are eigenfunctions with eigenvalues $\sigma_k^2$. So a finite KL model
> *is* its own principal component decomposition.

---

## 4. Mercer's theorem for the covariance

When the kernel $c$ is continuous (true for many processes, including Brownian
motion), Mercer's theorem (Chapter 8, Theorem 5.1) makes the eigenstructure
explicit and exhibits the decomposition of total variance.

### Theorem 4.1 (Mercer decomposition of the covariance)
If $c$ is continuous, then with the eigenpairs $(\lambda_k, e_k)$ of $\mathcal C$
($\lambda_k \ge 0$, $\lambda_k \downarrow 0$, $(e_k)$ orthonormal),
$$
c(s,t) = \sum_k \lambda_k\, e_k(s)\, e_k(t) \quad(\text{uniformly}), \qquad
\sum_k \lambda_k = \int_0^1 c(t,t)\,dt = \mathbb{E}\|X\|^2 .
$$

*Proof.* This is Mercer's theorem applied to the continuous positive-definite kernel
$c$, together with the trace identity of Theorem 3.4. $\blacksquare$

> **Reading.** The total variance $\mathbb{E}\|X\|^2 = \sum_k \lambda_k$ splits into
> a sum of nonnegative pieces $\lambda_k$, one per principal component. The ratio
> $\lambda_k / \sum_j \lambda_j$ is the **fraction of total variance explained** by
> the $k$-th component — the quantity reported in every PCA. Because $\lambda_k \to
> 0$, a few components usually capture most of the variance, which is why functional
> data, though infinite-dimensional, are effectively low-dimensional. This is the
> precise sense in which "curves have few degrees of freedom."

> **Exercise 6 (\*necessary).** For Brownian motion ($\lambda_k = ((k-\tfrac12)\pi)^{-2}$, total
> variance $\tfrac12$), show the first principal component explains $8/\pi^2 \approx
> 81\%$ of the total variance, and find how many components are needed to reach
> $95\%$.

---

## 5. Estimation: sample mean, sample covariance, and the law of large numbers

In practice we observe $X_1, \dots, X_n$, modeled as independent copies of $X$
(i.i.d. random functions). We estimate $\mu$ and $\mathcal C$ by their empirical
versions and ask whether the estimates converge — the functional law of large
numbers.

### Definition 5.1 (empirical mean and covariance)
$$
\bar X_n = \frac1n\sum_{i=1}^n X_i \in H, \qquad
\widehat{\mathcal C}_n = \frac1n\sum_{i=1}^n \langle X_i - \bar X_n,\ \cdot\ \rangle\,(X_i - \bar X_n),
$$
so $\widehat{\mathcal C}_n h = \frac1n\sum_i \langle X_i - \bar X_n, h\rangle(X_i -
\bar X_n)$, with empirical kernel $\hat c_n(s,t) = \frac1n\sum_i (X_i(s) - \bar
X_n(s))(X_i(t) - \bar X_n(t))$.

> **Exercise 7 (\*necessary).** Show $\widehat{\mathcal C}_n$ is positive, self-adjoint, and of
> finite rank $\le n-1$. (Hint: its range lies in $\operatorname{span}\{X_i - \bar
> X_n\}$, and $\sum_i (X_i - \bar X_n) = 0$.)

### Theorem 5.2 (law of large numbers for the mean)
If $X_1, X_2, \dots$ are i.i.d. second-order with mean $\mu$, then
$$
\mathbb{E}\,\|\bar X_n - \mu\|^2 = \frac1n\,\mathbb{E}\|X - \mu\|^2 \to 0 ,
$$
so $\bar X_n \to \mu$ in mean square (and, by the strong law in Hilbert space,
almost surely).

*Proof.* Let $Y_i = X_i - \mu$, so $\mathbb{E}Y_i = 0$ and the $Y_i$ are i.i.d. with
$\mathbb{E}\|Y_i\|^2 = \mathbb{E}\|X-\mu\|^2$. Then $\bar X_n - \mu = \frac1n\sum_i
Y_i$, and
$$
\mathbb{E}\Big\|\frac1n\sum_i Y_i\Big\|^2 = \frac1{n^2}\sum_{i,j}\mathbb{E}\langle
Y_i, Y_j\rangle = \frac1{n^2}\sum_i \mathbb{E}\|Y_i\|^2 = \frac1n\,\mathbb{E}\|X-\mu\|^2,
$$
because for $i \ne j$, independence and mean-zero give $\mathbb{E}\langle Y_i,Y_j
\rangle = 0$ (computed coordinatewise in an orthonormal basis:
$\mathbb{E}[Y_{i,k}Y_{j,k}] = \mathbb{E}Y_{i,k}\,\mathbb{E}Y_{j,k} = 0$; the
sum–expectation interchange is justified in Exercise 8). The
right side $\to 0$. The almost-sure statement is the strong law of large numbers
for i.i.d. integrable random elements of a separable Hilbert space (cited).
$\blacksquare$

### Theorem 5.3 (consistency of the sample covariance)
If $\mathbb{E}\|X\|^4 < \infty$ and $X_i$ are i.i.d., then $\widehat{\mathcal C}_n
\to \mathcal C$ in Hilbert–Schmidt norm (hence in operator norm) as $n\to\infty$,
in probability and almost surely.

*Proof.* We need to show $\|\widehat{\mathcal C}_n - \mathcal C\|_{\mathrm{HS}}
\to 0$. Throughout we identify the integral operators $\widehat{\mathcal C}_n$
and $\mathcal C$ with their kernels in $L^2([0,1]^2)$, isometrically (Theorem
7.2 of Ch. 6); Hilbert–Schmidt convergence is $L^2([0,1]^2)$-convergence of
kernels.

*Step 1 (an algebraic identity).* Put $U_i := X_i - \mu$ and $\bar U := \bar X_n
- \mu = \frac1n\sum_i U_i$. Since $X_i - \bar X_n = U_i - \bar U$, expanding the
empirical kernel and summing ($\frac1n\sum_i U_i = \bar U$),
$$
\hat c_n(s,t) = \frac1n\sum_{i=1}^n U_i(s)U_i(t)\;-\;\bar U(s)\bar U(t) .
$$

*Step 2 (law of large numbers for the leading term).* Let $Y_i(s,t) :=
U_i(s)U_i(t)$. Each $Y_i$ is a random element of the separable Hilbert space
$L^2([0,1]^2)$ (its pairings with the product basis of Ch. 6, Theorem 7.2, are
products of pairings of $U_i$, hence measurable), the $Y_i$ are i.i.d., and
$$
\mathbb{E}\|Y_i\|^2_{L^2([0,1]^2)}
= \mathbb{E}\iint U_i(s)^2 U_i(t)^2\,ds\,dt = \mathbb{E}\|U_i\|^4 < \infty ,
$$
by Tonelli, and finite because $\|U_i\|^4 = \|X_i - \mu\|^4 \le (\|X_i\| +
\|\mu\|)^4 \le 8(\|X_i\|^4 + \|\mu\|^4)$ (convexity of $r \mapsto r^4$) with
$\mathbb{E}\|X\|^4 < \infty$. The mean element of $Y_i$ is the covariance kernel
$c$: for every $g \in L^2([0,1]^2)$, Fubini (justified by $\mathbb{E}\iint
|Y_i g| \le \mathbb{E}\big[\|Y_i\|\,\|g\|\big] < \infty$) gives
$\mathbb{E}\langle Y_i, g\rangle = \iint \mathbb{E}[U_i(s)U_i(t)]\,g(s,t)
= \langle c, g\rangle$. Now the proof of Theorem 5.2 used nothing about
$H = L^2[0,1]$ beyond its being a separable Hilbert space, so it applies
verbatim in $L^2([0,1]^2)$:
$$
\mathbb{E}\,\Big\|\frac1n\sum_i Y_i - c\Big\|^2 = \frac1n\,\mathbb{E}\|Y_1 -
c\|^2 \to 0 ,
$$
where $\mathbb{E}\|Y_1 - c\|^2 \le \mathbb{E}\|Y_1\|^2 < \infty$ (expanding the
square, $\mathbb{E}\|Y_1 - c\|^2 = \mathbb{E}\|Y_1\|^2 - \|c\|^2$).

*Step 3 (the centering term is negligible).* The kernel $\bar U(s)\bar U(t)$ has
$L^2([0,1]^2)$-norm $\|\bar U\|^2$ (Tonelli: $\iint \bar U(s)^2\bar U(t)^2 =
\|\bar U\|^4$), and $\mathbb{E}\|\bar U\|^2 = \frac1n\mathbb{E}\|X - \mu\|^2 \to
0$ by Theorem 5.2.

*Conclusion.* By Steps 1–3 and the triangle inequality,
$$
\mathbb{E}\,\|\hat c_n - c\|_{L^2([0,1]^2)}
\le \Big(\mathbb{E}\,\Big\|\tfrac1n\textstyle\sum_i Y_i - c\Big\|^2\Big)^{1/2}
+ \mathbb{E}\,\|\bar U\|^2 \to 0 ,
$$
using Cauchy–Schwarz on the first term. Convergence of the mean of the
nonnegative variable $\|\hat c_n - c\|$ to $0$ gives convergence in probability
(Markov's inequality). The almost-sure statement follows from the same
decomposition and the strong law of large numbers for i.i.d. integrable random
elements of a separable Hilbert space — the one probabilistic import of this
chapter, cited already in Theorem 5.2 — applied to the $Y_i$ in $L^2([0,1]^2)$
and to the $U_i$ in $H$. $\blacksquare$

> **In practice (why FDA is consistent).** Theorems 5.2–5.3 are the inferential
> backbone: from a finite sample of curves we can estimate the mean function and
> the covariance operator, and the estimates converge to the truth as the sample
> grows. Because the eigenstructure depends continuously on the operator
> (perturbation theory — made precise in Theorem 4.2 of Chapter 10), it follows
> that the **empirical
> eigenfunctions and eigenvalues converge to the population ones** — so estimated
> functional principal components are consistent. The pictures a practitioner makes
> (mean curve, PC curves, scree plot) estimate genuine population quantities.

> **Exercise 8 (\*necessary).** Prove the cross-term identity $\mathbb{E}\langle Y_i, Y_j\rangle =
> 0$ for $i \ne j$ used in Theorem 5.2, and conclude $\mathbb{E}\|\bar X_n - \mu\|^2
> = \tfrac1n\mathbb{E}\|X-\mu\|^2$.
>
> **Exercise 9.** (Bias of the plug-in covariance.) Show that the version using
> $\bar X_n$ satisfies $\mathbb{E}\,\widehat{\mathcal C}_n = \frac{n-1}{n}\mathcal
> C$, so dividing by $n-1$ instead of $n$ gives an unbiased estimator — the
> functional analogue of Bessel's correction. (Hint: expand $X_i - \bar X_n =
> (X_i-\mu) - (\bar X_n - \mu)$ and use Theorem 5.2.)

---

## 6. Gaussian random functions

The most important model specifies the distribution entirely through $\mu$ and
$\mathcal C$.

### Definition 6.1 (Gaussian random function)
$X$ is **Gaussian** if $\langle X, h\rangle$ is a (real) Gaussian random variable
for every $h \in H$.

### Proposition 6.2 (a Gaussian is determined by its mean and covariance)
The distribution of a Gaussian random function is determined by $(\mu, \mathcal
C)$: $\langle X, h\rangle \sim \mathcal N(\langle\mu,h\rangle,\ \langle\mathcal C
h, h\rangle)$, and joint distributions of $(\langle X,h_1\rangle, \dots, \langle
X,h_m\rangle)$ are multivariate normal with the corresponding means and
covariances $\langle\mathcal C h_i, h_j\rangle$.

*Proof.* A Gaussian random variable is determined by its mean and variance, here
$\mathbb{E}\langle X,h\rangle = \langle\mu,h\rangle$ and $\operatorname{Var}\langle
X,h\rangle = \langle\mathcal C h,h\rangle$ (Theorem 3.3); jointly, any linear
combination $\sum_i a_i\langle X,h_i\rangle = \langle X, \sum_i a_ih_i\rangle$ is
Gaussian, which is the definition of joint normality. $\blacksquare$

### Example 6.3 (Brownian motion is Gaussian)
Brownian motion is Gaussian with $\mu = 0$ and $\mathcal C$ the $\min(s,t)$
operator. By the spectral decomposition (Example 3.5) and the Karhunen–Loève
theorem (Theorem 1.3 of Ch. 10; the Brownian case is worked as Example 5.1 there),
it admits the representation
$$
W(t) = \sum_{k=1}^\infty \sqrt{\lambda_k}\,Z_k\, e_k(t)
= \sum_{k=1}^\infty \frac{\sqrt2\,\sin\big((k-\tfrac12)\pi t\big)}{(k-\tfrac12)\pi}\,Z_k,
\qquad Z_k \overset{\text{iid}}{\sim} \mathcal N(0,1),
$$
its principal components being independent scaled sine waves. $\square$

> **Reading.** For Gaussian data, second-order information is *all* the
> information — mean and covariance determine everything. This is why functional
> PCA, which captures exactly $(\mu, \mathcal C)$, is not merely a summary but a
> *complete* model in the Gaussian case, and why the Karhunen–Loève expansion (next
> chapter) turns a Gaussian process into a sequence of independent Gaussian
> coordinates $Z_k$ — the cleanest possible coordinates for inference.

> **Exercise 10.** Show the sum of two independent Gaussian random functions is
> Gaussian with mean $\mu_1 + \mu_2$ and covariance operator $\mathcal C_1 +
> \mathcal C_2$.

---

## 7. What we built, and the bridge to Chapter 10

We made a random function a first-class statistical object:

- a **random element** of $H = L^2[0,1]$, second-order when $\mathbb{E}\|X\|^2 <
  \infty$ (§1);
- the **mean function** $\mu = \mathbb{E}X$, with $\mu(t) = \mathbb{E}X(t)$ (§2);
- the **covariance operator** $\mathcal C$, the integral operator with kernel
  $c(s,t) = \operatorname{Cov}(X(s),X(t))$ (Theorem 3.2), which is **compact,
  positive, self-adjoint, and trace-class**, with $\langle\mathcal C h,h\rangle =
  \operatorname{Var}\langle X,h\rangle$ and $\operatorname{tr}\mathcal C =
  \mathbb{E}\|X-\mu\|^2$ (Theorems 3.3–3.4) — exactly the spectral theorem's
  hypotheses;
- the **Mercer decomposition** of $c$ and the splitting of total variance into
  component variances $\lambda_k$ (§4);
- the **laws of large numbers** making $\bar X_n \to \mu$ and $\widehat{\mathcal
  C}_n \to \mathcal C$ (§5), so the population objects are estimable;
- the **Gaussian** model, determined entirely by $(\mu, \mathcal C)$ (§6).

**The diagonalization awaits.** We have shown $\mathcal C$ is precisely the kind of
operator Chapter 7 diagonalizes, but we have not yet *used* the eigen-decomposition
to represent the random function itself. Chapter 10 does exactly this: the
**Karhunen–Loève expansion**
$$
X = \mu + \sum_k \sqrt{\lambda_k}\,\xi_k\, e_k, \qquad \xi_k = \tfrac{1}{\sqrt{\lambda_k}}\langle X-\mu, e_k\rangle,
$$
writes the random function in the eigenbasis of its own covariance, with
uncorrelated, unit-variance scores $\xi_k$. This is **functional principal
component analysis**: the optimal orthonormal coordinates for functional data, in
which the spectral theorem of Part I becomes the workhorse of Part II. The Brownian
example we have carried since Chapter 6 will be its first complete instance.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** By the Cauchy–Schwarz (or Jensen) inequality for expectation,
$\mathbb{E}\|X\| = \mathbb{E}(\|X\|^2)^{1/2} \le (\mathbb{E}\|X\|^2)^{1/2} <
\infty$. And $\mathbb{E}\|X\|^2 < \infty$ forces $\|X\|^2 < \infty$ a.s. (an
integrable nonnegative random variable is finite a.s.), i.e. $X \in L^2 = H$ a.s.
$\blacksquare$

**Exercise 2.** $\mathbb{E}\int_0^1 |X(t)h(t)|\,dt \le \mathbb{E}(\|X\|\,\|h\|) =
\|h\|\,\mathbb{E}\|X\| < \infty$, so Fubini applies: $\langle\mu,h\rangle =
\mathbb{E}\langle X,h\rangle = \mathbb{E}\int X(t)h(t)\,dt = \int \mathbb{E}[X(t)]
h(t)\,dt$. Since this holds for all $h$, $\mu(t) = \mathbb{E}X(t)$ a.e. For Brownian
motion $\mathbb{E}W(t) = 0$ for all $t$, so $\mu \equiv 0$. $\blacksquare$

**Exercise 3.** *Self-adjoint:* $\langle\mathcal C h, g\rangle = \mathbb{E}[\langle
X,h\rangle\langle X,g\rangle]$ is symmetric in $h, g$, so $\langle\mathcal C h, g
\rangle = \langle\mathcal C g, h\rangle = \langle h, \mathcal C g\rangle$ (real
scalars). *Positive:* $\langle\mathcal C h, h\rangle = \mathbb{E}[\langle X,h
\rangle^2] \ge 0$, and since $\mathbb{E}\langle X,h\rangle = \langle\mu,h\rangle =
0$ (centered), this equals $\operatorname{Var}\langle X,h\rangle$. $\blacksquare$

**Exercise 4.** By Cauchy–Schwarz applied to the random variables $X(s), X(t)$
(centered), $c(s,t)^2 = \operatorname{Cov}(X(s),X(t))^2 \le \operatorname{Var}(X(s))
\operatorname{Var}(X(t)) = c(s,s)c(t,t)$. Hence $\iint c(s,t)^2\,ds\,dt \le \iint
c(s,s)c(t,t)\,ds\,dt = (\int c(t,t)\,dt)^2 = (\mathbb{E}\|X\|^2)^2 < \infty$, so
$c \in L^2([0,1]^2)$ and $\mathcal C = T_c$ is Hilbert–Schmidt. $\blacksquare$

**Exercise 5.** With $X = \sum_k Z_k\varphi_k$ (orthonormal $\varphi_k$, independent
mean-zero $Z_k$), $\langle X, h\rangle = \sum_k Z_k\langle\varphi_k,h\rangle$, so
$\langle\mathcal C h, g\rangle = \mathbb{E}[\langle X,h\rangle\langle X,g\rangle] =
\sum_{k,l}\mathbb{E}[Z_kZ_l]\langle\varphi_k,h\rangle\langle\varphi_l,g\rangle =
\sum_k \sigma_k^2\langle\varphi_k,h\rangle\langle\varphi_k,g\rangle$ (independence
kills $k\ne l$). Thus $\mathcal C h = \sum_k\sigma_k^2\langle h,\varphi_k\rangle
\varphi_k$: eigenfunctions $\varphi_k$, eigenvalues $\sigma_k^2$. $\blacksquare$

**Exercise 6.** Each component's variance fraction is $\lambda_k/\sum_j\lambda_j =
\frac{((k-\frac12)\pi)^{-2}}{1/2} = \frac{2}{(k-\frac12)^2\pi^2}$. For $k=1$:
$\frac{2}{(1/2)^2\pi^2} = \frac{8}{\pi^2} \approx 0.811$ — the first PC alone
explains about $81\%$. Cumulating: $k=2$ adds $\frac{2}{(3/2)^2\pi^2}\approx0.090$
(cum. $\approx 0.901$), $k=3$ adds $\approx0.032$ ($\approx0.933$), $k=4$ adds
$\approx0.017$ ($\approx0.9496$ — just short), $k=5$ adds $\approx0.010$
($\approx0.960$). So **5 components** are needed to reach $95\%$ — curves drawn from Brownian motion are
effectively low-dimensional. $\blacksquare$

**Exercise 7.** *Self-adjoint and positive:* $\langle\widehat{\mathcal C}_n h, g
\rangle = \frac1n\sum_i\langle X_i-\bar X_n,h\rangle\langle X_i-\bar X_n,g\rangle$
is symmetric in $h,g$, and $\langle\widehat{\mathcal C}_n h,h\rangle = \frac1n
\sum_i\langle X_i-\bar X_n,h\rangle^2 \ge 0$. *Finite rank:* $\widehat{\mathcal
C}_n h = \frac1n\sum_i\langle X_i-\bar X_n,h\rangle(X_i-\bar X_n) \in
\operatorname{span}\{X_i-\bar X_n\}$, of dimension $\le n$; and since $\sum_i(X_i -
\bar X_n) = 0$ the centered vectors satisfy one linear relation, so the rank is
$\le n-1$. $\blacksquare$

**Exercise 8.** For $i \ne j$, $Y_i = X_i - \mu$ and $Y_j$ are independent with mean
$0$; in coordinates $\langle Y_i, Y_j\rangle = \sum_k Y_{i,k}Y_{j,k}$ with $Y_{i,k}
= \langle Y_i, e_k\rangle$, and $\mathbb{E}[Y_{i,k}Y_{j,k}] =
\mathbb{E}Y_{i,k}\,\mathbb{E}Y_{j,k} = 0$ (functions of independent random elements
are independent). The interchange $\mathbb{E}\sum_k = \sum_k\mathbb{E}$ is licensed
by Fubini for series (Ch. 5, Facts 4.5), since $\sum_k \mathbb{E}|Y_{i,k}Y_{j,k}|
\le \mathbb{E}\sum_k|Y_{i,k}||Y_{j,k}| \le \mathbb{E}\big[\|Y_i\|\|Y_j\|\big] < \infty$
(Cauchy–Schwarz in $\ell^2$, then in $L^2(\mathbb P)$). So
$\mathbb{E}\langle Y_i,Y_j\rangle = 0$. Then $\mathbb{E}\|\frac1n\sum_i Y_i\|^2 =
\frac1{n^2}\sum_{i,j}\mathbb{E}\langle Y_i,Y_j\rangle = \frac1{n^2}\sum_i
\mathbb{E}\|Y_i\|^2 = \frac1n\mathbb{E}\|X-\mu\|^2$. $\blacksquare$

**Exercise 9.** Write $U_i = X_i - \mu$ (mean $0$, covariance $\mathcal C$) and
$\bar U = \bar X_n - \mu = \frac1n\sum_i U_i$. Then $X_i - \bar X_n = U_i - \bar U$,
so $\widehat{\mathcal C}_n = \frac1n\sum_i \langle U_i - \bar U,\cdot\rangle(U_i -
\bar U)$. Taking expectations of $\langle\widehat{\mathcal C}_n h, h\rangle =
\frac1n\sum_i\langle U_i - \bar U, h\rangle^2$ and using $\mathbb{E}\langle U_i,h
\rangle^2 = \langle\mathcal C h,h\rangle$, $\mathbb{E}\langle\bar U,h\rangle^2 =
\frac1n\langle\mathcal C h,h\rangle$ (Theorem 5.2), and $\mathbb{E}[\langle U_i,h
\rangle\langle\bar U,h\rangle] = \frac1n\langle\mathcal C h,h\rangle$, one gets
$\mathbb{E}\langle\widehat{\mathcal C}_n h,h\rangle = (1 - \tfrac1n)\langle\mathcal
C h,h\rangle$. Hence $\mathbb{E}\widehat{\mathcal C}_n = \frac{n-1}{n}\mathcal C$,
and the divisor $n-1$ removes the bias. $\blacksquare$

**Exercise 10.** Let $X = X_1 + X_2$ with $X_1, X_2$ independent Gaussian. For any
$h$, $\langle X,h\rangle = \langle X_1,h\rangle + \langle X_2,h\rangle$ is a sum of
independent Gaussians, hence Gaussian; so $X$ is Gaussian. Its mean is $\mathbb{E}
\langle X,h\rangle = \langle\mu_1+\mu_2,h\rangle$ and its covariance $\langle
\mathcal C h,h\rangle = \operatorname{Var}\langle X,h\rangle = \operatorname{Var}
\langle X_1,h\rangle + \operatorname{Var}\langle X_2,h\rangle = \langle(\mathcal
C_1+\mathcal C_2)h,h\rangle$ (independence), so $\mathcal C = \mathcal C_1 +
\mathcal C_2$. $\blacksquare$

---

← [Chapter 8: Reproducing kernel Hilbert spaces](08_rkhs.md) · [README](README.md) · → [Chapter 10: Karhunen–Loève expansion & functional PCA](10_karhunen_loeve_fpca.md)
