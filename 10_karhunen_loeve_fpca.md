# Chapter 10 — The Karhunen–Loève Expansion and Functional PCA

*Here the spectral theorem of Part I becomes the workhorse of statistics. Chapter 9
showed the covariance operator $\mathcal C$ is compact, positive, self-adjoint, and
trace-class — diagonalizable into eigenfunctions $e_k$ with eigenvalues
$\lambda_k$. This chapter pushes the diagonalization into the random function
itself: every second-order random function expands as $X = \mu + \sum_k
\sqrt{\lambda_k}\,\xi_k\,e_k$, a fixed orthonormal basis of eigenfunctions weighted
by **uncorrelated** random scores. This is the **Karhunen–Loève expansion**, and it
is **optimal**: no other orthonormal basis represents the data as well in fewer
dimensions. That optimality is **functional principal component analysis** — the
single most used method in FDA. We also meet the example that breaks it: a mere
time-shift inflates the number of components without bound, which is why Part III
must rebuild the geometry.*

**Prerequisites.** [Chapter 7](07_compact_spectral.md) (spectral theorem,
Rayleigh/min–max, optimal truncation), [Chapter 9](09_random_functions.md) (mean,
covariance operator, $\langle\mathcal C h,h\rangle = \operatorname{Var}\langle
X,h\rangle$, trace $=$ total variance, estimation).

> **The spine of the chapter.** The **KL theorem** (Theorem 1.3): $X = \mu +
> \sum_k \xi_k e_k$ with uncorrelated scores $\xi_k = \langle X-\mu, e_k\rangle$ of
> variance $\lambda_k$, the truncation error being exactly the tail $\sum_{k>K}
> \lambda_k$. The **optimality theorem** (Theorem 2.2): the eigenfunctions are the
> *best* orthonormal basis for $K$-dimensional approximation — equivalently the
> directions of maximal variance — which is the definition of PCA. Everything else
> is interpretation, estimation, and the cautionary time-shift example (§7).

---

## 0. Orientation

Multivariate PCA diagonalizes the covariance matrix $\Sigma$ of a random vector and
re-expresses the data in the eigenvector basis, where coordinates are uncorrelated
and ordered by variance; keeping the top few is optimal dimension reduction. We now
do exactly this for a random function, with $\Sigma$ replaced by the covariance
operator $\mathcal C$. The eigenvectors become **eigenfunctions** (principal
component *curves*), the variances become eigenvalues $\lambda_k$, and the data
points become **scores** $\xi_k$. The result is both a *representation* of the
random function (the KL expansion) and a *method* (functional PCA). Because
$L^2[0,1] \cong \ell^2$ (Chapter 4), this is genuinely PCA — only the coordinates
are functions.

Throughout, $X$ is second-order with mean $\mu$ and covariance operator $\mathcal
C$, whose eigenpairs (Chapter 7 applied via Chapter 9) are $(\lambda_k, e_k)$ with
$\lambda_1 \ge \lambda_2 \ge \cdots \ge 0$, $\sum_k \lambda_k = \mathbb{E}\|X -
\mu\|^2 < \infty$, and $(e_k)$ orthonormal.

---

## 1. The Karhunen–Loève theorem

### Definition 1.1 (principal component scores)
The **scores** of $X$ are the random variables
$$
\xi_k = \langle X - \mu,\, e_k\rangle, \qquad k = 1, 2, \dots
$$
— the coordinates of the centered random function in the eigenbasis.

### Proposition 1.2 (scores are centered and uncorrelated)
$\mathbb{E}\xi_k = 0$, and $\mathbb{E}[\xi_j\xi_k] = \lambda_k\,\delta_{jk}$. Thus
the scores are uncorrelated, with $\operatorname{Var}(\xi_k) = \lambda_k$. The
**standardized scores** $\zeta_k = \xi_k/\sqrt{\lambda_k}$ (for $\lambda_k > 0$) are
uncorrelated with unit variance.

*Proof.* $\mathbb{E}\xi_k = \langle\mathbb{E}(X-\mu), e_k\rangle = 0$. For the
covariance, by the definition of $\mathcal C$ (Chapter 9, Definition 3.1) and
$\mathcal C e_k = \lambda_k e_k$,
$$
\mathbb{E}[\xi_j\xi_k] = \mathbb{E}[\langle X-\mu, e_j\rangle\langle X-\mu, e_k
\rangle] = \langle \mathcal C e_k, e_j\rangle = \lambda_k\langle e_k, e_j\rangle =
\lambda_k\,\delta_{jk}. \qquad\blacksquare
$$

### Theorem 1.3 (Karhunen–Loève expansion)
Every second-order random function satisfies
$$
X = \mu + \sum_{k=1}^\infty \xi_k\, e_k = \mu + \sum_{k=1}^\infty \sqrt{\lambda_k}\,\zeta_k\, e_k,
$$
the series converging in mean square: writing $\hat X_K = \mu + \sum_{k=1}^K \xi_k
e_k$,
$$
\mathbb{E}\,\big\|X - \hat X_K\big\|^2 = \sum_{k > K}\lambda_k \xrightarrow[K\to\infty]{} 0 .
$$

*Proof.* First, $X - \mu$ lies almost surely in $(\ker\mathcal C)^\perp =
\overline{\operatorname{span}}\{e_k : \lambda_k > 0\}$. Indeed, let $P$ be the
projection onto $\ker\mathcal C$; for any orthonormal basis $(f_j)$ of $\ker\mathcal
C$,
$$
\mathbb{E}\|P(X-\mu)\|^2 = \sum_j \mathbb{E}\langle X-\mu, f_j\rangle^2 = \sum_j
\langle\mathcal C f_j, f_j\rangle = 0
$$
(since $\mathcal C f_j = 0$), so $P(X-\mu) = 0$ a.s. Hence $X - \mu$ lies a.s. in
the closed span of the eigenfunctions with $\lambda_k > 0$, where $(e_k)$ is an
orthonormal basis; expanding there (Theorem 3.2 of Ch. 4, applied within that
closed subspace) gives $X - \mu = \sum_k \xi_k e_k$ a.s. Now $\hat X_K - \mu =
\sum_{k\le K}\xi_k e_k$ is the
projection of $X - \mu$ onto $\operatorname{span}\{e_1,\dots,e_K\}$, so by
Pythagoras and Proposition 1.2 (the $\mathbb{E}$–$\sum$ interchange by monotone
convergence, Theorem 4.1 of Ch. 5, the partial sums being nonnegative),
$$
\mathbb{E}\|X - \hat X_K\|^2 = \mathbb{E}\Big\|\sum_{k>K}\xi_k e_k\Big\|^2 =
\sum_{k>K}\mathbb{E}\xi_k^2 = \sum_{k>K}\lambda_k \to 0,
$$
the tail of the convergent series $\sum_k\lambda_k = \mathbb{E}\|X-\mu\|^2$.
$\blacksquare$

> **Reading (the meaning of the expansion).** The KL expansion separates the
> **deterministic** from the **random**: the eigenfunctions $e_k$ are fixed curves
> (the *modes of variation*), and all randomness lives in the scalar scores $\xi_k$,
> which are uncorrelated and ordered by variance $\lambda_k$. A random function is
> thus a fixed mean plus a random combination of fixed shape-templates. This is the
> functional analogue of writing a random vector in its principal-axis coordinates,
> and it is the cleanest possible description of a second-order random function: the
> coordinates do not interact (they are uncorrelated), and they are sorted so that
> the first few carry almost all the variability.

> **Exercise 1.** Prove Proposition 1.2 and deduce that the standardized scores
> $\zeta_k$ are uncorrelated with unit variance.
>
> **Exercise 2.** Show $X - \mu \in (\ker\mathcal C)^\perp$ almost surely (the first
> step of Theorem 1.3), and explain why eigenfunctions with $\lambda_k = 0$ never
> appear in the expansion.

---

## 2. Optimality: the eigenbasis is the best basis

The KL basis is not merely *a* representation; it is the *optimal* one. This is the
theorem that makes functional PCA the method of choice.

### Theorem 2.2 (optimality of the eigenfunctions)
Among all orthonormal systems $(\varphi_k)_{k\ge1}$ in $H$, the rank-$K$
approximation
$$
\hat X_K^{\varphi} = \mu + \sum_{k=1}^K \langle X-\mu, \varphi_k\rangle\,\varphi_k
$$
has mean-square error minimized by the eigenfunctions $\varphi_k = e_k$, with
minimum value $\sum_{k>K}\lambda_k$:
$$
\min_{(\varphi_k)\ \text{orthonormal}} \mathbb{E}\big\|X - \hat X_K^{\varphi}\big\|^2
= \sum_{k>K}\lambda_k,
\qquad\text{attained at } \varphi_k = e_k .
$$
Equivalently (the **variance-maximization** form), $e_1$ maximizes
$\operatorname{Var}\langle X-\mu, \varphi\rangle$ over unit $\varphi$, and $e_k$
maximizes it over unit $\varphi \perp e_1,\dots,e_{k-1}$.

The proof needs the sum-of-top-eigenvalues extension of the Rayleigh principle,
which we isolate and prove.

### Lemma 2.1 (Ky Fan maximum principle)
*Let $T$ be a compact positive self-adjoint
operator on $H$ with eigenpairs $(\lambda_j, e_j)$, $\lambda_1 \ge \lambda_2 \ge
\cdots \ge 0$. For every $K$ and every orthonormal $\varphi_1, \dots, \varphi_K
\in H$,*
$$
\sum_{k=1}^K \langle T\varphi_k, \varphi_k\rangle \;\le\; \sum_{j=1}^K \lambda_j ,
$$
*with equality at $\varphi_k = e_k$.*

*Proof.* As in Theorem 5.1 of Chapter 7, the spectral expansion gives $\langle
T\varphi_k, \varphi_k\rangle = \sum_j \lambda_j |\langle\varphi_k, e_j\rangle|^2$
for each $k$. Summing over $k \le K$ and interchanging the (nonnegative) sums,
$$
\sum_{k=1}^K \langle T\varphi_k,\varphi_k\rangle = \sum_j \lambda_j\, s_j,
\qquad s_j := \sum_{k=1}^K |\langle \varphi_k, e_j\rangle|^2 .
$$
The weights $s_j$ satisfy two constraints: $0 \le s_j \le 1$, since
$(\varphi_k)_{k\le K}$ is orthonormal and Bessel's inequality (Theorem 2.1 of
Ch. 4, with the roles swapped) gives $\sum_k |\langle e_j, \varphi_k\rangle|^2
\le \|e_j\|^2 = 1$; and $\sum_j s_j \le K$, since for each $k$, Bessel gives
$\sum_j |\langle\varphi_k, e_j\rangle|^2 \le \|\varphi_k\|^2 = 1$. For any such
weights,
$$
\sum_j \lambda_j s_j - \sum_{j\le K}\lambda_j
= \sum_{j \le K}\lambda_j (s_j - 1) + \sum_{j>K}\lambda_j s_j
\le \lambda_K\sum_{j\le K}(s_j - 1) + \lambda_K\sum_{j>K}s_j
= \lambda_K\Big(\sum_j s_j - K\Big) \le 0 ,
$$
using $\lambda_j \ge \lambda_K$ against $s_j - 1 \le 0$ for $j \le K$, and
$\lambda_j \le \lambda_K$ against $s_j \ge 0$ for $j > K$. Taking $\varphi_k =
e_k$ gives $s_j = 1$ for $j \le K$ and $0$ otherwise, attaining
$\sum_{j\le K}\lambda_j$. $\blacksquare$

*Proof of Theorem 2.2.* Let $V = \operatorname{span}\{\varphi_1,\dots,
\varphi_K\}$; then $\hat X_K^\varphi - \mu = P_V(X-\mu)$, so by Pythagoras
(Theorem 4.4(2) of Ch. 3) and the expectation,
$$
\mathbb{E}\|X - \hat X_K^\varphi\|^2 = \mathbb{E}\|X-\mu\|^2 - \mathbb{E}\|P_V(X-\mu)\|^2
= \sum_j \lambda_j - \sum_{k=1}^K \mathbb{E}\langle X-\mu, \varphi_k\rangle^2
= \sum_j\lambda_j - \sum_{k=1}^K \langle\mathcal C\varphi_k, \varphi_k\rangle .
$$
Minimizing the error is therefore maximizing $\sum_{k=1}^K \langle\mathcal
C\varphi_k,\varphi_k\rangle$ over orthonormal $K$-tuples. By the Ky Fan lemma
just proved (applicable: $\mathcal C$ is compact, positive, self-adjoint by
Theorems 3.2–3.4 of Ch. 9), this maximum is $\sum_{k=1}^K\lambda_k$, attained
at $\varphi_k = e_k$. Hence the minimal error is $\sum_j\lambda_j - \sum_{k\le K}
\lambda_k = \sum_{k>K}\lambda_k$. The variance-maximization form is the $K=1$ case
and its iteration, using $\langle\mathcal C\varphi,\varphi\rangle =
\operatorname{Var}\langle X-\mu,\varphi\rangle$ (Chapter 9, Theorem 3.3).
$\blacksquare$

> **Reading (two definitions of PCA, one theorem).** Theorem 2.2 unifies the two
> textbook descriptions of principal components. The **best-approximation** view:
> the first $K$ eigenfunctions span the $K$-dimensional subspace that captures the
> most variance / leaves the least reconstruction error — *Eckart–Young for random
> functions*. The **maximal-variance** view: $e_1$ is the direction along which the
> data vary most, $e_2$ the most among directions orthogonal to $e_1$, and so on.
> These are the same thing, and both are the spectral theorem of Chapter 7 read
> through the identity $\langle\mathcal C\varphi,\varphi\rangle =
> \operatorname{Var}\langle X,\varphi\rangle$. *This is why fPCA is canonical*: it is
> simultaneously the optimal compression and the maximal-variance decomposition.

> **Exercise 3.** Verify the truncation-error identity $\mathbb{E}\|X - \hat X_K\|^2
> = \sum_{k>K}\lambda_k$ for the KL ($\varphi_k = e_k$) directly from Theorem 1.3.
>
> **Exercise 4.** Prove the $K=1$ optimality fully: $e_1 = \arg\max_{\|\varphi\|=1}
> \operatorname{Var}\langle X-\mu, \varphi\rangle$, with maximum $\lambda_1$. (This
> needs only Rayleigh, Chapter 7 Theorem 5.1 — no Ky Fan.)

---

## 3. Functional PCA in practice

The KL expansion is a recipe for turning curves into numbers and back.

**Dimension reduction.** Each curve $X_i$ becomes its score vector
$(\xi_{i1},\dots,\xi_{iK}) \in \mathbb{R}^K$ — a *finite* summary that, by Theorem
2.1, loses the least possible information. All of multivariate statistics
(regression, clustering, classification, testing) then runs on the scores, and the
results pull back to functions through the $e_k$. Functional data analysis is, in
this precise sense, multivariate analysis in the optimal coordinates.

**Modes of variation.** The $k$-th eigenfunction is visualized by perturbing the
mean along it,
$$
\mu \;\pm\; c\sqrt{\lambda_k}\;e_k \qquad(\text{e.g. } c = 1\text{ or }2),
$$
showing the dominant ways the data depart from the mean. (For growth curves, $e_1$
typically encodes overall size, $e_2$ the timing/intensity of the growth spurt —
though see §7 for the caveat.)

**Proportion of variance and choice of $K$.** Since $\sum_k\lambda_k$ is the total
variance, the fraction explained by the first $K$ components is $\sum_{k\le K}
\lambda_k / \sum_j\lambda_j$, and $1 - $ this is the relative truncation error
(Theorem 2.2). The **scree plot** of $\lambda_k$ guides the choice of $K$ — keep
enough components to reach, say, $95\%$ of variance, or to the "elbow" of the plot.

> **Exercise 5.** Given a spectrum $(\lambda_k)$, write the proportion of variance
> explained by $K$ components and the squared reconstruction error of $\hat X_K$.
> For $\lambda_k = 2^{-k}$, how many components reach $99\%$?
>
> **Exercise 6.** Using Parseval, show that for two curves $\|X_i - X_j\|^2 =
> \sum_k(\xi_{ik} - \xi_{jk})^2$, so that Euclidean distance between **score
> vectors** approximates $L^2$ distance between **curves** (exactly, in the limit;
> up to truncation for finite $K$). Conclude clustering on scores $\approx$
> clustering on curves.

---

## 4. Estimation: empirical functional PCA

In practice $\mu, \mathcal C$ are unknown and estimated from a sample $X_1,\dots,
X_n$ (Chapter 9, §5).

### Procedure 4.1 (sample fPCA)
1. Compute the sample mean $\bar X_n$ and sample covariance operator
   $\widehat{\mathcal C}_n$ (Chapter 9, Definition 5.1).
2. Eigen-decompose $\widehat{\mathcal C}_n$: eigenvalues $\hat\lambda_1 \ge \cdots$
   and eigenfunctions $\hat e_1, \hat e_2, \dots$ (a finite-rank, $\le n-1$,
   problem — Exercise 7 of Chapter 9).
3. Compute scores $\hat\xi_{ik} = \langle X_i - \bar X_n, \hat e_k\rangle$, and
   reconstruct $\hat X_i = \bar X_n + \sum_{k\le K}\hat\xi_{ik}\hat e_k$.

### Theorem 4.2 (consistency of empirical fPCA)
If $\mathbb{E}\|X\|^4 < \infty$ and the nonzero eigenvalues are distinct, then as
$n\to\infty$, $\hat\lambda_k \to \lambda_k$ and $\hat e_k \to e_k$ (up to sign), and
the scores $\hat\xi_{ik} \to \xi_{ik}$, in probability.

*Proof.* Write $\Delta_n := \|\widehat{\mathcal C}_n - \mathcal C\|$ (operator
norm). By Chapter 9, Theorem 5.3, and $\|T\| \le \|T\|_{\mathrm{HS}}$ (Definition
7.1 of Ch. 6), $\Delta_n \to 0$ in probability.

*Step 1 (eigenvalues — in-book, via Weyl's inequality).* Both $\mathcal C$ and
$\widehat{\mathcal C}_n$ are compact, positive, self-adjoint (Theorems 3.2–3.4
and Exercise 7 of Ch. 9), so Courant–Fischer (Theorem 5.1 and Exercise 8 of
Ch. 7) applies to both; for the finite-rank $\widehat{\mathcal C}_n$, pad its
eigenvalue list with zeros — the min–max identity continues to hold, since any
$V$ of dimension beyond the rank meets the kernel in a nonzero vector. For every
unit $x$, $\langle \widehat{\mathcal C}_n x, x\rangle \le \langle \mathcal C x,
x\rangle + \Delta_n$; taking $\min$ over unit $x \in V$ and then $\max$ over
$\dim V = k$ gives $\hat\lambda_k \le \lambda_k + \Delta_n$, and symmetrically
$\lambda_k \le \hat\lambda_k + \Delta_n$. Thus $|\hat\lambda_k - \lambda_k| \le
\Delta_n \to 0$ in probability.

*Step 2 (eigenfunctions — the chapter's one import).* We cite the **Davis–Kahan
theorem** (Davis–Kahan 1970; see also Bhatia, *Matrix Analysis*, §VII): for
compact self-adjoint operators $A, B$ on $H$ and a simple eigenvalue
$\lambda_k(A)$ with spectral gap $\delta_k := \min_{j\ne k}|\lambda_k -
\lambda_j| > 0$, unit eigenvectors $e_k$ of $A$ and $\hat e_k$ of $B$ (for the
$k$-th eigenvalues) satisfy
$$
\min_{\pm}\ \|\hat e_k \mp e_k\| \;\le\; \frac{2^{3/2}\,\|B - A\|}{\delta_k} .
$$
Distinctness of the nonzero eigenvalues makes each $\delta_k > 0$, so with
$A = \mathcal C$, $B = \widehat{\mathcal C}_n$: $\hat e_k \to e_k$ up to sign, in
probability. (The sign ambiguity is intrinsic — $e_k$ and $-e_k$ are both unit
eigenvectors. This perturbation bound is the only fact in this chapter not
proved from the book's own results.)

*Step 3 (scores — in-book).* Choosing the signs of $\hat e_k$ so that
$\|\hat e_k - e_k\| \to 0$, Cauchy–Schwarz gives
$$
|\hat\xi_{ik} - \xi_{ik}|
= \big|\langle X_i - \bar X_n, \hat e_k\rangle - \langle X_i - \mu, e_k\rangle\big|
\le \|X_i - \bar X_n\|\,\|\hat e_k - e_k\| + \|\bar X_n - \mu\| ,
$$
and both terms tend to $0$ in probability ($\|\bar X_n - \mu\| \to 0$ by
Theorem 5.2 of Ch. 9; $\|X_i - \bar X_n\| \le \|X_i - \mu\| + \|\bar X_n - \mu\|$
is bounded in probability). $\blacksquare$

> **In practice (how it is actually computed).** Two routes, both reducing fPCA to
> matrix algebra — legitimate because $L^2 \cong \ell^2$ (Chapter 4). **(i) Basis
> expansion:** represent each curve in a fixed basis (Fourier or splines, Chapters
> 4, 11), $X_i \approx \sum_\ell a_{i\ell}\psi_\ell$; then $\widehat{\mathcal C}_n$
> becomes a matrix in the coefficients $a_{i\ell}$, and its matrix eigenvectors give
> the eigenfunction coefficients. **(ii) Discretization:** sample the curves on a
> common grid $t_1,\dots,t_p$ to form an $n\times p$ data matrix and run ordinary
> PCA/SVD; the eigenvectors, re-interpolated, approximate the eigenfunctions. Both
> are exact in the limit of fine basis/grid, and both inherit the consistency of
> Theorem 4.2. The practitioner's fPCA is multivariate PCA on coefficient or grid
> vectors.

---

## 5. Worked examples

### Example 5.1 (Karhunen–Loève of Brownian motion)
From Chapters 7 and 9, Brownian motion $W$ has $\mu = 0$, $\lambda_k = ((k-\tfrac12)
\pi)^{-2}$, and $e_k(t) = \sqrt2\sin((k-\tfrac12)\pi t)$. Being Gaussian (§6), its
scores are independent, so
$$
W(t) = \sum_{k=1}^\infty \sqrt{\lambda_k}\,Z_k\,e_k(t)
= \sum_{k=1}^\infty \frac{\sqrt2}{(k-\tfrac12)\pi}\,Z_k\,\sin\!\Big(\big(k-\tfrac12\big)\pi t\Big),
\qquad Z_k \overset{\text{iid}}{\sim}\mathcal N(0,1),
$$
converging in mean square (Theorem 1.3; classically the convergence is even
uniform in $t$, almost surely — a refinement we cite and do not use). The first
component already
explains $8/\pi^2 \approx 81\%$ of the variance (Chapter 9, Exercise 6): Brownian
motion is, to first order, a single random sine. $\square$

### Example 5.2 (Brownian bridge)
The Brownian bridge $B(t) = W(t) - tW(1)$ has covariance kernel $c(s,t) = \min(s,t)
- st$, eigenfunctions $e_k(t) = \sqrt2\sin(k\pi t)$, and eigenvalues $\lambda_k =
1/(k\pi)^2$, $k\ge1$ (Exercise 8). Its total variance is $\sum_k 1/(k\pi)^2 =
\tfrac{1}{\pi^2}\cdot\tfrac{\pi^2}{6} = \tfrac16 = \int_0^1(t - t^2)\,dt$,
consistent with the trace identity. $\square$

> **Exercise 7.** Confirm the Brownian KL of Example 5.1 and explain why, for
> Gaussian $W$, the scores $Z_k$ are not merely uncorrelated but **independent**.
>
> **Exercise 8 (\*necessary).** Verify the Brownian-bridge eigen-decomposition: solve $\int_0^1
> (\min(s,t)-st)e(t)\,dt = \lambda e(s)$ to get $e_k = \sqrt2\sin(k\pi t)$,
> $\lambda_k = 1/(k\pi)^2$, and check $\sum_k\lambda_k = \tfrac16$.

---

## 6. The Gaussian case: independent coordinates

### Proposition 6.1 (Gaussian scores are independent)
If $X$ is a Gaussian random function, its scores $\xi_k = \langle X-\mu, e_k\rangle$
are **independent** Gaussian random variables, $\xi_k \sim \mathcal N(0,
\lambda_k)$; equivalently $\zeta_k = \xi_k/\sqrt{\lambda_k}$ are i.i.d. $\mathcal
N(0,1)$.

*Proof.* Each $\xi_k$ is Gaussian (a continuous linear functional of a Gaussian
random function, Chapter 9, Definition 6.1), and jointly $(\xi_1,\dots,\xi_m)$ is
multivariate normal (Chapter 9, Proposition 6.2). They are uncorrelated (Proposition
1.2), and **for jointly Gaussian variables, uncorrelated $\Rightarrow$
independent**. $\blacksquare$

> **Reading (the ideal coordinates).** For Gaussian data, the KL expansion does
> something remarkable: it turns the random function into a sequence of
> **independent** Gaussian numbers $\zeta_k$. Independence — not just lack of
> correlation — is the strongest possible decoupling, and it makes inference
> effortless coordinate by coordinate: likelihoods factor, the law of $X$ is completely
> described by $(\mu, \{\lambda_k\}, \{e_k\})$, and simulating $X$ is just drawing
> i.i.d. normals. The Karhunen–Loève basis is, for Gaussian processes, the unique
> coordinate system in which the process becomes white noise modulated by
> $\sqrt{\lambda_k}$. This is why KL is the foundation of Gaussian-process modeling.

> **Exercise 9.** Prove that jointly Gaussian uncorrelated random variables are
> independent (the fact used above), e.g. by factoring the joint characteristic
> function or density.

---

## 7. The cloud on the horizon: phase variation inflates the spectrum

Functional PCA is optimal — *given the $L^2$ geometry*. But its optimality is only
as meaningful as that geometry, and there is a common, important situation in which
the $L^2$ geometry badly misrepresents the data: when curves differ by **timing**,
not just amplitude. The next example is the hinge into Part III.

### Example 7.1 (a one-parameter shift family is "infinite-dimensional" to fPCA)
Let $g$ be a fixed bump on the circle $[0,1)$ with Fourier series $g(t) = \sum_n
c_n e^{2\pi i n t}$, and let $X(t) = g(t - \tau)$ with $\tau$ uniform on $[0,1)$ — a
**purely phase-varying** random function: every realization is the *same shape*,
only shifted. Then $X(t) = \sum_n c_n e^{-2\pi i n\tau} e^{2\pi i n t}$, the mean is
the constant $\mu = c_0$. (This example is most cleanly computed on the *complex*
$L^2[0,1]$; there the covariance takes the Hermitian form $\langle\mathcal C h,
g\rangle = \mathbb{E}\big[\langle X-\mu, h\rangle\,\overline{\langle X-\mu,
g\rangle}\big]$, the conjugate-symmetric version of Chapter 9's Definition 3.1 —
equivalently, run the computation in the real Fourier basis.) By Exercise 10 the
Fourier functions $e^{2\pi i n t}$
are the eigenfunctions of $\mathcal C$, with eigenvalues
$$
\lambda_n = |c_n|^2, \qquad n \ne 0 .
$$
A generic bump has infinitely many nonzero Fourier coefficients, so $\mathcal C$ has
**infinitely many nonzero eigenvalues**: functional PCA needs *many* components to
represent a family that has, intuitively, **a single degree of freedom** (the shift
$\tau$). The KL expansion is optimal among *linear* representations, but the shift
is a *nonlinear* feature it cannot capture compactly. $\square$

> **Reading (why Part III exists).** Example 7.1 exposes the limitation of every
> method in Part II. The $L^2$ geometry — and hence the covariance operator, the
> KL expansion, fPCA — measures discrepancy between curves *at fixed times*. When
> the meaningful variation is *in time itself* (the growth spurt comes earlier or
> later; the peak of a spectrum drifts), comparing at fixed times is comparing the
> wrong points, and the consequences are concrete: the mean curve blurs two shifted
> features into two half-height bumps (Prologue), the variance is inflated, and PCA
> spends component after component encoding what is really one nonlinear parameter.
> The cure is not a better basis within the $L^2$ geometry — Theorem 2.2 says KL is
> already optimal there — but a *different geometry*, one that treats the time axis
> as data to be aligned. That is the **registration problem** (Chapter 12) and its
> resolution, **elastic FDA** (Part III): warp the curves into alignment, separate
> the **amplitude** (shape) from the **phase** (timing), and do statistics on each
> with a warping-invariant metric. Functional PCA will return, but applied to the
> aligned shapes and to the warpings separately, where it is once again meaningful.

> **Exercise 10 (\*necessary).** For the shift family $X(t) = g(t-\tau)$, $\tau \sim
> \mathrm{Unif}[0,1)$, show $\mathbb{E}[e^{-2\pi i n\tau}\overline{e^{-2\pi i m
> \tau}}] = \delta_{nm}$, deduce that $e^{2\pi i n t}$ are eigenfunctions of
> $\mathcal C$ with eigenvalues $|c_n|^2$, and conclude that the number of nonzero
> components equals the number of nonzero Fourier coefficients of $g$.

---

## 8. What we built, and the bridge to Chapters 11–12

We carried the diagonalization of Part I into the random function:

- the **Karhunen–Loève expansion** $X = \mu + \sum_k \xi_k e_k$ with uncorrelated
  scores of variance $\lambda_k$ and truncation error $\sum_{k>K}\lambda_k$
  (Theorem 1.3);
- its **optimality** — the eigenfunctions are the best orthonormal basis for
  $K$-dimensional approximation, equivalently the maximal-variance directions
  (Theorem 2.2): this *is* functional PCA, both as compression and as
  variance decomposition;
- the **practice** — scores as the optimal finite summary, modes of variation,
  proportion of variance (§3) — and **estimation** with consistency (§4);
- the **Gaussian** case, where KL yields independent coordinates (§6);
- and the **warning** (§7): phase variation inflates the spectrum without bound,
  so fPCA, though optimal in $L^2$, can badly misrepresent curves that differ in
  timing.

**Two roads forward.** Chapter 11 (**estimation**) confronts the gap between the
theory — which assumes we observe whole curves $X_i$ — and reality, where we
observe **noisy values on a finite grid**: smoothing, basis expansions, splines (the
RKHS of Chapter 8), and regularization turn discrete noisy data into the functions
this theory needs, and we will see fPCA done jointly with smoothing. Chapter 12
(**the registration problem**) takes the §7 warning seriously and makes it precise,
defining phase and amplitude variation and showing that the $L^2$ metric is the
wrong ruler for timing — the hinge into Part III, where the Fisher–Rao metric and
the square-root velocity transform rebuild the geometry so that statistics on the
*shapes* of curves becomes possible.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** $\mathbb{E}\xi_k = \langle\mathbb{E}(X-\mu), e_k\rangle = 0$, and
$\mathbb{E}[\xi_j\xi_k] = \langle\mathcal C e_k, e_j\rangle = \lambda_k\delta_{jk}$
(Definition of $\mathcal C$ and $\mathcal C e_k = \lambda_k e_k$). So
$\operatorname{Var}\xi_k = \lambda_k$ and the $\xi_k$ are uncorrelated; dividing by
$\sqrt{\lambda_k}$ gives $\operatorname{Var}\zeta_k = 1$ and $\mathbb{E}[\zeta_j
\zeta_k] = \delta_{jk}$. $\blacksquare$

**Exercise 2.** With $P$ the projection onto $\ker\mathcal C$ and $(f_j)$ an
orthonormal basis of $\ker\mathcal C$: $\mathbb{E}\|P(X-\mu)\|^2 = \sum_j\mathbb{E}
\langle X-\mu, f_j\rangle^2 = \sum_j\langle\mathcal C f_j, f_j\rangle = \sum_j 0 =
0$, so $P(X-\mu) = 0$ a.s., i.e. $X - \mu \in (\ker\mathcal C)^\perp$. Since
$(\ker\mathcal C)^\perp$ is spanned by the eigenfunctions with $\lambda_k > 0$, only
those appear in the expansion; an $e_k$ with $\lambda_k = 0$ has score $\xi_k$ with
$\mathbb{E}\xi_k^2 = \lambda_k = 0$, so $\xi_k = 0$ a.s. $\blacksquare$

**Exercise 3.** From Theorem 1.3, $X - \hat X_K = \sum_{k>K}\xi_k e_k$ (the tail of
the KL series), so by orthonormality and Proposition 1.2, $\mathbb{E}\|X - \hat
X_K\|^2 = \sum_{k>K}\mathbb{E}\xi_k^2 = \sum_{k>K}\lambda_k$. $\blacksquare$

**Exercise 4.** By Chapter 9, Theorem 3.3, $\operatorname{Var}\langle X-\mu,\varphi
\rangle = \langle\mathcal C\varphi,\varphi\rangle$, and by the Rayleigh
characterization (Chapter 7, Theorem 5.1) the maximum over $\|\varphi\|=1$ is
$\lambda_1$, attained at $\varphi = e_1$. So $e_1$ is the direction of maximal
variance. $\blacksquare$

**Exercise 5.** Proportion explained by $K$ components: $\sum_{k\le K}\lambda_k/
\sum_j\lambda_j$; squared reconstruction error: $\mathbb{E}\|X-\hat X_K\|^2 =
\sum_{k>K}\lambda_k$. For $\lambda_k = 2^{-k}$, $\sum_j\lambda_j = 1$ and the tail
is $\sum_{k>K}2^{-k} = 2^{-K}$; reaching $99\%$ means $2^{-K} \le 0.01$, i.e. $K \ge
\log_2 100 \approx 6.6$, so $K = 7$. $\blacksquare$

**Exercise 6.** Writing $X_i - \mu = \sum_k\xi_{ik}e_k$ (KL), Parseval gives $\|X_i
- X_j\|^2 = \|\sum_k(\xi_{ik}-\xi_{jk})e_k\|^2 = \sum_k(\xi_{ik}-\xi_{jk})^2$.
Truncating to $K$ terms approximates this with error $\sum_{k>K}(\xi_{ik} -
\xi_{jk})^2$, small when the tail eigenvalues are small. So Euclidean geometry on
score vectors reproduces $L^2$ geometry on curves, and distance-based methods
(clustering, $k$-NN) on scores match those on curves. $\blacksquare$

**Exercise 7.** The KL of $W$ substitutes the eigenpairs into Theorem 1.3 with
$\zeta_k = Z_k$. Because $W$ is Gaussian, the jointly Gaussian scores are
uncorrelated (Proposition 1.2), and uncorrelated jointly Gaussian variables are
independent (Exercise 9); hence $Z_k$ are i.i.d. $\mathcal N(0,1)$. $\blacksquare$

**Exercise 8.** Differentiating $\int_0^1(\min(s,t)-st)e(t)\,dt = \lambda e(s)$
twice (as in Chapter 7, Example 6.1) gives $\lambda e'' = -e$, i.e. $e'' + \omega^2
e = 0$ with $\omega^2 = 1/\lambda$; the boundary conditions from the integral
equation are $e(0) = 0$ and $e(1) = 0$ (the $-st$ term forces vanishing at both
ends). So $e(s) = \sin(\omega s)$ with $\sin\omega = 0$, i.e. $\omega = k\pi$,
giving $e_k = \sqrt2\sin(k\pi t)$ and $\lambda_k = 1/(k\pi)^2$. Then $\sum_k
\lambda_k = \pi^{-2}\sum_k k^{-2} = \pi^{-2}\cdot\pi^2/6 = 1/6 = \int_0^1(t-t^2)\,
dt$. $\blacksquare$

**Exercise 9.** If $(\xi_1,\dots,\xi_m)$ is jointly Gaussian with diagonal
covariance $\operatorname{diag}(\lambda_1,\dots,\lambda_m)$ and zero mean, its
characteristic function factors: $\mathbb{E}\exp(i\sum_k t_k\xi_k) = \exp(-\tfrac12
\sum_k\lambda_k t_k^2) = \prod_k\exp(-\tfrac12\lambda_k t_k^2) = \prod_k
\mathbb{E}\exp(it_k\xi_k)$. A joint characteristic function that factors into the
marginals means the variables are independent. $\blacksquare$

**Exercise 10.** $\mathbb{E}[e^{-2\pi i n\tau}\overline{e^{-2\pi i m\tau}}] =
\int_0^1 e^{-2\pi i(n-m)\tau}\,d\tau = \delta_{nm}$. Hence, for $n,m\ne0$, the
covariance form is diagonal in the Fourier basis:
$\langle\mathcal C\,e^{2\pi i n\cdot}, e^{2\pi i m\cdot}\rangle =
\mathbb{E}[c_n e^{-2\pi i n\tau}\overline{c_m e^{-2\pi i m\tau}}] = c_n\overline{c_m}
\delta_{nm} = |c_n|^2\delta_{nm}$. So the Fourier functions are eigenfunctions with
eigenvalues $|c_n|^2$, and the count of nonzero eigenvalues equals the count of
nonzero $c_n$ — infinite for a generic bump, though the family has one degree of
freedom $\tau$. $\blacksquare$

---

← [Chapter 9: Random functions](09_random_functions.md) · [README](README.md) · → [Chapter 11: Estimation — smoothing & splines](11_estimation_smoothing.md)
