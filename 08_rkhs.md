# Chapter 8 — Reproducing Kernel Hilbert Spaces

> **⏭️ SKIPPABLE CHAPTER (fast-track to FDA/EFDA).** This chapter is off the
> critical path to both targets. The *only* result the FDA spine needs is **Mercer's
> theorem (Thm 5.1)**, and Ch9 §4 restates it for the covariance operator. The rest
> — Moore–Aronszajn (Thm 3.1), the kernel trick (Thm 4.1), the representer theorem
> (Thm 7.1), and the Cameron–Martin example (Ex 6.1) — serves **Chapter 11** and
> kernel learning, **not** EFDA. Read this chapter only if you are reading Ch11.
> Minimum if curious: Def 1.1 + Prop 1.2 (continuous evaluation) and the Mercer
> statement.

*One defect has shadowed us since Chapter 1: in $L^2$, **pointwise evaluation is
discontinuous** — indeed undefined, since elements are a.e. classes. Yet a
practitioner must speak of $f(t)$: to interpolate, to smooth noisy measurements,
to fit a curve through data $(t_i, y_i)$. This chapter builds the Hilbert spaces of
**genuine functions** in which $f \mapsto f(t)$ is continuous — the **reproducing
kernel Hilbert spaces**. Each is governed by a single positive-definite **kernel**,
and the correspondence "kernel $\leftrightarrow$ space" is a perfect bijection
(Moore–Aronszajn). RKHS theory is the bridge from the abstract function spaces of
Part I to the smoothing and learning methods of Chapter 11 — and its centerpiece,
the representer theorem, is why those methods reduce to finite linear algebra.*

**Prerequisites.** [Chapter 3](03_hilbert_spaces.md) (projection, $H = M\oplus
M^\perp$), [Chapter 6](06_operators_riesz.md) (Riesz representation, positive
operators), [Chapter 7](07_compact_spectral.md) (spectral theorem, Mercer
preview). Familiarity with the recurring "evaluation is discontinuous on $L^2$"
theme (Chapters 1 §4, 5 §5).

> **The spine of the chapter.** **Continuous evaluation** (Definition 1.1) plus
> **Riesz** force a representing function $k_t$ with $f(t) = \langle f, k_t\rangle$
> — the **reproducing kernel** $K(s,t) = \langle k_t, k_s\rangle$ (§2), which is
> always **positive-definite**. **Moore–Aronszajn** (Theorem 3.1) reverses this:
> every positive-definite kernel is the kernel of a unique RKHS. **Mercer**
> (Theorem 5.1) ties the kernel's eigen-decomposition to the RKHS norm as a
> *smoothness penalty*, and the **representer theorem** (Theorem 7.1) collapses
> infinite-dimensional fitting to $n$ coefficients.

---

## 0. Orientation

Two spaces we know each have *half* of what we want. $L^2[a,b]$ is a Hilbert space
(complete, inner product, projections) but evaluation is discontinuous — we cannot
read off $f(t)$. $C[a,b]$ with the sup norm has continuous evaluation
($|f(t)| \le \|f\|_\infty$) but is not a Hilbert space (no inner product —
parallelogram law fails, Chapter 2). An RKHS is a space with **both**: a Hilbert
space *of genuine functions* in which evaluation is continuous. The miracle is that
this single requirement determines an enormous amount of structure — a kernel, a
geometry, a notion of smoothness — and that the requirement is met by exactly the
spaces in which interpolation and smoothing are well posed.

---

## 1. The defining property: continuous evaluation

Let $X$ be any set (a time interval $[a,b]$, a spatial domain, a finite index set,
$\mathbb{R}^d$ — anything). Consider Hilbert spaces $H$ whose elements are *actual
functions* $f : X \to \mathbb{F}$ (not equivalence classes), with the vector
operations being pointwise.

### Definition 1.1 (reproducing kernel Hilbert space)
$H$ is a **reproducing kernel Hilbert space (RKHS)** on $X$ if for every $t \in X$
the **evaluation functional**
$$
\operatorname{ev}_t : H \to \mathbb{F}, \qquad \operatorname{ev}_t(f) = f(t),
$$
is **bounded** (continuous): there is $C_t < \infty$ with $|f(t)| \le C_t \|f\|_H$
for all $f \in H$.

### Proposition 1.2 (norm convergence implies pointwise convergence)
In an RKHS, if $f_n \to f$ in $\|\cdot\|_H$, then $f_n(t) \to f(t)$ for every $t$;
the convergence is uniform on any set where $C_t$ is bounded.

*Proof.* $|f_n(t) - f(t)| = |\operatorname{ev}_t(f_n - f)| \le C_t\|f_n - f\|_H \to
0$. If $C_t \le C$ on a set $S$, the bound is uniform there. $\blacksquare$

> **Reading (the cured defect).** Contrast Chapter 1's moving spikes: there, $f_n
> \to 0$ in $L^2$ while $f_n(0) = 1 \not\to 0$ — norm convergence said *nothing*
> about values. Proposition 1.2 says that pathology is **impossible in an RKHS**:
> closeness in norm guarantees closeness at every point. This is precisely the
> property a data analyst needs — it is what makes "the fitted curve is close to
> the truth" entail "the fitted value at each $t$ is close to the true value." The
> price (and the reward) is that $L^2$ itself is *not* an RKHS (Exercise 2); RKHS
> are strictly nicer, smaller spaces of honest functions.

### Example 1.3 (finite domains: every finite-dimensional function space is an RKHS)
Take $X = \{1, \dots, n\}$. The functions $X \to \mathbb{F}$ form $\mathbb{F}^n$
with the dot product $\langle f, g\rangle = \sum_i f(i)\overline{g(i)}$, and
evaluation at $j$ is $\operatorname{ev}_j(f) = f(j) = \langle f, e_j\rangle$ —
bounded with $C_j = 1$ by Cauchy–Schwarz. So $\mathbb{F}^n$ is an RKHS on $X$;
its kernel sections are the standard basis vectors, $k_j = e_j$, and the kernel
is $K(i,j) = \langle e_j, e_i\rangle = \delta_{ij}$. The same argument works for
any Hilbert space of functions on a *finite* set. The RKHS axioms are thus
invisible in finite dimensions — the entire content of this chapter is
infinite-dimensional, where continuous evaluation genuinely separates spaces
(Exercise 2). $\square$

> **Exercise 1.** Prove Proposition 1.2 in detail, and show that if $K(t,t) \le C^2$
> on a set $S$ then norm convergence in $H$ implies *uniform* convergence on $S$.
>
> **Exercise 2 (\*necessary).** Explain why $L^2[0,1]$ is not an RKHS — both because its
> elements are a.e. classes (so $f(t)$ is ill-defined) and because evaluation is
> unbounded (the Chapter 1 spikes). Contrast with $H^1$.

---

## 2. The reproducing kernel

Continuous evaluation, via Riesz, instantly produces a distinguished function for
each point.

### Definition 2.1 (the kernel)
Since $\operatorname{ev}_t \in H^*$, the Riesz representation theorem (Theorem 4.1
of Ch. 6) gives a unique $k_t \in H$ with
$$
f(t) = \langle f, k_t\rangle_H \qquad \text{for all } f \in H \quad(\textbf{reproducing property}).
$$
The **reproducing kernel** of $H$ is
$$
K : X \times X \to \mathbb{F}, \qquad K(s,t) = \langle k_t, k_s\rangle_H = k_t(s),
$$
the last equality by applying the reproducing property to $f = k_t$ at the point
$s$.

### Proposition 2.2 (kernel facts)
For an RKHS $H$ with kernel $K$:
1. $k_t(s) = K(s,t)$ and $\|k_t\|^2 = K(t,t)$, so $C_t = \sqrt{K(t,t)}$ works;
2. $K$ is **Hermitian**: $K(s,t) = \overline{K(t,s)}$;
3. $K$ is **positive-definite**: for all $n$, points $t_1,\dots,t_n \in X$, and
   scalars $c_1,\dots,c_n$,
   $$
   \sum_{i,j=1}^n c_i\,\overline{c_j}\, K(t_i, t_j) \ge 0 .
   $$

*Proof.* (1) $k_t(s) = \langle k_t, k_s\rangle = K(s,t)$, and $\|k_t\|^2 = \langle
k_t,k_t\rangle = K(t,t)$; then $|f(t)| = |\langle f,k_t\rangle| \le \|f\|\|k_t\| =
\sqrt{K(t,t)}\,\|f\|$. (2) $K(s,t) = \langle k_t, k_s\rangle = \overline{\langle
k_s, k_t\rangle} = \overline{K(t,s)}$. (3) The sum is a squared norm:
$$
\sum_{i,j} c_i\overline{c_j} K(t_i,t_j) = \sum_{i,j} c_i\overline{c_j}\langle
k_{t_j}, k_{t_i}\rangle = \Big\langle \sum_j \overline{c_j}\,k_{t_j},\ \sum_i
\overline{c_i}\,k_{t_i}\Big\rangle = \Big\|\sum_i \overline{c_i}\,k_{t_i}\Big\|^2 \ge 0. \qquad\blacksquare
$$

### Definition 2.3 (positive-definite kernel)
A function $K : X \times X \to \mathbb{F}$ is a **positive-definite kernel** if it
is Hermitian and satisfies the inequality in Proposition 2.2(3) for all finite
selections of points and scalars. (Some authors say "positive semi-definite"; we
follow the kernel-methods convention.)

So **every RKHS has a positive-definite reproducing kernel**, and that kernel is
**unique** (Exercise 3). The converse — every positive-definite kernel comes from a
unique RKHS — is the foundational theorem of the subject.

> **Exercise 3 (\*necessary).** Prove the kernel is unique: if $K$ and $K'$ both reproduce $H$,
> then $K = K'$. (Hint: $\langle k_t - k_t', f\rangle = 0$ for all $f$.) Verify also
> $K(s,t) = \langle k_t, k_s\rangle$ and $\|k_t\|^2 = K(t,t)$.
>
> **Exercise 4.** Re-derive positive-definiteness (Prop. 2.2(3)) and explain why it
> is the kernel analogue of "a covariance matrix is positive-semidefinite."

---

## 3. Moore–Aronszajn: kernels and spaces are the same thing

### Theorem 3.1 (Moore–Aronszajn)
For every positive-definite kernel $K$ on $X$, there is a **unique** RKHS $H_K$ of
functions on $X$ whose reproducing kernel is $K$.

*Proof (construction).* Start with the span of "kernel sections,"
$$
H_0 = \operatorname{span}\{K(\cdot, t) : t \in X\},
$$
and define on it the bilinear form determined by
$$
\Big\langle \sum_i a_i K(\cdot, s_i),\ \sum_j b_j K(\cdot, t_j)\Big\rangle_0
= \sum_{i,j} a_i\,\overline{b_j}\,K(t_j, s_i).
$$
*Well defined and reproducing.* For $f = \sum_i a_i K(\cdot, s_i) \in H_0$ and any
$t$, $\langle f, K(\cdot,t)\rangle_0 = \sum_i a_i K(t, s_i) = f(t)$ — so the value
of $\langle f, K(\cdot,t)\rangle_0$ depends only on the function $f$, not its
representation (making $\langle\cdot,\cdot\rangle_0$ well defined), and the
reproducing property holds on $H_0$. *Inner product.* The form is Hermitian and,
by positive-definiteness of $K$, satisfies $\langle f,f\rangle_0 \ge 0$.
Cauchy–Schwarz holds for such a **semidefinite** form — not by Chapter 3's proof,
which divides by $\langle g,g\rangle$, but by the discriminant argument of
Chapter 1, Lemma 1.6: $q(\tau) = \langle f + \tau\omega g,\, f + \tau\omega g
\rangle_0 \ge 0$ for all real $\tau$ (with $\omega$ a unimodular scalar aligning
the cross term), and a nonnegative real quadratic has nonpositive discriminant
even when its leading coefficient vanishes. This gives
$|f(t)|^2 = |\langle f, K(\cdot,t)\rangle_0|^2 \le \langle f,f\rangle_0\,
K(t,t)$, so $\langle f,f\rangle_0 = 0 \Rightarrow f \equiv 0$: the form is an
inner product. *Completion.* Complete $H_0$ to a Hilbert space $H_K$ (Theorem 6.1 of
Ch. 1). Its abstract elements are genuine functions: a Cauchy sequence $(f_n)$ in
$H_0$ satisfies $|f_n(t) - f_m(t)| = |\langle f_n - f_m, K(\cdot,t)\rangle_0| \le
\|f_n - f_m\|_0\sqrt{K(t,t)}$, so $(f_n(t))$ is Cauchy in $\mathbb{F}$ and
converges; assign to the abstract limit $F$ the pointwise-limit function
$f(t) := \lim_n f_n(t)$. The reproducing property extends by continuity of the
inner product (Proposition 2.6 of Ch. 3): $\langle F, K(\cdot,t)\rangle = \lim_n
\langle f_n, K(\cdot,t)\rangle_0 = \lim_n f_n(t) = f(t)$. This assignment is
injective — distinct abstract limits define distinct functions: if $F$ and $G$
have the same pointwise-limit function, then $\langle F - G, K(\cdot,t)\rangle =
f(t) - f(t) = 0$ for every $t$, so $F - G$ is orthogonal to $H_0$, which is
dense in $H_K$; by continuity $F - G \perp H_K$, and taking the inner product
with $F - G$ itself gives $F = G$. Evaluation is continuous (the bound
$\sqrt{K(t,t)}$ passes to the limit). So $H_K$ is an RKHS with kernel
$K$. *Uniqueness.* Any RKHS with kernel $K$ contains every $K(\cdot,t)$ with the
inner product $\langle K(\cdot,s), K(\cdot,t)\rangle = K(t,s)$, hence contains
$H_0$ densely with the same norm, hence equals its completion $H_K$. $\blacksquare$

> **Reading (the dictionary).** Moore–Aronszajn establishes a *bijection*
> $$
> \{\text{positive-definite kernels on } X\} \;\longleftrightarrow\; \{\text{RKHS of functions on } X\}.
> $$
> **Choosing a kernel is choosing a function space together with its geometry.**
> This is the conceptual engine of kernel methods in machine learning: one never
> manipulates the (possibly infinite-dimensional) space directly — one specifies it
> implicitly through an easily computed kernel $K(s,t)$, and the reproducing
> property does the rest.

---

## 4. Feature maps and the kernel trick

### Theorem 4.1 (kernels are exactly inner products of features)
$K : X\times X \to \mathbb{F}$ is a positive-definite kernel **if and only if**
there is a Hilbert space $W$ and a map $\Phi : X \to W$ (a **feature map**) with
$$
K(s,t) = \langle \Phi(t), \Phi(s)\rangle_W .
$$
(Over $\mathbb{R}$ the order of the slots is immaterial and this is the familiar
$K(s,t) = \langle\Phi(s),\Phi(t)\rangle$.)

*Proof.* ($\Leftarrow$) If $K(s,t) = \langle\Phi(t),\Phi(s)\rangle$, then $K$ is
Hermitian, and $\sum_{i,j}c_i\overline{c_j}K(t_i,t_j) = \sum_{i,j}c_i\overline{c_j}
\langle\Phi(t_j),\Phi(t_i)\rangle = \|\sum_j \overline{c_j}\Phi(t_j)\|^2 \ge 0$
(the computation of Proposition 2.2(3)), so $K$ is positive-definite.
($\Rightarrow$) Take $W = H_K$ and the **canonical feature map** $\Phi(t) = k_t =
K(\cdot,t)$; then $\langle\Phi(t),\Phi(s)\rangle_{H_K} = \langle k_t, k_s\rangle =
K(s,t)$ by Proposition 2.2. $\blacksquare$

> **Reading (the kernel trick).** A feature map sends each point $t$ to a vector
> $\Phi(t)$ in a high- (often infinite-) dimensional space where the geometry is
> rich, and $K(s,t)$ computes the inner product of features **without ever forming
> $\Phi$**. This is the "kernel trick": algorithms expressed purely through inner
> products (support vector machines, kernel ridge regression, kernel PCA) run in
> the feature space at the cost of evaluating $K$. The feature map is far from
> unique — only the kernel is — which is why $K$, not $\Phi$, is the right object.

### Example 4.2 (a catalogue of kernels)
On $X = \mathbb{R}^d$ (or a subset), the following are positive-definite:
- **Linear:** $K(s,t) = s^\top t$ (feature map $\Phi = \mathrm{id}$); its RKHS is
  the linear functions.
- **Polynomial:** $K(s,t) = (1 + s^\top t)^m$ (features = monomials up to degree
  $m$); RKHS $=$ polynomials of degree $\le m$.
- **Gaussian / RBF:** $K(s,t) = \exp(-\|s-t\|^2/2\sigma^2)$ — the workhorse of
  kernel methods; its RKHS consists of very smooth functions.
- **Brownian / Wiener:** $K(s,t) = \min(s,t)$ on $[0,\infty)$ — its RKHS is the
  Cameron–Martin space (Example 6.1), and its integral operator is the Brownian
  covariance of Chapters 6–7. $\square$

> **Exercise 5.** Show that if $K_1, K_2$ are positive-definite kernels, so are
> $K_1 + K_2$ and the pointwise product $K_1 K_2$ (the latter is the Schur product
> theorem — use feature maps $\Phi_1 \otimes \Phi_2$). Deduce the polynomial kernel
> is positive-definite.
>
> **Exercise 6.** Exhibit an explicit feature map for the degree-2 polynomial
> kernel $K(s,t) = (1 + st)^2$ on $\mathbb{R}$, and identify its RKHS.
>
> **Exercise 7.** Show the RKHS of the linear kernel $K(s,t) = st$ on $[0,1]$ is
> the lines through the origin, $\{f(t) = at : a\in\mathbb{R}\}$, with $\|f\|_{H_K}
> = |a|$.

---

## 5. Mercer's theorem and the RKHS norm as smoothness

When $X = [a,b]$ and $K$ is continuous, the spectral theorem of Chapter 7 makes the
kernel and its RKHS completely explicit, and reveals the RKHS norm as a
**smoothness penalty**.

### Theorem 5.1 (Mercer)
Let $K$ be a continuous positive-definite kernel on $[a,b]^2$. The integral
operator $T_K f = \int_a^b K(\cdot,t)f(t)\,dt$ is compact, positive, self-adjoint
(Chapters 6–7), with eigenpairs $(\lambda_k, e_k)$, $\lambda_k \ge 0$,
$\lambda_k \to 0$, and $(e_k)$ orthonormal in $L^2$. Then the $e_k$ corresponding
to $\lambda_k > 0$ are continuous, and
$$
K(s,t) = \sum_{k} \lambda_k\, e_k(s)\,\overline{e_k(t)}, \qquad
\sum_k \lambda_k = \int_a^b K(t,t)\,dt < \infty,
$$
the first sum converging absolutely and uniformly on $[a,b]^2$.

*Proof.* Everything except the final convergence upgrade is proved with this
book's tools; the upgrade is this chapter's one explicit import.

*The operator (in-book).* $K$ is continuous on the compact square, hence bounded,
hence in $L^2([a,b]^2)$; so $T_K$ is Hilbert–Schmidt (Theorem 7.2 of Ch. 6) and
therefore compact (Theorem 1.8 of Ch. 7), and self-adjoint since $K$ is Hermitian
(Example 5.3 of Ch. 6). Positivity: for continuous $f$, the Riemann sums of
$\langle T_K f, f\rangle = \iint K(s,t)f(t)\overline{f(s)}\,dt\,ds$ are exactly
the positive-definite quadratic forms $\sum_{i,j} c_i \overline{c_j} K(t_i,t_j)
\ge 0$ with $c_i = \overline{f(t_i)}\,\Delta$ (Definition 2.3), and they converge
to the integral since the integrand is continuous; so $\langle T_K f, f\rangle
\ge 0$ on the dense subspace $C[a,b]$ (Theorem 7.1 of Ch. 5), hence on all of
$L^2$ by continuity of $f \mapsto \langle T_K f, f\rangle$. The eigenstructure is
then the spectral theorem (Theorem 4.1 of Ch. 7) with nonnegative eigenvalues
(Exercise 7 of Ch. 7).

*Continuity of eigenfunctions (in-book).* $T_K$ maps $L^2$ into $C[a,b]$: by
Cauchy–Schwarz, $|(T_K g)(s) - (T_K g)(s')| \le \|K(s,\cdot) -
K(s',\cdot)\|_2\,\|g\|_2$, and $K$ is uniformly continuous on the compact square,
so the right side tends to $0$ as $s' \to s$. For $\lambda_k > 0$, $e_k =
\lambda_k^{-1}T_K e_k$ is therefore continuous.

*The $L^2$ expansion (in-book).* The spectral expansion $T_K = \sum_k \lambda_k
\langle\cdot, e_k\rangle e_k$ is the integral operator with kernel $\sum_k
\lambda_k e_k(s)\overline{e_k(t)}$ — the series converges in $L^2([a,b]^2)$ by
Riesz–Fischer ($\sum_k \lambda_k^2 = \|T_K\|_{\mathrm{HS}}^2 < \infty$, against
the product basis of Ch. 6, Theorem 7.2) — and kernels are unique (Theorem 7.4
of Ch. 6). Hence $K(s,t) = \sum_k \lambda_k e_k(s)\overline{e_k(t)}$ **as an
identity in $L^2([a,b]^2)$**.

*The upgrade (cited — this chapter's one import).* That the convergence is in
fact **absolute and uniform on $[a,b]^2$**, and hence that the trace identity
$\sum_k \lambda_k = \int_a^b K(t,t)\,dt$ holds, is Mercer's classical refinement.
Its standard proof shows the diagonal remainders $K(t,t) - \sum_{k\le n}\lambda_k
|e_k(t)|^2$ are nonnegative, continuous, and decrease to $0$, then applies
**Dini's theorem** (monotone convergence of continuous functions on a compact set
to a continuous limit is uniform). We cite this step; everything later chapters
use beyond the $L^2$ identity is the uniform convergence on the diagonal and the
trace formula (Ch. 9 §4, Ch. 10's variance accounting). $\blacksquare$

### Theorem 5.2 (the RKHS in eigen-coordinates)
With the Mercer data above (all $\lambda_k > 0$ for simplicity), the RKHS is
$$
H_K = \Big\{ f = \sum_k a_k e_k \ :\ \sum_k \frac{|a_k|^2}{\lambda_k} < \infty\Big\},
\qquad
\langle f, g\rangle_{H_K} = \sum_k \frac{a_k\,\overline{b_k}}{\lambda_k},
$$
and $\{\sqrt{\lambda_k}\,e_k\}$ is an orthonormal basis of $H_K$.

*Proof.* Define $H$ by the displayed formulas; $\{\sqrt{\lambda_k}e_k\}$ is then
orthonormal in $H$. The kernel section is $K(\cdot,t) = \sum_k \lambda_k
\overline{e_k(t)}\,e_k$ (Mercer), which lies in $H$ since $\sum_k |\lambda_k
\overline{e_k(t)}|^2/\lambda_k = \sum_k \lambda_k |e_k(t)|^2 = K(t,t) < \infty$. The
reproducing property holds: for $f = \sum_k a_k e_k$,
$$
\langle f, K(\cdot,t)\rangle_{H_K} = \sum_k \frac{a_k\,\overline{\lambda_k
\overline{e_k(t)}}}{\lambda_k} = \sum_k a_k e_k(t) = f(t).
$$
By uniqueness (Moore–Aronszajn), $H = H_K$. $\blacksquare$

> **Reading (smoothness $=$ finite RKHS norm).** The RKHS norm
> $\|f\|_{H_K}^2 = \sum_k |a_k|^2/\lambda_k$ **divides** each squared coordinate by
> its eigenvalue $\lambda_k$. Since $\lambda_k \to 0$, components along
> high-frequency / rough eigenfunctions (small $\lambda_k$) are penalized
> *severely*: to have finite RKHS norm, $f$'s coefficients $a_k$ must decay faster
> than $\sqrt{\lambda_k}$. Thus **membership in $H_K$ is a smoothness condition**,
> and minimizing $\|f\|_{H_K}^2$ is a roughness penalty. This is the exact link to
> Chapter 11: a smoothing spline minimizes (data misfit) $+ \lambda\|f\|_{H_K}^2$,
> trading fidelity against smoothness, and the kernel's eigen-decay sets the
> meaning of "smooth."

> **Exercise 8.** Using Theorem 5.2, show $H_K \subseteq L^2$ with $\|f\|_{L^2} \le
> \sqrt{\lambda_1}\,\|f\|_{H_K}$, and explain why faster eigenvalue decay yields a
> smaller (smoother) RKHS.

---

## 6. The worked example: the Cameron–Martin space

### Example 6.1 (the RKHS of $K(s,t)=\min(s,t)$)

> **Proof-essential.** Cited in the proof of **Theorem 3.2** of Chapter 11 (the
> smoothing spline as an RKHS representer solution).

On $X = [0,1]$ take the Brownian kernel $K(s,t) = \min(s,t)$ — positive-definite
by the finite-sum version of the Chapter 6, Example 5.4 identity:
$\sum_{i,j} c_i c_j \min(t_i,t_j) = \int_0^1\big(\sum_i c_i\,\mathbf 1_{[0,t_i]}
(u)\big)^2 du \ge 0$. Its RKHS is the **Cameron–Martin space**
$$
H_K = \Big\{ f : [0,1]\to\mathbb{R} \ \Big|\ f \text{ absolutely continuous},\ f(0)=0,\ f' \in L^2[0,1]\Big\},
\qquad
\langle f,g\rangle_{H_K} = \int_0^1 f'(s)\,g'(s)\,ds .
$$
*Verification of the reproducing property.* The kernel section $K(\cdot,t) =
\min(\cdot,t)$ has derivative $\tfrac{d}{ds}\min(s,t) = \mathbf 1_{[0,t]}(s)$, so for
any $f \in H_K$,
$$
\langle f, K(\cdot,t)\rangle_{H_K} = \int_0^1 f'(s)\,\mathbf 1_{[0,t]}(s)\,ds
= \int_0^t f'(s)\,ds = f(t) - f(0) = f(t). \quad\checkmark
$$
The condition $f(0)=0$ matches $K(s,0)=\min(s,0)=0$, and $\|f\|_{H_K}^2 = \int_0^1
(f')^2$ is finite exactly for the functions in the space. $\square$

> **Reading (everything connects).** The same kernel $\min(s,t)$ has now appeared
> three times: as a **positive self-adjoint operator** (Ch. 6, Example 5.4), as one
> we **diagonalized** into sines (Ch. 7, Example 6.1), and now as the kernel of the
> **Cameron–Martin RKHS**. The three pictures are consistent: with $e_k = \sqrt2
> \sin((k-\tfrac12)\pi t)$ and $\lambda_k = ((k-\tfrac12)\pi)^{-2}$, one computes
> $\|e_k\|_{H_K}^2 = \int_0^1 (e_k')^2 = (k-\tfrac12)^2\pi^2 = 1/\lambda_k$, exactly
> the Mercer formula $\|f\|_{H_K}^2 = \sum_k a_k^2/\lambda_k$ (Theorem 5.2). And the
> RKHS norm $\int_0^1 (f')^2$ is visibly a **roughness penalty** — the smoothing-
> spline objective of Chapter 11 in its simplest form.

> **Exercise 9.** Verify $\|e_k\|_{H_K}^2 = 1/\lambda_k$ in Example 6.1 directly,
> confirming consistency between the Cameron–Martin inner product $\int f'g'$ and
> the Mercer description $\sum_k a_k\overline{b_k}/\lambda_k$.

---

## 7. The representer theorem: why fitting is finite-dimensional

The practical reason RKHS dominate statistical learning is that the natural fitting
problems, though posed over an infinite-dimensional space, have solutions in a
finite-dimensional subspace spanned by the data.

### Theorem 7.1 (representer theorem)
Let $H_K$ be an RKHS on $X$, let $(t_1, y_1), \dots, (t_n, y_n)$ be data, let
$L : \mathbb{F}^n \to \mathbb{R}$ be any loss, and let $\Omega : [0,\infty) \to
\mathbb{R}$ be strictly increasing. Then any minimizer of
$$
J(f) = L\big(f(t_1), \dots, f(t_n)\big) + \Omega\big(\|f\|_{H_K}\big)
$$
over $f \in H_K$ lies in the finite-dimensional subspace
$$
M = \operatorname{span}\{K(\cdot, t_1), \dots, K(\cdot, t_n)\},
\qquad\text{i.e.}\qquad f^\star = \sum_{i=1}^n c_i\, K(\cdot, t_i)
$$
for some coefficients $c_i \in \mathbb{F}$.

*Proof.* $M$ is a finite-dimensional, hence closed (Corollary 6.4 of Ch. 2),
subspace; decompose any $f = f_\parallel + f_\perp$ with $f_\parallel = P_M f \in M$
and $f_\perp \in M^\perp$ (Theorem 4.3 of Ch. 3). By the reproducing property and
$f_\perp \perp K(\cdot, t_i)$,
$$
f(t_i) = \langle f, K(\cdot,t_i)\rangle = \langle f_\parallel, K(\cdot,t_i)\rangle
= f_\parallel(t_i),
$$
so the loss term $L(f(t_1),\dots,f(t_n))$ depends on $f$ only through
$f_\parallel$. Meanwhile Pythagoras gives $\|f\|^2 = \|f_\parallel\|^2 +
\|f_\perp\|^2 \ge \|f_\parallel\|^2$, so $\Omega(\|f\|) \ge \Omega(\|f_\parallel\|)$
(as $\Omega$ is increasing), with equality iff $f_\perp = 0$. Hence $J(f) \ge
J(f_\parallel)$, and any minimizer must have $f_\perp = 0$, i.e. $f^\star \in M$.
$\blacksquare$

> **Reading (the computational miracle).** An infinite-dimensional optimization
> collapses to finding $n$ numbers $c_1, \dots, c_n$. For squared loss
> $L = \sum_i (y_i - f(t_i))^2$ and $\Omega(r) = \gamma r^2$, substituting
> $f = \sum_i c_i K(\cdot, t_i)$ turns $J$ into a finite quadratic in $c$ whose
> minimizer solves the linear system $(\mathbf K + \gamma I)c = y$, where $\mathbf
> K = (K(t_i,t_j))$ is the **kernel (Gram) matrix**. This single theorem is **kernel
> ridge regression**, **smoothing splines** (with the Cameron–Martin–type kernel of
> Sobolev spaces), and the **support vector machine** (with hinge loss) — all the
> same projection argument from Chapter 3, now doing statistics. It is the bridge on
> which Chapter 11 builds curve estimation.

> **Exercise 10 (\*necessary).** For squared loss and $\Omega(r) = \gamma r^2$, substitute
> $f = \sum_i c_i K(\cdot, t_i)$ into $J$ and show the minimizing coefficients solve
> $(\mathbf K + \gamma I)c = y$ with $\mathbf K_{ij} = K(t_i, t_j)$.

---

## 8. What we built, and the bridge to Part II

We closed Part I's longest-running thread. An **RKHS** is a Hilbert space of
genuine functions with **continuous evaluation** (Definition 1.1), so that norm
convergence implies pointwise convergence (Prop. 1.2) — the property $L^2$ lacked.
Riesz produces the **reproducing kernel** $K$, always **positive-definite**
(§2), and **Moore–Aronszajn** (Theorem 3.1) makes "kernel" and "RKHS" two names for
the same thing. The **feature-map** view (Theorem 4.1) underlies the kernel trick;
**Mercer** (Theorem 5.1) connects the kernel to the spectral theorem and exhibits
the **RKHS norm as a smoothness penalty** (Theorem 5.2); the **Cameron–Martin
space** of $\min(s,t)$ tied all three pictures together (Example 6.1); and the
**representer theorem** (Theorem 7.1) reduced infinite-dimensional fitting to a
finite linear system — the computational foundation of smoothing and kernel
learning.

**Part I is complete.** We have built, from undergraduate analysis, the entire
geometry of function spaces: metric (Ch. 1), normed/Banach (Ch. 2), Hilbert
(Ch. 3), with coordinates (Ch. 4), the rigorous $L^2$ (Ch. 5), operators and Riesz
(Ch. 6), the spectral theorem (Ch. 7), and now RKHS (Ch. 8). Every tool Part II
needs is in hand.

**What comes next.** Part II does statistics on functions. A **random function**
$X$ has a **mean function** $\mu(t) = \mathbb{E}\,X(t)$ and a **covariance
operator** $\mathcal C$ with kernel $c(s,t) = \operatorname{Cov}(X(s), X(t))$
(Chapter 9). That kernel is symmetric and positive-definite — so $\mathcal C$ is
exactly a compact, positive, self-adjoint operator (Chapter 7) *and* a
reproducing-type kernel (this chapter). Diagonalizing it is the **Karhunen–Loève
expansion / functional PCA** (Chapter 10): the eigenfunctions are the principal
component curves, the eigenvalues their variances, and truncation is optimal
dimension reduction. The covariance operator is where the spectral theorem and RKHS
theory meet statistics — and the Brownian example we have carried through three
chapters becomes the first worked instance.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** *(Norm $\Rightarrow$ pointwise; uniform where $C_t$ bounded.)* For
$f_n \to f$ in $H$ and any $t$, $|f_n(t) - f(t)| \le C_t\|f_n - f\|_H \to 0$, so
$f_n(t) \to f(t)$. If $C_t \le C$ for all $t \in S$, then $\sup_{t\in S}|f_n(t) -
f(t)| \le C\|f_n - f\|_H \to 0$, i.e. uniform convergence on $S$. (For a continuous
kernel on compact $[a,b]$, $C_t = \sqrt{K(t,t)}$ is bounded, so norm convergence is
uniform — much stronger than in $L^2$.) $\blacksquare$

**Exercise 2.** *($L^2$ is not an RKHS.)* Elements of $L^2[0,1]$ are a.e. classes,
so $f(t)$ is not well defined at a point (changing $f$ on the null set $\{t\}$
leaves the class unchanged), and evaluation cannot be a function on $L^2$ at all.
Even on a space of genuine functions with the $L^2$ norm, evaluation is unbounded:
the spikes $f_n$ of Chapter 1 have $\|f_n\|_2 \to 0$ but $f_n(0) = 1$, so no $C_0$
bounds $|f(0)| \le C_0\|f\|_2$. Hence $L^2$ is not an RKHS — contrast $H^1$, where
the Sobolev embedding makes evaluation bounded and which *is* an RKHS.
$\blacksquare$

**Exercise 3.** *(Uniqueness of the kernel; identities.)* If $K, K'$ both reproduce
$H$, then for every $t$ and every $f$, $\langle f, k_t - k_t'\rangle = f(t) - f(t) =
0$; taking $f = k_t - k_t'$ gives $k_t = k_t'$, so $K(s,t) = k_t(s) = k_t'(s) =
K'(s,t)$. The identities $k_t(s) = \langle k_t, k_s\rangle = K(s,t)$ and $\|k_t\|^2 =
\langle k_t, k_t\rangle = K(t,t)$ are the reproducing property applied to $f = k_t$.
$\blacksquare$

**Exercise 4.** The quadratic form $\sum_{i,j} c_i\overline{c_j}K(t_i,t_j) =
\|\sum_i \overline{c_i}k_{t_i}\|^2 \ge 0$ (Prop. 2.2 computation). With $X$ finite
and $K$ the matrix $(K(t_i,t_j))$, this says $c^* K c \ge 0$ for all $c$ — exactly
"$K$ is a positive-semidefinite matrix," the same condition a covariance matrix
satisfies (it is $\operatorname{Var}(\sum_i \overline{c_i}X_{t_i}) \ge 0$).
$\blacksquare$

**Exercise 5.** *(Sums and products of kernels.)* If $K_1 = \langle\Phi_1(\cdot),
\Phi_1(\cdot)\rangle$ and $K_2 = \langle\Phi_2,\Phi_2\rangle$, then $K_1 + K_2 =
\langle(\Phi_1,\Phi_2), (\Phi_1,\Phi_2)\rangle$ in $W_1\oplus W_2$, positive-
definite. For the product, $K_1(s,t)K_2(s,t) = \langle\Phi_1(s)\otimes\Phi_2(s),
\Phi_1(t)\otimes\Phi_2(t)\rangle_{W_1\otimes W_2}$, the feature map being the
tensor product — so $K_1K_2$ is positive-definite (Schur). The polynomial kernel
$(1 + s^\top t)^m$ is built from the positive-definite linear kernel $s^\top t$
(plus the constant $1$) by sums and products, hence positive-definite.
$\blacksquare$

**Exercise 6.** Expand $(1 + st)^2 = 1 + 2st + s^2t^2 = \langle\Phi(s),\Phi(t)
\rangle_{\mathbb{R}^3}$ with $\Phi(t) = (1,\ \sqrt2\,t,\ t^2)$. The features are
$1, \sqrt2\,t, t^2$, so the RKHS is the space of polynomials of degree $\le 2$
(spanned by $1, t, t^2$). $\blacksquare$

**Exercise 7.** For $K(s,t) = st$, the kernel section $K(\cdot,t)$ is the function
$s \mapsto ts$, i.e. $t\cdot\mathrm{id}$; so $H_0 = \operatorname{span}\{K(\cdot,t)\}
= \{a\cdot\mathrm{id} : a\in\mathbb{R}\} = \{f(s) = as\}$, already complete (one-
dimensional). Writing $f(s) = as$ as $f = K(\cdot, a)$ (since $K(\cdot,a)(s) = as$),
$\|f\|_{H_K}^2 = \langle K(\cdot,a), K(\cdot,a)\rangle = K(a,a) = a^2$, so
$\|f\|_{H_K} = |a|$. Reproducing: $\langle f, K(\cdot,t)\rangle_{H_K} = \langle
K(\cdot,a), K(\cdot,t)\rangle = K(a,t) = at = f(t)$. The RKHS is the lines through
the origin. $\blacksquare$

**Exercise 8.** For $f = \sum_k a_k e_k \in H_K$, $\|f\|_{L^2}^2 = \sum_k |a_k|^2 =
\sum_k \frac{|a_k|^2}{\lambda_k}\lambda_k \le \lambda_1 \sum_k \frac{|a_k|^2}
{\lambda_k} = \lambda_1\|f\|_{H_K}^2$ (using $\lambda_k \le \lambda_1$). So the
inclusion $H_K \hookrightarrow L^2$ is bounded with constant $\sqrt{\lambda_1}$.
Faster decay of $(\lambda_k)$ makes the weights $1/\lambda_k$ grow faster, so fewer
sequences $(a_k)$ have $\sum |a_k|^2/\lambda_k < \infty$: $H_K$ is smaller, and its
members must have faster-decaying coordinates — i.e. be smoother. $\blacksquare$

**Exercise 9.** $e_k(t) = \sqrt2\sin((k-\tfrac12)\pi t)$, so $e_k'(t) = \sqrt2
(k-\tfrac12)\pi\cos((k-\tfrac12)\pi t)$ and $\|e_k\|_{H_K}^2 = \int_0^1 (e_k')^2 =
2(k-\tfrac12)^2\pi^2\int_0^1\cos^2((k-\tfrac12)\pi t)\,dt = 2(k-\tfrac12)^2\pi^2
\cdot\tfrac12 = (k-\tfrac12)^2\pi^2 = 1/\lambda_k$. This matches $\|f\|_{H_K}^2 =
\sum_k a_k^2/\lambda_k$ with $f = e_k$ ($a_k = 1$, others $0$). $\blacksquare$

**Exercise 10.** With $f = \sum_i c_i K(\cdot, t_i)$, the reproducing property gives
$f(t_j) = \sum_i c_i K(t_j, t_i) = (\mathbf K c)_j$, and $\|f\|_{H_K}^2 = \sum_{i,j}
c_i\overline{c_j}K(t_i,t_j) = c^*\mathbf K c$. So $J = \|y - \mathbf K c\|^2 +
\gamma\, c^*\mathbf K c$. Setting the gradient to zero: $-2\mathbf K(y - \mathbf K
c) + 2\gamma\mathbf K c = 0$, i.e. $\mathbf K(\mathbf K + \gamma I)c = \mathbf K y$;
when $\mathbf K \succ 0$ this gives $(\mathbf K + \gamma I)c = y$. $\blacksquare$

---

← [Chapter 7: Compact operators & spectral theorem](07_compact_spectral.md) · [README](README.md) · → [Chapter 9: Random functions](09_random_functions.md) *(Part II begins)*
