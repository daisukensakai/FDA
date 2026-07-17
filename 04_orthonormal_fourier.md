# Chapter 4 — Orthonormal Bases and Fourier Series

*Projection (Chapter 3) lets us find the best approximation of a function inside a
subspace; this chapter turns that approximation into **coordinates**. With an
orthonormal basis $(e_k)$, every function becomes a list of numbers $\langle f,
e_k\rangle$, projection becomes "keep some coordinates and drop the rest," and the
abstract Hilbert space $L^2[0,1]$ reveals itself to be a perfect copy of the
concrete sequence space $\ell^2$. This is the bridge from geometry to computation:
once functional data are coordinates, every later method — smoothing, regression,
functional PCA — is linear algebra on (truncated) coefficient vectors.*

**Prerequisites.** [Chapter 3](03_hilbert_spaces.md) (inner product, Pythagoras,
projection onto closed subspaces, $H = M\oplus M^\perp$, the density test
$M^\perp=\{0\}\iff\overline M=H$, continuity of $\langle\cdot,\cdot\rangle$);
[Chapter 2](02_normed_banach.md) (completeness, $\ell^2$); the complex
exponential (Prop. 8.4 of [Chapter 1](01_metric_spaces.md), §8). From analysis
we will *cite* two classical density results (Weierstrass and Fejér).

> **The spine of the chapter.** **Bessel's inequality** (Theorem 2.1) says the
> coordinate sequence lands in $\ell^2$; **Riesz–Fischer** (Theorem 2.3) says every
> $\ell^2$ sequence reassembles into a function. Between them sits the **completeness
> theorem** (Theorem 3.2): five equivalent ways to say a system is rich enough to
> expand everything — of which "$\{e_k\}^\perp=\{0\}$" is the one we actually
> check. Together they give the **structure theorem** (Theorem 7.1): the coordinate
> map is a unitary isomorphism $H \cong \ell^2$. Everything else is examples.

---

## 0. Orientation

In $\mathbb{R}^n$ the standard basis lets us write $x = \sum_i x_i e_i$ with $x_i =
x \cdot e_i$, and projecting onto a coordinate subspace is just "zero out the other
coordinates." We want the same for functions: an orthonormal family $(e_k)$ such
that
$$
f = \sum_{k} \langle f, e_k\rangle\, e_k ,
$$
with the coordinates $\langle f, e_k\rangle$ — the **Fourier coefficients** of $f$
— behaving like the entries of a vector. Three questions organize the chapter:

1. *When does the series on the right converge, and to what?* (§1–§2: it always
   converges, to the projection of $f$ onto the closed span of the $e_k$.)
2. *When does it equal $f$ itself?* (§3: exactly when the system is **complete** —
   and we give a usable test.)
3. *Do such bases exist, and what do they buy us?* (§4–§7: yes for separable
   spaces, via Gram–Schmidt; concretely the trigonometric and Legendre systems;
   and abstractly the isomorphism $L^2 \cong \ell^2$.)

---

## 1. Fourier coefficients and finite projections

### Definition 1.1 (orthonormal system, Fourier coefficients)
A finite or countable family $(e_k)_{k\in K}$ in an inner product space $H$ is an
**orthonormal system (ONS)** if $\langle e_j, e_k\rangle = \delta_{jk}$. For $f \in
H$, the scalars
$$
\hat f_k := \langle f, e_k\rangle \qquad (k \in K)
$$
are the **Fourier coefficients** of $f$ with respect to $(e_k)$, and $\sum_k \hat
f_k e_k$ is its **Fourier series**. (This is notation for the formal series — no
convergence is claimed yet; that is settled in §2.)

### Proposition 1.2 (the partial sum is the projection; best approximation)
Let $H$ be a Hilbert space, let $f \in H$, and let $e_1,\dots,e_n$ be an
orthonormal family in $H$. Write $M_n := \operatorname{span}\{e_1,\dots,e_n\}$ and
$s_n := \sum_{k=1}^n \hat f_k e_k$, where $\hat f_k := \langle f, e_k\rangle$
(Definition 1.1). Then:

1. $s_n = P_{M_n} f$, the orthogonal projection of $f$ onto $M_n$;
2. **(best approximation)** among all $m \in M_n$, $s_n$ minimizes $\|f - m\|$;
3. **(Pythagorean bookkeeping)** $\|s_n\|^2 = \sum_{k=1}^n |\hat f_k|^2$ and
   $$
   \|f - s_n\|^2 = \|f\|^2 - \sum_{k=1}^n |\hat f_k|^2 .
   $$

*Proof.* Suppose $H$ is a Hilbert space, $f \in H$, and $e_1,\dots,e_n$ is an
orthonormal family in $H$. Let $M_n := \operatorname{span}\{e_1,\dots,e_n\}$ and
$s_n := \sum_{k=1}^n \hat f_k e_k$ with $\hat f_k := \langle f, e_k\rangle$.

*(1).* We need to show $s_n = P_{M_n} f$. The subspace $M_n$ is
finite-dimensional, hence closed in $H$ by Corollary 6.4(2) of Chapter 2. By the
normal-equations characterization in Theorem 4.3 of Chapter 3, it therefore
suffices to show $s_n \in M_n$ and $f - s_n \perp M_n$.

By construction $s_n$ is a linear combination of $e_1,\dots,e_n$, so $s_n \in
M_n$. Suppose $j \in \{1,\dots,n\}$. Linearity of the inner product in the first
slot and orthonormality give
$$
\langle f - s_n, e_j\rangle
= \langle f, e_j\rangle - \sum_{k=1}^n \hat f_k\,\langle e_k, e_j\rangle
= \hat f_j - \sum_{k=1}^n \hat f_k\,\delta_{kj}
= \hat f_j - \hat f_j = 0 .
$$
Now suppose $m \in M_n$. Then $m = \sum_{j=1}^n \alpha_j e_j$ for some scalars
$\alpha_1,\dots,\alpha_n$, and conjugate-linearity in the second slot yields
$$
\langle f - s_n, m\rangle
= \sum_{j=1}^n \overline{\alpha_j}\,\langle f - s_n, e_j\rangle = 0 .
$$
Thus $f - s_n \perp M_n$. Theorem 4.3 of Chapter 3 therefore gives $s_n =
P_{M_n} f$.

*(2).* We need to show that $\|f - s_n\| = \min_{m \in M_n}\|f - m\|$. By (1) and
the nearest-point characterization in Theorem 4.3(1) of Chapter 3, $s_n$ is the
unique nearest point of $M_n$ to $f$, so the claim holds.

*(3).* We need to show $\|s_n\|^2 = \sum_{k=1}^n |\hat f_k|^2$ and
$\|f - s_n\|^2 = \|f\|^2 - \sum_{k=1}^n |\hat f_k|^2$. Expanding the squared
norm and using orthonormality,
$$
\begin{aligned}
\|s_n\|^2
&= \Big\langle \sum_{k=1}^n \hat f_k e_k,\; \sum_{j=1}^n \hat f_j e_j\Big\rangle
= \sum_{k=1}^n \sum_{j=1}^n \hat f_k\,\overline{\hat f_j}\,\langle e_k, e_j\rangle \\
&= \sum_{k=1}^n \sum_{j=1}^n \hat f_k\,\overline{\hat f_j}\,\delta_{kj}
= \sum_{k=1}^n |\hat f_k|^2 .
\end{aligned}
$$
From (1) we have $s_n \in M_n$ and $f - s_n \perp M_n$, so in particular
$s_n \perp (f - s_n)$. Writing $f = s_n + (f - s_n)$ and applying Pythagoras
(Proposition 2.4 of Chapter 3) gives $\|f\|^2 = \|s_n\|^2 + \|f - s_n\|^2$.
Rearranging and substituting the identity just proved yields
$\|f - s_n\|^2 = \|f\|^2 - \sum_{k=1}^n |\hat f_k|^2$.

Thus (1)–(3) hold. $\blacksquare$

> **Reading.** Equation (3) is the whole game in miniature: the coordinates
> $\hat f_k$ "use up" the norm of $f$, and the leftover $\|f - s_n\|^2$ is the
> approximation error. To approximate $f$ better, add more basis terms; the error
> can only decrease. The practitioner's truncated Fourier (or spline, or PCA)
> representation is exactly $s_n$, and (3) is the variance-accounted-for identity
> reported in every functional PCA scree plot.

> **Exercise 1 (optional).** For orthonormal $e_1,\dots,e_n$ and scalars $a_k$, prove
> $\big\|\sum_k a_k e_k\big\|^2 = \sum_k |a_k|^2$, and deduce that the
> coefficient choice $a_k = \hat f_k$ is the *unique* minimizer in Proposition
> 1.2(2). (Hint: expand $\|f - \sum_k a_k e_k\|^2$ and complete the square.)
> Both claims already follow from Proposition 1.2(2)–(3) via Theorem 4.3 of
> Chapter 3; this exercise is an alternative route that avoids citing the
> projection theorem.

---

## 2. Bessel's inequality and the Riesz–Fischer theorem

Letting $n \to \infty$ in Proposition 1.2(3) turns finite bookkeeping into two
load-bearing theorems.

### Theorem 2.1 (Bessel's inequality)
For any orthonormal system $(e_k)_{k\ge1}$ and any $f \in H$,
$$
\sum_{k=1}^\infty |\langle f, e_k\rangle|^2 \;\le\; \|f\|^2 .
$$

*Proof.* By Proposition 1.2(3), $\sum_{k=1}^n |\hat f_k|^2 = \|f\|^2 - \|f -
s_n\|^2 \le \|f\|^2$ for every $n$. The partial sums of the nonnegative series are
bounded by $\|f\|^2$, so the series converges and its sum is $\le \|f\|^2$.
$\blacksquare$

### Corollary 2.2 (coefficients are square-summable and vanish)
For every $f$, the coefficient sequence $(\hat f_k) \in \ell^2$, and in particular
$\langle f, e_k\rangle \to 0$ as $k \to \infty$.

*Proof.* Square-summability is Bessel; the terms of a convergent series tend to
$0$. $\blacksquare$

> **Reading.** "$\langle f, e_k\rangle \to 0$" is the abstract **Riemann–Lebesgue
> lemma**: high-frequency overlaps with a fixed function die out. It is also our
> first quantitative grip on the non-compactness of Chapter 2 — see Exercise 2.

> **Exercise 2 (\*necessary).** Show an orthonormal sequence $(e_k)$ has $\|e_k - e_m\| =
> \sqrt2$ for $k\ne m$ (so no convergent subsequence — a direct witness to the
> non-compact unit ball, Theorem 7.3 of Ch. 2), while $\langle e_k, g\rangle \to 0$
> for every fixed $g$. This is the prototype of **weak convergence** $e_k
> \rightharpoonup 0$.

The converse direction — *any* $\ell^2$ sequence of coefficients assembles into a
genuine element of $H$ — is where completeness of $H$ does its work.

### Theorem 2.3 (Riesz–Fischer)
Let $(e_k)_{k\ge1}$ be an orthonormal system in a **Hilbert** space $H$ and let
$(a_k) \in \ell^2$. Then $\sum_{k=1}^\infty a_k e_k$ converges in $H$, and
$$
\Big\|\sum_{k=1}^\infty a_k e_k\Big\|^2 = \sum_{k=1}^\infty |a_k|^2 .
$$

*Proof.* Let $S_n = \sum_{k=1}^n a_k e_k$. For $n > m$, orthonormality and
Pythagoras give $\|S_n - S_m\|^2 = \sum_{k=m+1}^n |a_k|^2$, the tail of a
convergent series, so $(S_n)$ is Cauchy. By **completeness** of $H$, $S_n \to S$
for some $S \in H$; continuity of the norm gives $\|S\|^2 = \lim_n \|S_n\|^2 =
\lim_n \sum_{k=1}^n |a_k|^2 = \sum_k |a_k|^2$. $\blacksquare$

The Fourier-series convergence theorem below projects onto the **closed span** of an
orthonormal system. That notion is defined next; only finite linear combinations enter
the algebraic span — infinite sums enter later, as limits.

### Definition 2.4 (algebraic span and closed span)
Let $X$ be a vector space over $\mathbb{F}$, and let $S \subseteq X$. The
**algebraic span** of $S$ is
$$
\operatorname{span}(S)
:=
\Bigl\{
\sum_{i=1}^{N} \alpha_i x_i
\;:\;
N \in \mathbb{N},\;
\alpha_i \in \mathbb{F},\;
x_i \in S
\Bigr\},
$$
with the convention $\operatorname{span}(\emptyset) = \{0\}$. Only **finite** linear
combinations belong to $\operatorname{span}(S)$; infinite sums are not elements of
the algebraic span by definition.

Suppose $X$ carries a norm and $(e_k)_{k\ge1}$ is a countable family in $X$. Write
$$
\operatorname{span}\{e_k : k \ge 1\}
:= \operatorname{span}(\{e_k : k \ge 1\})
$$
for the algebraic span of the family, and define the **closed span** of $(e_k)$ by
$$
\overline{\operatorname{span}}\{e_k\}
:= \overline{\operatorname{span}(\{e_k : k \ge 1\})},
$$
where $\overline{A}$ denotes the closure of $A \subseteq X$ (Definition 3.6 of
Chapter 1).

### Proposition 2.5 (span and closed span are subspaces)
Let $X$ be a vector space over $\mathbb{F}$, and let $S \subseteq X$.

1. $\operatorname{span}(S)$ is a linear subspace of $X$, and it is the smallest
   subspace of $X$ containing $S$.
2. If $X$ is a normed space, then $\overline{\operatorname{span}}(S)$ is a closed
   linear subspace of $X$, and it is the smallest closed subspace of $X$ containing
   $S$.

*Proof.* *(1).* We need to show that $\operatorname{span}(S)$ is a subspace of $X$
and that every subspace of $X$ containing $S$ contains $\operatorname{span}(S)$.
The zero vector is the empty linear combination ($N = 0$), so $0 \in
\operatorname{span}(S)$. Suppose
$x = \sum_{i=1}^{N} \alpha_i x_i$ and $y = \sum_{j=1}^{M} \beta_j y_j$ lie in
$\operatorname{span}(S)$ with $x_i, y_j \in S$. Then for any $\lambda \in \mathbb{F}$,
$$
\lambda x + y
= \sum_{i=1}^{N} (\lambda\alpha_i)\, x_i + \sum_{j=1}^{M} \beta_j y_j
\in \operatorname{span}(S),
$$
so $\operatorname{span}(S)$ is closed under scalar multiplication and addition,
hence is a subspace of $X$. Suppose $M \subseteq X$ is a subspace with $S
\subseteq M$. Every finite linear combination of vectors in $S$ is built from
vectors in $M$ by the subspace axioms, so $\operatorname{span}(S) \subseteq M$.
Conversely, $S \subseteq \operatorname{span}(S)$ by taking $N = 1$ and
$\alpha_1 = 1$. Thus $\operatorname{span}(S)$ is the smallest subspace containing
$S$.

*(2).* Suppose $X$ is a normed space. The set $\overline{\operatorname{span}}(S)$
is closed by definition of closure (Definition 3.6 of Chapter 1). Set
$M := \operatorname{span}(S)$. By *(1)*, $M$ is a subspace of $X$; the argument in
Step 2 of Corollary 5.4 of Chapter 3 (applied with $H = X$ and this $M$) shows
$\overline{M}$ is a subspace of $X$. Hence $\overline{\operatorname{span}}(S)$ is
a closed subspace of $X$. Suppose $N \subseteq X$ is a closed subspace with $S
\subseteq N$. Then $M = \operatorname{span}(S) \subseteq N$ by *(1)*, so every
limit of vectors in $M$ lies in $N$ (since $N$ is closed), and therefore
$\overline{\operatorname{span}}(S) = \overline{M} \subseteq N$. Conversely,
$S \subseteq \overline{\operatorname{span}}(S)$. Thus
$\overline{\operatorname{span}}(S)$ is the smallest closed subspace containing
$S$. $\blacksquare$

### Theorem 2.6 (the Fourier series converges to the projection)
Let $(e_k)_{k\ge1}$ be an ONS in a Hilbert space $H$, and let
$M := \overline{\operatorname{span}}\{e_k\}$ be the closed span (Definition 2.4).
Then for every $f \in H$,
$$
\sum_{k=1}^\infty \langle f, e_k\rangle\, e_k = P_M f .
$$

*Proof.* Suppose $(e_k)_{k\ge1}$ is an ONS in a Hilbert space $H$ and let
$M := \overline{\operatorname{span}}\{e_k\}$. By Proposition 2.5(2), $M$ is a closed
subspace of $H$. Write $\hat f_k := \langle f, e_k\rangle$ and
$s_n := \sum_{k=1}^n \hat f_k e_k$.

We need to show $\sum_{k=1}^\infty \hat f_k e_k = P_M f$. By Bessel (Theorem 2.1),
$(\hat f_k) \in \ell^2$, so by Riesz–Fischer (Theorem 2.3) the series converges to
some $s \in H$. Each partial sum $s_n$ is a finite linear combination of the
$e_k$, so $s_n \in \operatorname{span}\{e_k\}$; since $M$ is closed,
$s = \lim_n s_n \in M$.

Suppose $j \ge 1$. For every $n \ge j$, orthonormality gives
$\langle s_n, e_j\rangle = \hat f_j$; hence $\lim_n \langle s_n, e_j\rangle =
\hat f_j$. Continuity of the inner product (Proposition 2.6 of Chapter 3) and
$s_n \to s$ give $\langle s, e_j\rangle = \hat f_j = \langle f, e_j\rangle$, so
$\langle f - s, e_j\rangle = 0$ for all $j$. Thus $f - s \perp
\operatorname{span}\{e_k\}$. Suppose $m \in M$. Then there exist $m_n \in
\operatorname{span}\{e_k\}$ with $m_n \to m$; continuity of the inner product
gives $\langle f - s, m\rangle = \lim_n \langle f - s, m_n\rangle = 0$, so
$f - s \perp M$, i.e. $f - s \in M^\perp$.

We have $f = s + (f - s)$ with $s \in M$ and $f - s \in M^\perp$. By the uniqueness
of the orthogonal decomposition (Theorem 4.3 of Chapter 3), $s = P_M f$. Since
$s_n \to s$, the Fourier series $\sum_k \hat f_k e_k$ converges to $P_M f$.
$\blacksquare$

> **Reading.** The Fourier series *always* converges (in $H$) — but to the shadow
> of $f$ on the closed span of the system, not necessarily to $f$. The closed span
> is the set of limits of finite combinations of the $e_k$; infinite series enter only
> as such limits (via Riesz–Fischer). The series recovers $f$ exactly iff the
> projection is the identity, i.e. iff the span is dense. That "iff" is the next
> section.

---

## 3. Complete orthonormal systems (orthonormal bases)

### Definition 3.1 (orthonormal basis)
An orthonormal system $(e_k)$ in a Hilbert space $H$ is **complete**, or an
**orthonormal basis (ONB)**, if its closed span is all of $H$ (Definition 2.4):
$\overline{\operatorname{span}}\{e_k\} = H$.

### Theorem 3.2 (characterizations of completeness)
For an orthonormal system $(e_k)_{k\ge1}$ in a Hilbert space $H$, the following are
equivalent:

1. **(basis)** $(e_k)$ is complete, i.e. $\overline{\operatorname{span}}\{e_k\} =
   H$;
2. **(expansion)** $f = \sum_k \langle f, e_k\rangle e_k$ for every $f \in H$;
3. **(Parseval)** $\|f\|^2 = \sum_k |\langle f, e_k\rangle|^2$ for every $f$;
4. **(generalized Parseval)** $\langle f,g\rangle = \sum_k \langle f,e_k\rangle
   \overline{\langle g, e_k\rangle}$ for all $f,g$;
5. **(totality)** the only $f$ with $\langle f, e_k\rangle = 0$ for all $k$ is
   $f = 0$; i.e. $\{e_k\}^\perp = \{0\}$.

*Proof.* We need to show that (1)–(5) are equivalent. Write $M :=
\overline{\operatorname{span}}\{e_k\}$ and, for each $f \in H$, write $\hat f_k :=
\langle f, e_k\rangle$ and $s := \sum_k \hat f_k e_k$. By Theorem 2.6, the series
defining $s$ converges in $H$ and $s = P_M f$. By Corollary 2.2, $(\hat f_k) \in
\ell^2$, so Riesz–Fischer (Theorem 2.3) gives $\|P_M f\|^2 = \|s\|^2 = \sum_k
|\hat f_k|^2$.

*(1)$\Leftrightarrow$(2).* Suppose (1), i.e. $M = H$. Suppose $f \in H$. Then
$f \in M$, so Theorem 4.4(3) of Chapter 3 gives $P_M f = f$. Thus $f = \sum_k
\hat f_k e_k$, which is (2).

Conversely, suppose (2). Suppose $f \in H$. Then $f = \sum_k \hat f_k e_k =
P_M f$, so $f \in M$. Hence $H \subseteq M$. Since $M \subseteq H$ always, $M =
H$, which is (1).

*(2)$\Rightarrow$(3).* Suppose (2), and suppose $f \in H$. Then $f = s = P_M f$,
so $\|f\|^2 = \|P_M f\|^2 = \sum_k |\hat f_k|^2$ by Corollary 2.2 and
Riesz–Fischer (Theorem 2.3), which is (3).

*(3)$\Rightarrow$(2).* Suppose (3), and suppose $f \in H$. By the Pythagorean
identity for projections (Theorem 4.4(2) of Chapter 3),
$$
\|f - P_M f\|^2 = \|f\|^2 - \|P_M f\|^2 = \|f\|^2 - \sum_k |\hat f_k|^2 = 0,
$$
where the middle equality used Corollary 2.2 and Riesz–Fischer as above and the
last equality is (3). Thus $P_M f = f$, i.e. $f = \sum_k \hat f_k e_k$, which is
(2).

*(2)$\Rightarrow$(4).* Suppose (2), and suppose $f,g \in H$. Then $f = \sum_k
\hat f_k e_k$. Continuity of the inner product (Proposition 2.6 of Chapter 3)
gives
$$
\langle f, g\rangle
= \Big\langle \sum_k \hat f_k e_k,\; g\Big\rangle
= \sum_k \hat f_k \langle e_k, g\rangle
= \sum_k \hat f_k \overline{\langle g, e_k\rangle},
$$
which is (4).

*(4)$\Rightarrow$(3).* Suppose (4), and suppose $f \in H$. Taking $g = f$ in (4)
yields $\|f\|^2 = \sum_k |\hat f_k|^2$, which is (3).

*(1)$\Leftrightarrow$(5).* Write $S := \operatorname{span}\{e_k\}$. We claim
$\{e_k\}^\perp = S^\perp$. Indeed $S^\perp \subseteq \{e_k\}^\perp$ because each
$e_k$ belongs to $S$. Conversely, suppose $f \in \{e_k\}^\perp$ and suppose
$s = \sum_{k=1}^N a_k e_k \in S$. Then $\langle f, s\rangle = \sum_{k=1}^N a_k
\langle f, e_k\rangle = 0$, so $f \in S^\perp$.

By the density test (Corollary 5.4 of Chapter 3), $S$ is dense in $H$ if and only
if $S^\perp = \{0\}$. Density of $S$ means $M = \overline S = H$, i.e. (1); and
$S^\perp = \{e_k\}^\perp$, so $S^\perp = \{0\}$ is exactly (5).

Thus (1)–(5) are equivalent. $\blacksquare$

> **Reading (the test we actually use).** Criteria (2)–(4) are what completeness
> *gives* us — expansions and the energy identity. Criterion (5) is how we *prove*
> completeness in practice: to show a system is a basis, show the only function
> orthogonal to every member is zero. We will verify the trigonometric system this
> way in §5. Note also what (3), Parseval, means statistically: it is exact
> conservation of "energy" (squared norm) between a function and its coordinates —
> no information is lost in passing to coefficients.

### Example 3.3 (an orthonormal system that is not a basis)
In $\ell^2$, let $(e_k)_{k\ge1}$ be the standard system ($e_k$ has a $1$ in slot
$k$ and $0$ elsewhere) and keep only the even-indexed members: $E = (e_2, e_4,
e_6, \dots)$. This is an orthonormal system, and its closed span is
$$
M = \{x \in \ell^2 : x_{2j-1} = 0 \ \text{for all } j\ge1\}
$$
every finite combination of even $e_k$'s lies in $M$, and $M$ is closed (it is
$\{e_1, e_3, \dots\}^\perp$, closed by Proposition 5.2 of Chapter 3), so
$\overline{\operatorname{span}}\,E \subseteq M$; conversely each $x \in M$ is the
limit of its truncations $\sum_{j\le n} x_{2j}e_{2j}$, whose error
$\sum_{j>n}|x_{2j}|^2$ is the tail of a convergent series. The Fourier series of
any $x \in \ell^2$ with respect to $E$ therefore converges to $P_M x$ — the
sequence with its odd entries zeroed out (Theorem 2.6) — not to $x$. For
$x = e_1$ the series is $0 \ne x$, and indeed $e_1$ is a nonzero vector
orthogonal to every member of $E$: totality (5) fails. Completeness of a system
is a genuine hypothesis, not a formality. $\square$

> **Exercise 3.** Deduce from Theorem 3.2 that an orthonormal basis is a *maximal*
> orthonormal system (no orthonormal system properly contains it), and conversely.

---

## 4. Existence: separability and Gram–Schmidt

Do orthonormal bases exist? For the spaces of FDA the answer is yes, and the
reason is that they are *separable*.

### Definition 4.1 (separable)
A metric space is **separable** if it has a countable dense subset.
($\mathbb{R}^n$ — rational points; $\ell^2$ — finitely supported rational
sequences; $L^2[a,b]$ — we will see, polynomials with rational coefficients.)

### Theorem 4.2 (Gram–Schmidt orthonormalization)
Let $X$ be an inner product space and let $x_1, x_2, \dots$ be linearly
independent vectors in $X$ (a finite or infinite sequence). Define
$$
v_1 = x_1,\quad v_n = x_n - \sum_{k=1}^{n-1}\langle x_n, u_k\rangle u_k,\qquad
u_n = \frac{v_n}{\|v_n\|}\ (n\ge1).
$$
Then each $v_n \ne 0$ (so each $u_n$ is defined), $(u_n)$ is orthonormal, and
$\operatorname{span}\{u_1,\dots,u_n\} = \operatorname{span}\{x_1,\dots,x_n\}$ for
every $n$.

*Proof.* Suppose $X$ is an inner product space and $x_1, x_2, \dots$ are linearly
independent in $X$. We need to show, for every $n \ge 1$: (i) $v_n \ne 0$;
(ii) $u_1, \dots, u_n$ is orthonormal; (iii) $\operatorname{span}\{u_1,\dots,u_n\}
= \operatorname{span}\{x_1,\dots,x_n\}$. We induct on $n$.

*Base case $n = 1$.* By linear independence $x_1 \ne 0$, so $v_1 = x_1 \ne 0$ and
$u_1 = v_1/\|v_1\|$ is defined with $\|u_1\| = 1$; and $\operatorname{span}\{u_1\}
= \operatorname{span}\{x_1\}$ because $u_1$ is a nonzero scalar multiple of $x_1$.

*Induction step.* Suppose $n \ge 2$ and that (i)–(iii) hold with $n-1$ in place of
$n$.

*(i).* If $v_n = 0$, then $x_n = \sum_{k=1}^{n-1}\langle x_n, u_k\rangle u_k \in
\operatorname{span}\{u_1,\dots,u_{n-1}\} = \operatorname{span}\{x_1,\dots,x_{n-1}\}$
by the induction hypothesis (iii) — contradicting the linear independence of
$x_1, \dots, x_n$. Thus $v_n \ne 0$, and $u_n = v_n/\|v_n\|$ is defined with
$\|u_n\| = 1$.

*(ii).* Suppose $j \in \{1,\dots,n-1\}$. Linearity in the first slot (I2) and
orthonormality of $u_1,\dots,u_{n-1}$ (induction hypothesis (ii)) give
$$
\langle v_n, u_j\rangle
= \langle x_n, u_j\rangle - \sum_{k=1}^{n-1}\langle x_n, u_k\rangle\,
  \langle u_k, u_j\rangle
= \langle x_n, u_j\rangle - \langle x_n, u_j\rangle = 0 ,
$$
so $u_n \perp u_j$ for every $j < n$; with $\|u_n\| = 1$, the family
$u_1,\dots,u_n$ is orthonormal. (Geometrically, $v_n$ is exactly $x_n$ minus its
projection onto $\operatorname{span}\{u_1,\dots,u_{n-1}\}$, by Proposition 1.2.)

*(iii).* By its defining formula, $v_n$ — hence $u_n$ — is a linear combination of
$x_n$ and $u_1,\dots,u_{n-1}$, and $u_1,\dots,u_{n-1} \in
\operatorname{span}\{x_1,\dots,x_{n-1}\}$ by the induction hypothesis (iii); so
$\operatorname{span}\{u_1,\dots,u_n\} \subseteq \operatorname{span}\{x_1,\dots,
x_n\}$. Conversely, solving the defining formula for $x_n$ gives
$x_n = \|v_n\|\,u_n + \sum_{k=1}^{n-1}\langle x_n, u_k\rangle u_k \in
\operatorname{span}\{u_1,\dots,u_n\}$, and $x_1,\dots,x_{n-1} \in
\operatorname{span}\{u_1,\dots,u_{n-1}\}$ by the induction hypothesis (iii); so
$\operatorname{span}\{x_1,\dots,x_n\} \subseteq \operatorname{span}\{u_1,\dots,
u_n\}$. The two inclusions give (iii).

Thus (i)–(iii) hold for every $n$ by induction. $\blacksquare$

### Theorem 4.3 (separable $\iff$ countable orthonormal basis)
A Hilbert space $H \ne \{0\}$ has a countable orthonormal basis if and only if it
is separable.

*Proof.* Suppose $H \ne \{0\}$ is a Hilbert space.

*($\Leftarrow$).* Suppose $H$ is separable, and let $\{x_n : n \ge 1\}$ be a
countable dense subset (Definition 4.1). We need to produce a countable
orthonormal basis. Delete every $x_n$ that lies in
$\operatorname{span}\{x_1,\dots,x_{n-1}\}$ (for $n = 1$: delete $x_1$ if $x_1 = 0$),
and write $(y_j)$ for the remaining finite or infinite subsequence. The family
$(y_j)$ is nonempty: if every $x_n$ were deleted, then every $x_n$ would lie in
$\{0\}$ by induction, and the closure of $\{x_n\}$ would be $\{0\} \ne H$,
contradicting density.

*The $(y_j)$ are linearly independent with
$\operatorname{span}\{y_j\} = \operatorname{span}\{x_n\}$.* For independence,
suppose $\sum_{i=1}^m \alpha_i y_{j_i} = 0$ with $j_1 < \dots < j_m$ and some
$\alpha_i \ne 0$; take the largest such $i$. Solving for $y_{j_i}$ shows
$y_{j_i} \in \operatorname{span}\{y_{j_1},\dots,y_{j_{i-1}}\}$, and these vectors
are among the predecessors of $y_{j_i}$ in the original list — so $y_{j_i}$ would
have been deleted, a contradiction. For the span: each $y_j$ is some $x_n$, so
$\operatorname{span}\{y_j\} \subseteq \operatorname{span}\{x_n\}$; conversely, by
induction on $n$, each $x_n$ lies in $\operatorname{span}\{y_j\}$ — either $x_n$
was kept, or $x_n \in \operatorname{span}\{x_1,\dots,x_{n-1}\}$ and each of
$x_1,\dots,x_{n-1}$ already lies in $\operatorname{span}\{y_j\}$ by the induction
hypothesis.

Apply Gram–Schmidt (Theorem 4.2) to $(y_j)$: the result is a countable
orthonormal system $(u_j)$ with $\operatorname{span}\{u_j\} =
\operatorname{span}\{y_j\} = \operatorname{span}\{x_n\}$. This span contains the
dense set $\{x_n\}$, so $\overline{\operatorname{span}}\{u_j\} = H$. By
Definition 3.1, $(u_j)$ is a countable orthonormal basis of $H$.

*($\Rightarrow$).* Suppose $(e_k)_{k \in K}$ is a countable orthonormal basis of
$H$, with $K$ finite or $K = \mathbb{N}$. We need to exhibit a countable dense
subset of $H$. Take $D_0 \subseteq \mathbb{F}$ countable and dense: $\mathbb{Q}$
if $\mathbb{F} = \mathbb{R}$, and $\mathbb{Q}+i\mathbb{Q}$ if $\mathbb{F} =
\mathbb{C}$ (dense because both coordinates of $\mathbb{C} = \mathbb{R}^2$ can be
approximated by rationals). Let
$$
D := \Big\{ \textstyle\sum_{k=1}^{n} q_k e_k \;:\; n \in \mathbb{N},\ n \le |K|,\
q_k \in D_0 \Big\},
$$
a countable union (over $n$) of countable sets, hence countable.

$D$ is dense: suppose $f \in H$ and $\varepsilon > 0$. By the expansion criterion
(Theorem 3.2(2)), $f = \sum_{k} \hat f_k e_k$, so there is an $n$ with
$\big\|f - \sum_{k\le n}\hat f_k e_k\big\| < \varepsilon/2$ (if $K$ is finite,
$n = |K|$ makes the sum exact). Choose $q_k \in D_0$ with
$|\hat f_k - q_k|^2 < \varepsilon^2/(4n)$ for $k \le n$; then orthonormality and
Pythagoras (Proposition 2.4 of Chapter 3) give
$$
\Big\|\sum_{k\le n}\hat f_k e_k - \sum_{k\le n} q_k e_k\Big\|^2
= \sum_{k\le n}|\hat f_k - q_k|^2 < \varepsilon^2/4 .
$$
By the triangle inequality, $\big\|f - \sum_{k\le n} q_k e_k\big\| < \varepsilon$,
and $\sum_{k\le n} q_k e_k \in D$. Thus $D$ is a countable dense subset, and $H$
is separable. $\blacksquare$

> **In practice.** Separability is the quiet hypothesis that makes computation
> possible: it guarantees a *countable* coordinate system, so a function is a
> sequence of numbers and a finite truncation is a finite vector. Every function
> space in this book — $\ell^2$, $L^2[a,b]$, the Sobolev spaces behind splines —
> is separable, which is why FDA reduces, faithfully, to numerical linear algebra
> on coefficient vectors.

> **Exercise 4.** Prove $\ell^2$ is separable by exhibiting a countable dense set.
> (Hint: finitely supported sequences with entries in $\mathbb{Q}+i\mathbb{Q}$.)

---

## 5. The trigonometric system and classical Fourier series

We now exhibit a concrete orthonormal basis of $L^2[0,1]$ and reap the classical
Fourier theory as a special case.

### Proposition 5.1 (the trigonometric system is orthonormal)
On the complex Hilbert space $L^2[0,1]$ (with $\langle f,g\rangle = \int_0^1
f\overline g$), the functions
$$
\varphi_n(t) = e^{2\pi i n t}, \qquad n \in \mathbb{Z},
$$
form an orthonormal system.

*Proof.* $\langle \varphi_n, \varphi_m\rangle = \int_0^1 e^{2\pi i (n-m)t}\,dt$,
since the integrand is $\varphi_n\overline{\varphi_m} = e^{2\pi int}\,
e^{-2\pi imt} = e^{2\pi i(n-m)t}$ (Prop. 8.4(1),(2) of Ch. 1). For $n = m$ the
integral is $1$; for $n \ne m$ it equals $\big[\frac{e^{2\pi i(n-m)t}}
{2\pi i (n-m)}\big]_0^1 = 0$ since $e^{2\pi i(n-m)} = 1$ — the componentwise
integral, the antiderivative of $e^{i\omega t}$, and $e^{2\pi i k} = 1$ are all
Prop. 8.4 of Ch. 1. $\blacksquare$

### Theorem 5.2 (completeness of the trigonometric system)
$(\varphi_n)_{n\in\mathbb{Z}}$ is an orthonormal **basis** of $L^2[0,1]$.

*Proof.* By Definition 3.1 we need to show $\overline{\operatorname{span}}
\{\varphi_n\} = L^2[0,1]$ — that is, that the **trigonometric polynomials**
$T := \operatorname{span}\{\varphi_n : n \in \mathbb{Z}\}$ are dense in
$L^2[0,1]$.

*Step 1 (continuous periodic functions are dense in $L^2[0,1]$).* Suppose $f \in
C[0,1]$ and $\varepsilon \in (0,1)$. Let $f_\varepsilon$ agree with $f$ on
$[0, 1-\varepsilon]$ and run linearly from $f(1-\varepsilon)$ to $f(0)$ on
$[1-\varepsilon, 1]$. Then $f_\varepsilon$ is continuous with
$f_\varepsilon(1) = f(0) = f_\varepsilon(0)$ — periodic. On $[1-\varepsilon,1]$
both $|f| \le \|f\|_\infty$ and $|f_\varepsilon| \le \|f\|_\infty$ (the linear
segment runs between two values of $f$), so $|f - f_\varepsilon| \le
2\|f\|_\infty$ there, while $f - f_\varepsilon = 0$ elsewhere; hence
$$
\|f - f_\varepsilon\|_2^2 = \int_{1-\varepsilon}^{1} |f - f_\varepsilon|^2
\le 4\|f\|_\infty^2\,\varepsilon \xrightarrow[\varepsilon \to 0]{} 0 .
$$
So continuous periodic functions are $\|\cdot\|_2$-dense in $C[0,1]$; and
$C[0,1]$ is dense in $L^2[0,1]$ by (L2) of the working interface (Assumption 3.3
of Chapter 3). Chaining the two approximations with the triangle inequality:
continuous periodic functions are dense in $L^2[0,1]$.

*Step 2 (trigonometric polynomials are uniformly dense among continuous periodic
functions — the one imported fact).* **Fejér's theorem**, the classical import
flagged in the Prerequisites and the only step of this proof not proved in this
book, states: for a continuous $1$-periodic $g$, the Cesàro means of its Fourier
partial sums — which are trigonometric polynomials — converge to $g$
**uniformly**. In particular, for every such $g$ and $\varepsilon > 0$ there is a
$p \in T$ with $\|g - p\|_\infty < \varepsilon$. Since $\|h\|_2^2 = \int_0^1|h|^2
\le \|h\|_\infty^2$, uniform approximation implies $\|\cdot\|_2$-approximation.

*Step 3 (chain and conclude).* Suppose $h \in L^2[0,1]$ and $\varepsilon > 0$.
By Step 1, take a continuous periodic $g$ with $\|h - g\|_2 < \varepsilon/2$; by
Step 2, take $p \in T$ with $\|g - p\|_2 \le \|g - p\|_\infty < \varepsilon/2$.
Then $\|h - p\|_2 < \varepsilon$. Thus $T$ is dense in $L^2[0,1]$, i.e.
$\overline{\operatorname{span}}\{\varphi_n\} = L^2[0,1]$, and $(\varphi_n)$ is an
orthonormal basis by Definition 3.1. (Equivalently, in the language of the
totality test: density of $T$ gives $\{\varphi_n\}^\perp = T^\perp = \{0\}$ by
the density test, Corollary 5.4 of Chapter 3 — criterion (5) of Theorem 3.2.)
$\blacksquare$

### Corollary 5.3 (classical Fourier series and Parseval)
Every $f \in L^2[0,1]$ has the **Fourier expansion**, convergent in $L^2$,
$$
f = \sum_{n\in\mathbb{Z}} \hat f_n\, \varphi_n, \qquad
\hat f_n = \int_0^1 f(t)\, e^{-2\pi i n t}\,dt,
$$
and **Parseval's identity** holds:
$\displaystyle \int_0^1 |f|^2 = \sum_{n\in\mathbb{Z}} |\hat f_n|^2$.

*Proof.* Immediate from Theorem 5.2 and the expansion/Parseval equivalences of
Theorem 3.2. $\blacksquare$

### Example 5.4 (Parseval computes $\sum 1/n^2 = \pi^2/6$)

> **⏭️ Skippable.** A cultural payoff, not a dependency. (Ch10 reuses the *value*
> $\sum 1/n^2 = \pi^2/6$ as a standard fact when checking the Brownian eigenvalue
> sum, but it does not use this example.)

Take $f(t) = t$ on $[0,1]$. Then $\hat f_0 = \int_0^1 t\,dt = \tfrac12$, and for
$n \ne 0$, integration by parts gives
$$
\hat f_n = \int_0^1 t\,e^{-2\pi i n t}\,dt
= \Big[\frac{t\,e^{-2\pi i n t}}{-2\pi i n}\Big]_0^1
- \int_0^1 \frac{e^{-2\pi i n t}}{-2\pi i n}\,dt
= \frac{1}{-2\pi i n} = \frac{i}{2\pi n},
$$
since $e^{-2\pi i n} = 1$ and the remaining integral vanishes (it is
$\langle \varphi_0, \varphi_n\rangle$ up to a constant — the $n \ne m$ computation
of Proposition 5.1). So $|\hat f_n|^2 =
\tfrac{1}{4\pi^2 n^2}$ for $n\ne 0$. Parseval reads
$$
\int_0^1 t^2\,dt = \frac13 = |\hat f_0|^2 + \sum_{n\ne 0}\frac{1}{4\pi^2 n^2}
= \frac14 + \frac{2}{4\pi^2}\sum_{n=1}^\infty \frac1{n^2}.
$$
Hence $\tfrac13 - \tfrac14 = \tfrac{1}{12} = \tfrac{1}{2\pi^2}\sum_{n\ge1} n^{-2}$,
giving the famous
$$
\sum_{n=1}^\infty \frac{1}{n^2} = \frac{\pi^2}{6}. \qquad\square
$$

> **Reading (for the theorist).** A purely geometric statement — "the energy of a
> function equals the energy of its coordinates" — evaluates a number-theoretic
> series. This is the explanatory power of the Hilbert-space viewpoint: Parseval is
> the Pythagorean theorem with infinitely many legs, and Euler's identity is one
> instance.

> **In practice (the Fourier basis representation of functional data).** Truncating
> to $|n| \le N$ gives $s_N = P_{M_N}f$, the *best* approximation of $f$ by
> frequencies up to $N$ (Prop. 1.2) — i.e. a **smoother** that keeps low
> frequencies and discards high ones. Representing each datum $f_i$ by its first
> $2N+1$ Fourier coefficients turns a sample of curves into a matrix of numbers,
> on which ordinary multivariate methods run. This is the classical "basis
> expansion" workflow of applied FDA. Two cautions the theory makes precise: (i)
> convergence is in $L^2$, **not** necessarily pointwise — near a jump the partial
> sums overshoot (the *Gibbs phenomenon*); (ii) the Fourier basis is fixed in
> advance, whereas Chapter 10's functional PCA will derive a basis *from the data*,
> optimal for the sample at hand.

> **Exercise 5.** Show the real trigonometric system $\{1\} \cup \{\sqrt2\cos
> 2\pi k t,\ \sqrt2\sin 2\pi k t : k\ge1\}$ is orthonormal in the real $L^2[0,1]$.
> (It is the real repackaging of $(\varphi_n)$, hence also a basis.)
>
> **Exercise 6.** Apply Parseval to the real Fourier series of the square wave
> $f(t) = \operatorname{sign}(\sin 2\pi t)$ to evaluate $\sum_{k\ge0}
> (2k+1)^{-2} = \pi^2/8$.
>
> **Exercise 7.** Show $\|f - s_N\|^2 = \sum_{|n|>N}|\hat f_n|^2 \to 0$, and that
> for $1$-periodic $f \in C^1$ the rate is $\|f - s_N\| = O(1/N)$. (Hint: integrate
> by parts to get $\hat f_n = \widehat{f'}_n/(2\pi i n)$; smoother data $\Rightarrow$
> faster decay $\Rightarrow$ fewer coordinates.)

---

## 6. A second basis: Legendre polynomials

The trigonometric basis is not the only one, and a different choice suits
different data. Applying Gram–Schmidt to the monomials produces the orthogonal
polynomials.

### Example 6.1 (Legendre polynomials)

> **⏭️ Skippable (with Thm 6.2).** A *second* concrete orthonormal basis. The
> trigonometric system already carries the practitioner intuition ("a function
> becomes a list of coefficients"), and KL later builds its own basis, so no
> specific basis is load-bearing. Nothing downstream depends on Legendre — Ch5's
> density theorem *backs* this result, not the other way around.

In $L^2[-1,1]$, the monomials $1, t, t^2, \dots$ are linearly independent. Gram–
Schmidt (Theorem 4.2) yields an orthonormal sequence $(p_k)$, the **normalized
Legendre polynomials**. The first three:
$$
p_0 = \tfrac{1}{\sqrt2}, \qquad
p_1 = \sqrt{\tfrac32}\,t, \qquad
p_2 = \sqrt{\tfrac{45}{8}}\,\big(t^2 - \tfrac13\big),
$$
computed from $\|1\|^2 = 2$, $\langle t,1\rangle = 0$, $\|t\|^2 = \tfrac23$, and
$\langle t^2, 1\rangle = \tfrac23$, $\langle t^2, t\rangle = 0$. $\square$

> **Exercise 8.** Carry out the Gram–Schmidt computation to verify $p_0, p_1, p_2$
> above, including the normalization $\|t^2 - \tfrac13\|^2 = \tfrac{8}{45}$.

### Theorem 6.2 (Legendre completeness)

> **⏭️ Skippable.** Travels with Example 6.1; not cited downstream.

$(p_k)_{k\ge0}$ is an orthonormal basis of $L^2[-1,1]$.

*Proof.* We need to show $\overline{\operatorname{span}}\{p_k\} = L^2[-1,1]$
(Definition 3.1). By the span preservation of Gram–Schmidt (Theorem 4.2),
$\operatorname{span}\{p_k : k \ge 0\} = \operatorname{span}\{t^k : k \ge 0\}$ —
the polynomials. The **Weierstrass approximation theorem** — the second classical
import flagged in the Prerequisites — states that polynomials are dense in
$(C[-1,1], \|\cdot\|_\infty)$. Since $\|h\|_2^2 = \int_{-1}^1 |h|^2 \le
2\|h\|_\infty^2$, i.e. $\|h\|_2 \le \sqrt2\,\|h\|_\infty$, they are then
$\|\cdot\|_2$-dense in $C[-1,1]$; and $C[-1,1]$ is dense in $L^2[-1,1]$ by (L2)
of Assumption 3.3 of Chapter 3. Chaining the two approximations with the triangle
inequality (as in Step 3 of Theorem 5.2), the polynomials are dense in
$L^2[-1,1]$. Thus $\overline{\operatorname{span}}\{p_k\} = L^2[-1,1]$, and
$(p_k)$ is an orthonormal basis. $\blacksquare$

> **In practice.** Expanding functional data in a few Legendre (or, on $[0,1]$,
> shifted Legendre) polynomials is **orthogonal polynomial regression**: a smooth,
> low-degree representation, well suited to gently varying curves with no
> periodicity. Splines (Chapter 11) provide yet another basis, better for local
> features. The point of the abstract theory is that *all* of these are the same
> construction — an orthonormal basis and its Fourier coefficients — so one set of
> theorems (Bessel, Parseval, projection) serves them all.

---

## 7. The structure theorem: every separable Hilbert space is $\ell^2$

We can now state the result that makes "abstract" Hilbert space concrete.

### Theorem 7.1 (coordinate isomorphism)
Let $(e_k)_{k\ge1}$ be an orthonormal basis of a Hilbert space $H$. The
**coordinate map**
$$
U : H \to \ell^2, \qquad U f = \big(\langle f, e_k\rangle\big)_{k\ge1},
$$
is a **unitary isomorphism**: it is linear, bijective, and inner-product
preserving, $\langle Uf, Ug\rangle_{\ell^2} = \langle f, g\rangle_H$ (in
particular $\|Uf\|_{\ell^2} = \|f\|_H$).

*Proof.* Suppose $(e_k)_{k\ge1}$ is an orthonormal basis of a Hilbert space $H$.
We need to show: (i) $Uf \in \ell^2$ for every $f \in H$, so $U$ is well defined;
(ii) $U$ is linear; (iii) $U$ preserves inner products; (iv) $U$ is injective;
(v) $U$ is surjective.

*(i).* Bessel's inequality (Theorem 2.1): $\sum_k |\langle f, e_k\rangle|^2 \le
\|f\|^2 < \infty$, so $Uf \in \ell^2$.

*(ii).* Each coordinate map $f \mapsto \langle f, e_k\rangle$ is linear by (I2)
of Chapter 3, so $U(\lambda f + g) = \lambda\,Uf + Ug$ coordinatewise.

*(iii).* This is generalized Parseval, Theorem 3.2(4) — available because
$(e_k)$ is complete: $\langle Uf, Ug\rangle_{\ell^2} = \sum_k \hat f_k
\overline{\hat g_k} = \langle f, g\rangle_H$.

*(iv).* Taking $g = f$ in (iii) gives the isometry $\|Uf\|_{\ell^2} = \|f\|_H$.
If $Uf = Ug$ then, by (ii), $\|f - g\|_H = \|U(f-g)\|_{\ell^2} = 0$, so $f = g$.

*(v).* Suppose $(a_k) \in \ell^2$. By Riesz–Fischer (Theorem 2.3) the series
$f := \sum_k a_k e_k$ converges in $H$. Suppose $j \ge 1$. Continuity of the
inner product (Proposition 2.6 of Chapter 3) and orthonormality give
$\langle f, e_j\rangle = \lim_n \sum_{k\le n} a_k \langle e_k, e_j\rangle = a_j$
(Exercise 9 works this out), so $Uf = (a_k)$.

Thus $U$ is a linear, bijective, inner-product-preserving map: a unitary
isomorphism. $\blacksquare$

> **Exercise 9.** Fill in the surjectivity step: given $(a_k)\in\ell^2$, verify
> directly that $f = \sum_k a_k e_k$ has $\langle f, e_j\rangle = a_j$.
>
> **Exercise 10.** Interpret generalized Parseval (Theorem 3.2(4)) as the statement
> "$U$ preserves inner products": $\langle f,g\rangle_H = \langle Uf, Ug
> \rangle_{\ell^2}$. What does setting $g = f$ recover?

### Corollary 7.2 (uniqueness of separable Hilbert space)
Every separable infinite-dimensional Hilbert space is unitarily isomorphic to
$\ell^2$. In particular,
$$
L^2[0,1] \;\cong\; \ell^2 .
$$
All such spaces are "the same" Hilbert space, differing only in the costume their
elements wear (functions, sequences, …).

*Proof.* Suppose $H$ is a separable infinite-dimensional Hilbert space. By
Theorem 4.3, $H$ has a countable orthonormal basis $(e_k)$. The basis must be
infinite: a finite orthonormal basis $e_1,\dots,e_N$ would give $H =
\overline{\operatorname{span}}\{e_1,\dots,e_N\} = \operatorname{span}\{e_1,\dots,
e_N\}$ (finite-dimensional subspaces are closed, Corollary 6.4 of Chapter 2),
making $\dim H \le N$ — contradicting infinite-dimensionality. By Theorem 7.1,
the coordinate map $U : H \to \ell^2$ is a unitary isomorphism. Thus $H \cong
\ell^2$.

For $H = L^2[0,1]$: the trigonometric system is a countable orthonormal basis
(Theorem 5.2), so $L^2[0,1]$ is separable by Theorem 4.3; and it is
infinite-dimensional because the $\varphi_n$ are infinitely many pairwise
orthogonal unit vectors, hence linearly independent (Exercise 6 of Chapter 3).
Thus $L^2[0,1] \cong \ell^2$. $\blacksquare$

> **Reading (why FDA is computable — and what is lost).** Corollary 7.2 is the
> theoretical license for everything practical. A datum $f \in L^2[0,1]$ — an
> infinite-dimensional object — *is*, faithfully and without loss, a coordinate
> sequence $(\hat f_k) \in \ell^2$; truncating to the first $N$ coordinates is
> honest approximation with controlled error $\|f - s_N\|^2 = \sum_{k>N}|\hat
> f_k|^2$ (Prop. 1.2). This is precisely why a continuum of methods designed for
> $\mathbb{R}^N$ transfer to functional data. The isomorphism is *isometric*, so it
> preserves all the geometry — distances, angles, projections — that Part II will
> use. What the bare isomorphism does **not** preserve is structure beyond the
> inner product: pointwise values (evaluation is discontinuous, Ch. 1), derivatives
> (smoothness), and — crucially for Part III — the action of warping the $x$-axis.
> Those extra structures are exactly what later chapters must add back by hand.

---

## 8. What we built, and the bridge to Chapter 5

We converted projection into coordinates:

- **Fourier coefficients** $\hat f_k = \langle f, e_k\rangle$, with the partial sum
  $s_n$ the *best approximation* in $\operatorname{span}\{e_1,\dots,e_n\}$
  (Prop. 1.2);
- **Bessel** $\sum_k|\hat f_k|^2 \le \|f\|^2$ (coordinates are square-summable) and
  **Riesz–Fischer** (every $\ell^2$ coordinate vector reassembles into a function),
  with the Fourier series converging to the **projection onto the closed span**
  (Theorem 2.6);
- the **completeness theorem** (Theorem 3.2) — basis $\Leftrightarrow$ expansion
  $\Leftrightarrow$ Parseval $\Leftrightarrow$ totality — with totality as the
  working test;
- existence via **separability and Gram–Schmidt** (§4), and the concrete
  **trigonometric** and **Legendre** bases (§5–§6), the latter giving
  $\sum 1/n^2 = \pi^2/6$ from Parseval;
- the **structure theorem** $H \cong \ell^2$ (Theorem 7.1), so $L^2[0,1]$ is
  $\ell^2$ in disguise — the bridge from geometry to computation.

**The debt we have incurred.** Three times now we have *used* facts about
$L^2[a,b]$ that we have not yet proved — precisely the axioms of the working
interface (Assumption 3.3 of Ch. 3): that it is **complete** (L1) (so Riesz–Fischer
applies), that it is the **completion of $C[a,b]$** (L2) (so continuous functions
are dense), and that this density makes the trigonometric and Legendre systems
complete. All three rest on building $L^2$ properly — which requires replacing the
Riemann integral with the **Lebesgue integral**, the only integral under which the
limit theorems behave and the space comes out complete. Chapter 5 pays this debt:
it constructs the Lebesgue spaces $L^p[a,b]$, proves $L^2$ is a separable Hilbert
space with the dense subsets we have been assuming, and states Hölder and Minkowski
in their final form. With $L^2$ rigorously in hand, Part I turns to **operators**
(Chapter 6) — and once we can diagonalize the right operator (Chapter 7), the
*data themselves* will hand us an orthonormal basis, and statistics on functions
begins.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** Orthonormality gives $\big\|\sum_k a_k e_k\big\|^2 = \sum_{j,k}
a_k\overline{a_j}\langle e_k,e_j\rangle = \sum_k |a_k|^2$. Then
$$
\Big\|f - \sum_k a_k e_k\Big\|^2 = \|f\|^2 - \sum_k\big(a_k\overline{\hat f_k} +
\overline{a_k}\hat f_k\big) + \sum_k|a_k|^2 = \|f\|^2 - \sum_k|\hat f_k|^2 +
\sum_k |a_k - \hat f_k|^2 ,
$$
by completing the square. This is minimized exactly when $a_k = \hat f_k$ for all
$k$ (making the last sum $0$), and the minimum value is $\|f\|^2 - \sum_k|\hat
f_k|^2$, recovering Proposition 1.2(2)–(3) and its uniqueness. $\blacksquare$

**Exercise 2 (orthonormal sequences expose non-compactness).** *Statement:* In an
infinite-dimensional Hilbert space, an orthonormal sequence $(e_k)$ has $\|e_k -
e_m\| = \sqrt2$ for $k\ne m$ (so no convergent subsequence), yet $\langle e_k, g
\rangle \to 0$ for every fixed $g$. *Solution:* $\|e_k - e_m\|^2 = \|e_k\|^2 +
\|e_m\|^2 = 2$ by Pythagoras. Thus $(e_k)$ lies in the closed unit ball but is not
Cauchy on any subsequence — a direct witness to Riesz's theorem (Ch. 2,
Theorem 7.3) that the unit ball is non-compact. The convergence $\langle e_k, g
\rangle \to 0$ is Corollary 2.2 (Bessel). (So $e_k \to 0$ *weakly* but not in norm
— the prototype of weak convergence, which we meet again in Chapter 6.)
$\blacksquare$

**Exercise 3.** If $(e_k)$ is a basis and $u$ is a unit vector orthogonal to every
$e_k$, then $u \in \{e_k\}^\perp = \{0\}$ by Theorem 3.2(5), contradiction — so no
orthonormal system strictly contains it; it is maximal. Conversely, if $(e_k)$ is
maximal but not complete, then $\{e_k\}^\perp \ne \{0\}$ contains a unit vector
$u$, and $(e_k)\cup\{u\}$ is a strictly larger orthonormal system — contradicting
maximality. So maximal $\Leftrightarrow$ complete. $\blacksquare$

**Exercise 4 ($\ell^2$ is separable).** The set $D$ of sequences that are
eventually $0$ with each nonzero entry in $\mathbb{Q}+i\mathbb{Q}$ is countable
(a countable union over the support length of countable sets). Given $x\in\ell^2$
and $\varepsilon>0$, pick $N$ with $\sum_{k>N}|x_k|^2 < \varepsilon^2/2$, then
rationals $q_k$ ($k\le N$) with $\sum_{k\le N}|x_k - q_k|^2 < \varepsilon^2/2$; the
sequence $q = (q_1,\dots,q_N,0,\dots)\in D$ has $\|x - q\|_2 < \varepsilon$. So $D$
is dense and $\ell^2$ separable. $\blacksquare$

**Exercise 5.** Using $\cos\alpha = \tfrac12(e^{i\alpha}+e^{-i\alpha})$, $\sin
\alpha = \tfrac1{2i}(e^{i\alpha}-e^{-i\alpha})$ with $\alpha = 2\pi k t$, each real
function is a combination of $\varphi_{\pm k}$. Direct integration gives $\int_0^1
\cos2\pi k t\,\cos2\pi\ell t\,dt = \tfrac12\delta_{k\ell}$, the same for sines, and
$\int_0^1\cos2\pi kt\,\sin2\pi\ell t\,dt = 0$ (odd/even symmetry), while $\int_0^1
1\,dt = 1$. The factors $\sqrt2$ normalize the cosines and sines to unit norm; the
constant $1$ already has unit norm. Orthonormality follows. $\blacksquare$

**Exercise 6.** The odd square wave $f(t) = \operatorname{sign}(\sin 2\pi t)$ has
real Fourier sine series $f(t) = \frac4\pi\sum_{k\ge0}\frac{\sin(2\pi(2k+1)t)}
{2k+1}$. With the orthonormal sines $\sqrt2\sin2\pi m t$, the coefficient of the
$(2k+1)$-th is $\frac4\pi\cdot\frac1{2k+1}\cdot\frac1{\sqrt2}$, and Parseval gives
$\|f\|^2 = \int_0^1 1\,dt = 1 = \sum_{k\ge0}\big(\tfrac{4}{\pi\sqrt2(2k+1)}\big)^2
= \frac{8}{\pi^2}\sum_{k\ge0}\frac1{(2k+1)^2}$. Hence $\sum_{k\ge0}(2k+1)^{-2} =
\pi^2/8$. $\blacksquare$

**Exercise 7 (a data-flavored truncation bound).** *Statement:* For $f \in
L^2[0,1]$ with Fourier coefficients $(\hat f_n)$ and $s_N = \sum_{|n|\le N}\hat f_n
\varphi_n$, show $\|f - s_N\|^2 = \sum_{|n|>N}|\hat f_n|^2 \to 0$, and that if $f$
is continuously differentiable and $1$-periodic then $\|f - s_N\| = O(1/N)$.
*Solution:* the first identity is Prop. 1.2(3) in the limit (the tail of a
convergent series, $\to 0$). For the rate, integration by parts gives $\hat f_n =
\widehat{f'}_n/(2\pi i n)$, so $|\hat f_n|^2 = |\widehat{f'}_n|^2/(4\pi^2 n^2)$;
since $1/n^2 \le 1/N^2$ for $|n| > N$,
$\sum_{|n|>N}|\hat f_n|^2 \le \frac{1}{4\pi^2 N^2}\sum_n |\widehat{f'}_n|^2$, and
$\sum_n|\widehat{f'}_n|^2 = \|f'\|_2^2 < \infty$ by Parseval, giving $O(1/N^2)$ in
squared norm, i.e. $O(1/N)$ in norm. (Smoother data $\Rightarrow$ faster coefficient decay $\Rightarrow$ fewer
coordinates needed — the quantitative basis of smoothing.) $\blacksquare$

**Exercise 8 (Legendre check).** $u_0 = 1/\|1\| = 1/\sqrt2$. $v_1 = t - \langle t,
u_0\rangle u_0 = t$ (as $\int_{-1}^1 t\,dt = 0$), $\|t\|^2 = \int_{-1}^1 t^2 =
\tfrac23$, so $u_1 = t/\sqrt{2/3} = \sqrt{3/2}\,t$. $v_2 = t^2 - \langle t^2, u_0
\rangle u_0 - \langle t^2, u_1\rangle u_1 = t^2 - \tfrac13$ (since $\int_{-1}^1 t^2
= \tfrac23$ and $\int_{-1}^1 t^3 = 0$); $\|t^2 - \tfrac13\|^2 = \int_{-1}^1
(t^2-\tfrac13)^2 = \tfrac{8}{45}$, so $u_2 = \sqrt{45/8}\,(t^2 - \tfrac13)$,
matching Example 6.1. $\blacksquare$

**Exercise 9 ($U$ is unitary — surjectivity step).** Given $(a_k)\in\ell^2$, define
$f = \sum_k a_k e_k$, convergent by Riesz–Fischer. For each $j$, $\langle f, e_j
\rangle = \langle \lim_n \sum_{k\le n} a_k e_k,\, e_j\rangle = \lim_n \sum_{k\le n}
a_k\langle e_k, e_j\rangle = a_j$ (continuity of $\langle\cdot, e_j\rangle$). So
$Uf = (a_k)$ and $U$ is onto; with isometry (from generalized Parseval) it is a
unitary isomorphism. $\blacksquare$

**Exercise 10 (generalized Parseval = polarization in coordinates).** From
Theorem 3.2(4), $\langle f, g\rangle = \sum_k \hat f_k\overline{\hat g_k} =
\langle Uf, Ug\rangle_{\ell^2}$: the inner product of two functions equals the
$\ell^2$ inner product of their coordinate sequences. Setting $g=f$ recovers
Parseval; the identity is the statement that $U$ preserves inner products, i.e. is
unitary. $\blacksquare$

---

← [Chapter 3: Inner product & Hilbert spaces](03_hilbert_spaces.md) · [README](README.md) · → [Chapter 5: The Lebesgue spaces $L^p$](05_lebesgue_lp.md)
