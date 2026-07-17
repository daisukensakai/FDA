# Chapter 2 — Normed and Banach Spaces

*Chapter 1 gave us distance, and with it convergence, completeness, and
compactness — but it never once used the fact that functions can be added and
scaled. Statistics cannot survive that omission: the sample mean
$\frac1n\sum f_i$ is pure linear algebra. This chapter installs a **length**
$\|\cdot\|$ on a vector space, compatible with addition and scaling, so that
distance, size, and linear combination are no longer three unrelated notions—they
are governed by one structure. Normed vector spaces that are complete are
**Banach spaces** — the arena in which we may add data, scale data, and take
limits of data without ever leaving home.*

**Prerequisites.** [Chapter 1](01_metric_spaces.md) (metric, convergence,
completeness, compactness, Heine–Borel); undergraduate linear algebra (vector
spaces, subspaces, bases, dimension); the concavity of $\ln$ from calculus; the
complex-scalar facts of §8 of Chapter 1 (modulus arithmetic, completeness of
$\mathbb{F}$, the $\mathbb{F}$-valued function spaces).

> **The spine of the chapter.** One inequality and two theorems. **Minkowski's
> inequality** (Theorem 2.3) is what makes $\|\cdot\|_p$ a genuine norm, and it
> falls out of **Hölder** (Theorem 2.2), which falls out of **Young** (Lemma 2.1)
> — a three-line tower resting on the concavity of $\ln$. **Equivalence of all
> norms in finite dimensions** (Theorem 6.3) explains why $\mathbb{R}^n$ has only
> one geometry but function spaces have many. And **Riesz's theorem** (Theorem
> 7.3) — the closed unit ball is compact *iff* the space is finite-dimensional —
> is the exact dividing line between the world you came from and the world this
> book lives in.

---

## 0. Orientation

A metric tells us how far apart two objects are. A **norm** tells us, in addition,
how *big* a single object is — and insists that size interact correctly with the
algebra of the space:

- scaling a vector by $\lambda$ scales its length by $|\lambda|$;
- the length of a sum never exceeds the sum of the lengths.

These two demands are exactly what is needed for the metric $d(x,y) = \|x-y\|$ to
be **translation-invariant** and **homogeneous**, so that "the distance from $f$
to $g$" equals "the size of the difference $f-g$" — and therefore so that
averaging, centering ($f \mapsto f - \bar f$), and scaling all behave. We build
the structure, populate it with the spaces FDA actually uses ($\ell^p$, $L^p$,
$C[a,b]$), and then ask the two questions that separate finite from infinite
dimensions: *do different norms agree?* (yes, in finite dimensions; no, beyond)
and *is the unit ball compact?* (yes iff finite-dimensional).

---

## 1. Norms and normed spaces

Throughout, $X$ is a vector space over the scalar field $\mathbb{F}$, which is
either $\mathbb{R}$ or $\mathbb{C}$; $|\lambda|$ denotes absolute value
($\mathbb{R}$) or modulus ($\mathbb{C}$).

Chapter 1 proved its concrete results for real scalars, and §8 of Chapter 1
recorded the facts that carry them over $\mathbb{F}$: the arithmetic of
conjugate and modulus (Prop. 8.1 of Ch. 1), the identification $\mathbb{C} =
\mathbb{R}^2$ with the completeness of $\mathbb{F}^n$ and Heine–Borel (Prop.
8.2 of Ch. 1), and the $\mathbb{F}$-valued function spaces $C([a,b],
\mathbb{F})$ (Prop. 8.3 of Ch. 1). These are not idle background. The
**completeness of $\mathbb{F}$** — packaged as completeness of $\mathbb{F}^n$
and Heine–Borel — is exactly what the finite-dimensional theory of §6–§7 rests
on: equivalence of all norms (Theorem 6.3); automatic completeness, closedness
of finite-dimensional subspaces, and Heine–Borel (Corollary 6.4); and the
compactness dichotomy (Theorem 7.3). Over an incomplete scalar field each of
these can fail — a point we return to in the Remark after Theorem 7.3.

### Definition 1.1 (norm, normed space)
A **norm** on $X$ is a function $\|\cdot\| : X \to \mathbb{R}$ such that for all
$x,y \in X$ and $\lambda \in \mathbb{F}$:

- **(N1) Non-negativity:** $\|x\| \ge 0$;
- **(N2) Definiteness:** $\|x\| = 0 \iff x = 0$;
- **(N3) Absolute homogeneity:** $\|\lambda x\| = |\lambda|\,\|x\|$;
- **(N4) Triangle inequality:** $\|x + y\| \le \|x\| + \|y\|$.

The pair $(X, \|\cdot\|)$ is a **normed space**. (As with metrics, (N1) is
implied by the rest: $\|0\| = \|0\,x\| = |0|\,\|x\| = 0$ by (N3), and then
$0 = \|0\| = \|x + (-x)\| \le \|x\| + \|{-x}\| = 2\|x\|$ using (N3) with
$\lambda = -1$.)

### Proposition 1.2 (a norm induces a metric)
If $\|\cdot\|$ is a norm on $X$, then $d(x,y) := \|x - y\|$ is a metric on $X$,
and it is

1. **translation-invariant:** $d(x + a,\, y + a) = d(x,y)$;
2. **absolutely homogeneous:** $d(\lambda x,\, \lambda y) = |\lambda|\,d(x,y)$;

and the norm satisfies the **reverse triangle inequality**
$\big|\,\|x\| - \|y\|\,\big| \le \|x - y\|$.

*Proof.* (M1)–(M2) come from (N1)–(N2); (M3): $\|x-y\| = \|-(y-x)\| = |{-1}|\,
\|y-x\| = \|y-x\|$ by (N3); (M4): $\|x - z\| = \|(x-y) + (y-z)\| \le \|x-y\| +
\|y-z\|$ by (N4). Translation invariance: $(x+a) - (y+a) = x - y$. Homogeneity:
$\|\lambda x - \lambda y\| = \|\lambda(x-y)\| = |\lambda|\,\|x-y\|$ by (N3). The
reverse triangle inequality is Proposition 1.10 of Chapter 1 applied to this
metric (or directly: $\|x\| = \|(x-y)+y\| \le \|x-y\| + \|y\|$, and symmetrically).
$\blacksquare$

> **Reading.** Every normed space is therefore a metric space, and *all* of
> Chapter 1 — convergence, open sets, continuity, completeness, compactness —
> applies verbatim. A normed space is "a metric space whose distance respects the
> vector operations." The two extra properties, translation invariance and
> homogeneity, are precisely what a bare metric lacks: the **discrete metric**
> (Example 1.4 of Ch. 1) is *not* induced by any norm, because (N3) would force
> $d(0, 2x) = \|2x\| = 2\|x\| = 2\,d(0,x)$, whereas the discrete metric gives
> $1 \ne 2 \cdot 1$. Norms are special metrics.

> **Exercise 1.** Deduce the reverse triangle inequality $\big|\|x\|-\|y\|\big|
> \le \|x-y\|$ directly from (N4), and conclude $x \mapsto \|x\|$ is continuous.
>
> **Exercise 2.** Show no norm induces the discrete metric on a nonzero vector
> space. (Hint: compare $\|x\|$ with $\|2x\|$.)

### Example 1.3 (the $p$-norms on $\mathbb{F}^n$)
For $1 \le p < \infty$ and $x = (x_1,\dots,x_n) \in \mathbb{F}^n$, set
$$
\|x\|_p = \Big(\sum_{i=1}^n |x_i|^p\Big)^{1/p}, \qquad
\|x\|_\infty = \max_{1\le i \le n} |x_i|.
$$
(N1)–(N3) are immediate from the corresponding properties of $|\cdot|$
(multiplicativity, Prop. 8.1 of Ch. 1, gives (N3)); (N4) for $p = 1, \infty$ is the scalar
triangle inequality (Prop. 8.1 of Ch. 1) summed/maximized, exactly as in Exercise 2 of
Ch. 1 (which did the real case). For general $p$, (N4) is **Minkowski's
inequality**, proved in §2. The cases $p = 1, 2, \infty$ are the running cast: $\|\cdot\|_2$ is the
Euclidean length of Chapter 1. $\square$

> **Exercise 3.** Show $\|x\|_p \to \|x\|_\infty$ as $p \to \infty$ for fixed
> $x \in \mathbb{F}^n$ — the reason "$\infty$" names the max norm. (Hint: squeeze
> $M \le \|x\|_p \le n^{1/p}M$ where $M = \|x\|_\infty$.)

### Example 1.4 (the supremum norm on $C[a,b]$)
On $C[a,b]$, the space of continuous $f : [a,b] \to \mathbb{F}$, define
$\|f\|_\infty = \sup_{t}|f(t)| = \max_t |f(t)|$. This is a norm (the metric
$d_\infty$ of Chapter 1 is $\|f-g\|_\infty$; over $\mathbb{F}$ the sup is
attained and $d_\infty$ is a metric by Prop. 8.3 of Ch. 1), and the
integral quantities
$\|f\|_1 = \int_a^b |f|$ and $\|f\|_2 = (\int_a^b |f|^2)^{1/2}$ are norms too
(their triangle inequalities are proved in Appendix B), inducing the metrics
$d_1, d_2$ of Chapter 1. $\square$

---

## 2. The three fundamental inequalities

Everything that makes the $p$-norms work — and much of the geometry of FDA —
descends from a single fact about the logarithm. Throughout this section, $p, q
\in (1,\infty)$ are **conjugate exponents**, meaning
$$
\frac1p + \frac1q = 1,
$$
with the boundary convention that $p = 1$ pairs with $q = \infty$.

### Lemma 2.1 (Young's inequality)
For $a, b \ge 0$ and conjugate exponents $p, q \in (1,\infty)$,
$$
ab \;\le\; \frac{a^p}{p} + \frac{b^q}{q},
$$
with equality iff $a^p = b^q$.

*Proof.* If $a = 0$ or $b = 0$ both sides handle trivially. Otherwise, recall
$\ln$ is **concave** (its second derivative $-1/x^2 < 0$), so for weights
$\frac1p + \frac1q = 1$ and positive arguments,
$$
\ln\!\Big(\frac1p\,a^p + \frac1q\,b^q\Big) \;\ge\; \frac1p \ln(a^p) + \frac1q \ln(b^q)
= \ln a + \ln b = \ln(ab).
$$
Since $\ln$ is increasing, exponentiating preserves the inequality:
$\frac{a^p}{p} + \frac{b^q}{q} \ge ab$. Equality in the concavity step requires the
two arguments to coincide, i.e. $a^p = b^q$. $\blacksquare$

> **Exercise 4.** Justify the equality condition $a^p = b^q$ in Young's inequality
> by invoking the *strict* concavity of $\ln$.

> **Reading.** Young's inequality is "weighted AM–GM" in disguise, and it is the
> seed crystal of the whole $L^p$ theory. Notice the role of conjugacy: the
> exponents $p$ and $q$ must split the unit weight, $\frac1p + \frac1q = 1$, for
> the convex-combination argument to apply. That algebraic constraint propagates
> all the way into the duality of $L^p$ spaces in Chapter 6.

### Theorem 2.2 (Hölder's inequality)
For $x, y \in \mathbb{F}^n$ and conjugate exponents $p, q \in (1,\infty)$,
$$
\sum_{i=1}^n |x_i y_i| \;\le\; \|x\|_p \,\|y\|_q .
$$
The case $p = q = 2$ is the **Cauchy–Schwarz inequality**, $\sum_i|x_iy_i| \le
\|x\|_2\|y\|_2$.

*Proof.* If $\|x\|_p = 0$ or $\|y\|_q = 0$ then one vector is $0$ and both sides
vanish. Otherwise set $a_i = |x_i|/\|x\|_p$ and $b_i = |y_i|/\|y\|_q$, so that
$\sum_i a_i^p = 1$ and $\sum_i b_i^q = 1$. Apply Young (Lemma 2.1) to each pair
and sum:
$$
\sum_i a_i b_i \;\le\; \sum_i\Big(\frac{a_i^p}{p} + \frac{b_i^q}{q}\Big)
= \frac1p\sum_i a_i^p + \frac1q\sum_i b_i^q = \frac1p + \frac1q = 1 .
$$
Multiplying through by $\|x\|_p\|y\|_q$ gives $\sum_i |x_i y_i| \le \|x\|_p
\|y\|_q$. $\blacksquare$

> **Exercise 5.** Recover the Cauchy–Schwarz inequality (Lemma 1.6 of Ch. 1) as
> the case $p = q = 2$ of Hölder, and deduce $|\sum_i x_i y_i| \le \|x\|_2\|y\|_2$.

### Theorem 2.3 (Minkowski's inequality)
For $x, y \in \mathbb{F}^n$ and $1 \le p < \infty$,
$$
\|x + y\|_p \le \|x\|_p + \|y\|_p .
$$
Hence $\|\cdot\|_p$ satisfies (N4) and is a genuine norm.

*Proof.* For $p = 1$ this is $\sum_i |x_i + y_i| \le \sum_i(|x_i| + |y_i|)$,
immediate from the scalar triangle inequality for the modulus (Prop. 8.1 of
Ch. 1). Let
$p > 1$ with conjugate $q = p/(p-1)$. If $\|x+y\|_p = 0$ there is nothing to prove. Otherwise, split and apply
the scalar triangle inequality, then Hölder to each piece:
$$
\|x+y\|_p^p = \sum_i |x_i + y_i|^p \le \sum_i |x_i|\,|x_i+y_i|^{p-1}
+ \sum_i |y_i|\,|x_i+y_i|^{p-1}.
$$
Each sum on the right is now in the form $\sum_i u_i v_i$ covered by Hölder
(Theorem 2.2). For the first, take $u_i = |x_i|$ (exponent $p$) and $v_i =
|x_i+y_i|^{p-1}$ (exponent $q$). Then
$$
\sum_i |x_i|\,|x_i+y_i|^{p-1}
\le \Big(\sum_i |x_i|^p\Big)^{1/p}\Big(\sum_i |x_i+y_i|^{(p-1)q}\Big)^{1/q}
= \|x\|_p\,\|x+y\|_p^{p/q},
$$
where the last equality uses conjugacy: $(p-1)q = p$, so the second factor is
$\big(\sum_i |x_i+y_i|^p\big)^{1/q} = \|x+y\|_p^{p/q}$. The same argument with
$x$ replaced by $y$ bounds the second sum by $\|y\|_p\,\|x+y\|_p^{p/q}$. Therefore
$$
\|x+y\|_p^p \le \big(\|x\|_p + \|y\|_p\big)\,\|x+y\|_p^{p/q}.
$$
Divide by $\|x+y\|_p^{p/q}$ (positive) and use $p - \tfrac pq = p(1 - \tfrac1q) =
p \cdot \tfrac1p = 1$ to obtain $\|x+y\|_p \le \|x\|_p + \|y\|_p$. $\blacksquare$

> **Reading (the integral versions are identical).** Replace sums by integrals and
> the *same proofs* yield, for functions on $[a,b]$,
> $$
> \int_a^b |fg| \le \Big(\int_a^b |f|^p\Big)^{1/p}\Big(\int_a^b |g|^q\Big)^{1/q}
> \quad(\text{Hölder}), \qquad
> \|f+g\|_p \le \|f\|_p + \|g\|_p \quad(\text{Minkowski}),
> $$
> where $\|f\|_p = (\int_a^b |f|^p)^{1/p}$. Young is pointwise and survives
> integration; Hölder is Young normalized by the integral norms; Minkowski is
> Hölder reused. So $\|\cdot\|_p$ is a norm on $C[a,b]$ for every $p \in
> [1,\infty)$ — carried out in detail, with the Riemann integral only, in
> **Appendix B**. We will return to these in Chapter 5 once the Lebesgue integral
> lets us state them in their final, complete form.

---

## 3. The sequence spaces $\ell^p$

The simplest infinite-dimensional normed spaces replace the finite tuple by an
infinite one. They are the discrete prototypes of the $L^p$ function spaces, and
$\ell^2$ in particular will turn out to be a *perfect copy* of $L^2$ (Chapter 4).

### Definition 3.1 (the spaces $\ell^p$)
For $1 \le p < \infty$, let
$$
\ell^p = \Big\{\, x = (x_1, x_2, \dots) \in \mathbb{F}^{\mathbb{N}} :
\sum_{k=1}^\infty |x_k|^p < \infty \,\Big\},
$$
with norm $\|x\|_p := \big(\sum_{k=1}^\infty |x_k|^p\big)^{1/p}$, and let
$\ell^\infty = \{ x : \|x\|_\infty := \sup_k |x_k| < \infty\}$ be the
bounded sequences. Let $c_0 \subseteq \ell^\infty$ be the sequences with
$x_k \to 0$.

### Proposition 3.2 (the sequence spaces are normed)
For $1 \le p < \infty$, $(\ell^p, \|\cdot\|_p)$ is a normed space. So are
$(\ell^\infty, \|\cdot\|_\infty)$ and $(c_0, \|\cdot\|_\infty)$; moreover $c_0$
is a **normed subspace** of $\ell^\infty$ (the same sup norm, restricted).

*Proof.* We check closure under the vector operations and the norm axioms (N1)–(N4).

*$\ell^p$, $1 \le p < \infty$.* If $x \in \ell^p$ and $\lambda \in \mathbb{F}$, then
$\sum_k |\lambda x_k|^p = |\lambda|^p \sum_k |x_k|^p < \infty$, so
$\lambda x \in \ell^p$. For addition, fix $x, y \in \ell^p$. Theorem 2.3 applies
only to finite tuples, so we truncate: for each $n$, let
$s_n := \sum_{k=1}^n |x_k + y_k|^p$. Finite-$n$ Minkowski gives
$s_n^{1/p} \le \|x\|_p + \|y\|_p$, hence $s_n \le (\|x\|_p + \|y\|_p)^p$. The
terms $|x_k + y_k|^p$ are nonnegative, so $(s_n)$ is nondecreasing and
$\sum_{k=1}^\infty |x_k + y_k|^p = \lim_n s_n \le (\|x\|_p + \|y\|_p)^p <
\infty$; thus $x + y \in \ell^p$. We bound the series first and take the $p$th
root only at the end (since $t \mapsto t^{1/p}$ is increasing on $[0,\infty)$):
$\|x+y\|_p = (\lim_n s_n)^{1/p} \le \|x\|_p + \|y\|_p$. (N1) and (N3) follow
termwise from the scalar absolute value; (N2): $\|x\|_p = 0$ means
$\sum_k |x_k|^p = 0$, forcing every $|x_k| = 0$; (N4) is the Minkowski bound
above.

*$\ell^\infty$.* If $x, y \in \ell^\infty$, then $|x_k + y_k| \le |x_k| + |y_k|
\le \|x\|_\infty + \|y\|_\infty$ for every $k$, so $\|x + y\|_\infty \le
\|x\|_\infty + \|y\|_\infty < \infty$ and $x + y \in \ell^\infty$; likewise
$\|\lambda x\|_\infty = |\lambda|\,\|x\|_\infty < \infty$. (N1)–(N4) follow
from the corresponding properties of $\sup$ and $|\cdot|$ ((N4) is the display
above).

*$c_0$.* If $x_k \to 0$ and $y_k \to 0$, then $(x + y)_k = x_k + y_k \to 0$ and
$(\lambda x)_k = \lambda x_k \to 0$, so $c_0$ is a linear subspace of
$\ell^\infty$; each $x \in c_0$ is bounded (a convergent sequence has a finite
sup), hence $x \in \ell^\infty$. Restriction of $\|\cdot\|_\infty$ to $c_0$
inherits (N1)–(N4) from $\ell^\infty$, so $(c_0, \|\cdot\|_\infty)$ is a normed
subspace of $(\ell^\infty, \|\cdot\|_\infty)$. $\blacksquare$

### Example 3.3 (the standard unit vectors)
Let $e_k = (0,\dots,0,1,0,\dots)$ with the $1$ in position $k$. Then $e_k \in
\ell^p$ for every $p$, with $\|e_k\|_p = 1$. The sequence $(e_k)_{k\ge1}$ will be
our standard witness to infinite-dimensional phenomena: for $p < \infty$,
$\|e_k - e_m\|_p = 2^{1/p}$ for $k \ne m$, so the $e_k$ never cluster — exactly the
behavior behind the non-compactness of the unit ball (§7). $\square$

> **Exercise 6.** Show $\ell^1 \subseteq \ell^2 \subseteq \ell^\infty$, with
> $\|x\|_\infty \le \|x\|_2 \le \|x\|_1$. (Sequence spaces *grow* with $p$ — the
> opposite of integral $p$-norms on a finite interval; Exercise 7.)
>
> **Exercise 7 (\*necessary).** For $f \in C[0,1]$ and $1 \le p < r$, set
> $\|f\|_p := \big(\int_0^1 |f|^p\big)^{1/p}$ (as in Example 1.4 and the Reading
> after Theorem 2.3). Using Hölder, show $\|f\|_p \le \|f\|_r$. Why does a
> finite interval make large $p$ *more* demanding — the reverse of the $\ell^p$
> case in Exercise 6? (Once $L^p$ is defined in Chapter 5, this becomes
> $L^r[0,1] \subseteq L^p[0,1]$.)

---

## 4. Limit laws for the norm and vector operations, and series

The norm and the vector operations respect limits of convergent sequences — the
compatibility we need to manipulate series and pass limits through norms. For the
unary map $x \mapsto \|x\|$ this is literal continuity (Proposition 4.2 of
Chapter 1); for $+$ and scalar multiplication we state only the **limit laws**
below, without developing the product topology on $X \times X$ or $\mathbb{F}
\times X$.

### Proposition 4.1 (limit laws for $\|\cdot\|$, $+$, and scalar multiplication)
In any normed space $X$:
1. **Norm:** if $x_n \to x$ then $\|x_n\| \to \|x\|$; equivalently, $x \mapsto
   \|x\|$ is continuous ($X \to \mathbb{R}$, by Proposition 4.2 of Chapter 1).
2. **Addition:** if $x_n \to x$ and $y_n \to y$ then $x_n + y_n \to x + y$.
3. **Scalar multiplication:** if $\lambda_n \to \lambda$ in $\mathbb{F}$ and
   $x_n \to x$ then $\lambda_n x_n \to \lambda x$.

*Proof.* **(1)** $\big|\|x_n\| - \|x\|\big| \le \|x_n - x\| \to 0$ (reverse
triangle, Proposition 1.2); continuity of $\|\cdot\|$ follows from Proposition
4.2 of Chapter 1. **(2)** $\|(x_n + y_n) - (x+y)\| \le \|x_n - x\| +
\|y_n - y\| \to 0$. **(3)** Write $\lambda_n x_n - \lambda x = \lambda_n(x_n -
x) + (\lambda_n - \lambda)x$; then $\|\lambda_n x_n - \lambda x\| \le
|\lambda_n|\,\|x_n - x\| + |\lambda_n - \lambda|\,\|x\| \to 0$, since
$(\lambda_n)$ is bounded (it converges). $\blacksquare$

Norms also let us add *infinitely many* vectors — the device behind every series
expansion in this book (Fourier series, Karhunen–Loève, splines).

### Definition 4.2 (series, absolute convergence)
A **series** $\sum_{k=1}^\infty x_k$ in $X$ **converges** (to $s$) if its partial
sums $s_n = \sum_{k=1}^n x_k$ converge to $s$ in norm. It **converges absolutely**
if the real series $\sum_{k=1}^\infty \|x_k\|$ converges.

In $\mathbb{R}$, absolute convergence implies convergence precisely *because*
$\mathbb{R}$ is complete. The same equivalence characterizes completeness in
general — a remarkably useful test.

### Theorem 4.3 (the absolute-convergence criterion for completeness)
A normed space $X$ is complete (a Banach space) **if and only if** every
absolutely convergent series in $X$ converges.

*Proof.* ($\Rightarrow$) Let $X$ be complete and suppose
$\sum_{k=1}^\infty \|x_k\| < \infty$. For $n > m$, the partial sums satisfy
$s_n - s_m = \sum_{k=m+1}^n x_k$, and iterating (N4) gives
$\|s_n - s_m\| = \big\|\sum_{k=m+1}^n x_k\big\| \le \sum_{k=m+1}^n \|x_k\|$.
Since $\sum_k \|x_k\|$ converges in $\mathbb{R}$, for every $\varepsilon > 0$
there exists $M$ with $\sum_{k=M+1}^\infty \|x_k\| < \varepsilon$; then for
$n > m \ge M$,
$$
\|s_n - s_m\| \le \sum_{k=m+1}^n \|x_k\| \le \sum_{k=M+1}^\infty \|x_k\| <
\varepsilon.
$$
So $(s_n)$ is Cauchy and therefore convergent (completeness of $X$).

($\Leftarrow$) Suppose every absolutely convergent series converges, and let
$(y_n)$ be Cauchy. Choose indices $n_1 < n_2 < \cdots$ with $\|y_{n_{k+1}} -
y_{n_k}\| < 2^{-k}$ (possible by the Cauchy property). The telescoping series
$y_{n_1} + \sum_{k\ge1}(y_{n_{k+1}} - y_{n_k})$ is absolutely convergent
($\sum_k 2^{-k} < \infty$), hence converges; its partial sums are exactly
$y_{n_K}$, so the subsequence $y_{n_K} \to y$ for some $y$. By Lemma 5.3 of Ch. 1,
$y_n \to y$. Thus $X$ is complete. $\blacksquare$

---

## 5. Banach spaces: examples and non-examples

### Definition 5.1 (Banach space)
A **Banach space** is a complete normed space.

We already own two examples and one cautionary non-example from Chapter 1.

### Theorem 5.2 (the basic Banach spaces)
1. $(\mathbb{F}^n, \|\cdot\|_p)$ is a Banach space for every $p \in [1,\infty]$.
2. $(C[a,b], \|\cdot\|_\infty)$ is a Banach space.
3. $(\ell^p, \|\cdot\|_p)$ is a Banach space for every $p \in [1,\infty]$.

*Proof.* (1) Completeness of $(\mathbb{F}^n, \|\cdot\|_2)$ is Prop. 8.2 of Ch. 1
(for $\mathbb{F} = \mathbb{R}$ it is Theorem 5.6 there); that the
same holds for all $p$ will follow from equivalence of norms
(§6). (2) is the $d_\infty$-completeness of $C([a,b], \mathbb{F})$ — Theorem 5.7
of Ch. 1, extended over $\mathbb{F}$ by Prop. 8.3 of Ch. 1. (3) We prove it for
$1 \le p < \infty$; $\ell^\infty$ is Exercise 8. Let $(x_n)_{n\ge1}$ be Cauchy in
$\ell^p$, writing $x_n = (x_{n,k})_{k\ge1}$ for coordinates. For each fixed $k$,
$$
|x_{n,k} - x_{m,k}| \le \|x_n - x_m\|_p,
$$
so $(x_{n,k})_n$ is Cauchy in $\mathbb{F}$ and converges to some $y_k$
(completeness of $\mathbb{F}$). Set $y = (y_k)_{k\ge1}$. Given $\varepsilon > 0$, pick
$N$ with $\|x_n - x_m\|_p < \varepsilon$ for $m,n \ge N$. For any finite
$K$ and $n,m \ge N$, $\sum_{k=1}^K |x_{n,k} - x_{m,k}|^p < \varepsilon^p$;
letting $m \to \infty$ gives $\sum_{k=1}^K |x_{n,k} -
y_k|^p \le \varepsilon^p$ (each $|x_{n,k} - x_{m,k}|^p \to |x_{n,k} - y_k|^p$
since $t \mapsto t^p$ is continuous, and the finite sum over $k \le K$ passes
the limit termwise), and then $K \to \infty$ gives
$$
\sum_{k=1}^\infty |x_{n,k} - y_k|^p \le \varepsilon^p, \qquad n \ge N .
$$
Thus $x_n - y \in \ell^p$ with $\|x_n - y\|_p \le \varepsilon$ for $n \ge N$; fixing
any such $n$, $y = x_n - (x_n - y) \in \ell^p$, and $x_n \to y$. So
$\ell^p$ is complete. $\blacksquare$

### Theorem 5.3 (the cautionary non-examples; generalization of Theorem 5.8 of Chapter 1)
For $1 \le p < \infty$, $(C[a,b], \|\cdot\|_p)$ is **not** complete.

*Proof.* For $p = 1$ this is Theorem 5.8 of Chapter 1 (the ramps converging to a
step). The *same* ramps $f_n$ work for every $p \in [1,\infty)$, in two steps that
need only the monotonicity of the integral.

*Cauchy:* for $m > n$, $f_n$ and $f_m$ agree outside $[\tfrac12, \tfrac12 +
\tfrac1n]$ (both are $0$ before $\tfrac12$ and $1$ after $\tfrac12 + \tfrac1n$),
and on that interval both take values in $[0,1]$; hence
$$
\|f_n - f_m\|_p^p = \int_{1/2}^{1/2 + 1/n} |f_n - f_m|^p\,dt \le \frac1n
\xrightarrow[m,n\to\infty]{} 0 ,
$$
so $(f_n)$ is $\|\cdot\|_p$-Cauchy.

*No continuous limit:* suppose $g \in C[0,1]$ with $\|f_n - g\|_p \to 0$. Every
$f_n$ vanishes on $[0,\tfrac12]$, so
$$
\int_0^{1/2} |g|^p = \int_0^{1/2} |g - f_n|^p \le \|g - f_n\|_p^p \to 0 ;
$$
the left side does not depend on $n$, so $\int_0^{1/2}|g|^p = 0$, and since
$|g|^p$ is continuous and nonnegative, $g \equiv 0$ on $[0,\tfrac12]$ (the
Example 1.9 argument of Ch. 1). Likewise, for any $\varepsilon > 0$, every $f_n$
with $n > 1/\varepsilon$ equals $1$ on $[\tfrac12+\varepsilon, 1]$, so
$\int_{1/2+\varepsilon}^1 |g - 1|^p = 0$ and $g \equiv 1$ there; as $\varepsilon$
was arbitrary, $g \equiv 1$ on $(\tfrac12, 1]$. Continuity of $g$ at $\tfrac12$
now demands both $g(\tfrac12) = 0$ and $g(\tfrac12) = 1$ — impossible. So the
Cauchy sequence $(f_n)$ has no limit in $C[0,1]$; an affine change of variables
transports the example to any $[a,b]$. $\blacksquare$

> **Reading (where $L^p$ comes from, restated).** By the completion theorem
> (Theorem 6.1 of Ch. 1), each incomplete space $(C[a,b], \|\cdot\|_p)$ has a
> completion — and that completion *is* the Lebesgue space $L^p[a,b]$ (Chapter 5).
> We adjoin exactly the missing limits. So $\ell^p$ (complete) and $L^p$
> (completion of $C$) are the two pillars; $\ell^p$ we already have in full,
> $L^p$ awaits the Lebesgue integral. (For $p = 2$, the properties we assume of
> $L^2[a,b]$ in the interim are itemized in Assumption 3.3 of Chapter 3.)

### Proposition 5.4 (closed subspaces inherit completeness)
A subspace $Y$ of a Banach space $X$ is itself a Banach space if and only if $Y$
is closed in $X$. In particular $c_0$ is a Banach space.

*Proof.* This is Proposition 5.9 of Chapter 1 (completeness $\iff$ closed, for
subsets of a complete space), and a closed subspace is a vector space with the
restricted norm. That $c_0$ is closed in $\ell^\infty$ is Exercise 8.
$\blacksquare$

> **Exercise 8 (\*necessary).** Prove $(\ell^\infty, \|\cdot\|_\infty)$ is complete, and that
> $c_0$ is a closed subspace of $\ell^\infty$ (hence itself a Banach space).

---

## 6. Finite dimensions: all norms agree

In $\mathbb{R}^n$ we cheerfully switch between $\|\cdot\|_1, \|\cdot\|_2,
\|\cdot\|_\infty$ without worrying that "convergent," "Cauchy," or "complete" might
change meaning. The justification is that in finite dimensions *every* norm
induces the *same* topology. This both explains why $\mathbb{R}^n$ has a single
unambiguous geometry and — by its failure — why function spaces do not.

### Definition 6.1 (equivalent norms)
Two norms $\|\cdot\|$ and $\|\cdot\|'$ on the same vector space $X$ are
**equivalent** if there are constants $0 < c \le C$ with
$$
c\,\|x\| \le \|x\|' \le C\,\|x\| \qquad \text{for all } x \in X .
$$

### Proposition 6.2 (equivalent norms share everything topological)
Suppose $\|\cdot\| \sim \|\cdot\|'$ on $X$, and write $x_n \xrightarrow{\|\cdot\|} x$
for "$(x_n)$ converges to $x$ in the norm $\|\cdot\|$". Then:

1. **(Open sets)** $\forall\, U \subseteq X$: $\;U$ is $\|\cdot\|$-open $\iff U$ is
   $\|\cdot\|'$-open.
2. **(Closed sets)** $\forall\, C \subseteq X$: $\;C$ is $\|\cdot\|$-closed $\iff C$
   is $\|\cdot\|'$-closed.
3. **(Convergence)** $\forall\, (x_n) \subseteq X\;\; \forall\, x \in X$: $\;x_n
   \xrightarrow{\|\cdot\|} x \iff x_n \xrightarrow{\|\cdot\|'} x$ (in particular the
   limit is the same in both norms).
4. **(Cauchy)** $\forall\, (x_n) \subseteq X$: $\;(x_n)$ is $\|\cdot\|$-Cauchy
   $\iff (x_n)$ is $\|\cdot\|'$-Cauchy.
5. **(Completeness)** $(X, \|\cdot\|)$ is complete $\iff (X, \|\cdot\|')$ is
   complete.
6. **(Boundedness)** $\forall\, A \subseteq X$: $\;A$ is $\|\cdot\|$-bounded $\iff
   A$ is $\|\cdot\|'$-bounded.
7. **(Compactness)** $\forall\, K \subseteq X$: $\;K$ is $\|\cdot\|$-compact $\iff
   K$ is $\|\cdot\|'$-compact.

Equivalently, (1) says the identity map $(X, \|\cdot\|) \to (X, \|\cdot\|')$ is a
homeomorphism (Definition 4.5 of Ch. 1); the predicates "$\|\cdot\|$-open",
"$\|\cdot\|$-closed", etc. refer throughout to the metric topology induced by that
norm.

*Proof.* Write $d(x,y) = \|x - y\|$ and $d'(x,y) = \|x - y\|'$ for the two induced
metrics. Substituting $x - y$ for $x$ in Definition 6.1 gives
$$
c\,d(x,y) \le d'(x,y) \le C\,d(x,y) \qquad \text{for all } x,y \in X . \tag{$\ast$}
$$
Equivalence is symmetric — $(\ast)$ rearranges to $\tfrac1C\,d'(x,y) \le d(x,y) \le
\tfrac1c\,d'(x,y)$ — so in each part it suffices to prove one direction of the
"$\iff$"; the reverse is the identical argument with the two norms interchanged.

*Ball inclusions.* Suppose $a \in X$ and $r > 0$. If $d(x,a) < r$ then
$d'(x,a) \le C\,d(x,a) < Cr$ by $(\ast)$; if $d'(x,a) < r$ then
$d(x,a) \le d'(x,a)/c < r/c$. Hence
$$
B_d(a,r) \subseteq B_{d'}(a,Cr), \qquad B_{d'}(a,r) \subseteq B_d(a,r/c) , \tag{$\ast\ast$}
$$
so every ball in one metric contains a concentric ball of the other.

*(1) Open sets.* Suppose $U$ is $\|\cdot\|$-open and $a \in U$. By openness there is
$r > 0$ with $B_d(a,r) \subseteq U$, and then $B_{d'}(a,cr) \subseteq B_d(a,r)
\subseteq U$ by the second inclusion of $(\ast\ast)$. Thus every point of $U$ is
$\|\cdot\|'$-interior, i.e. $U$ is $\|\cdot\|'$-open.

*(2) Closed sets.* A set is closed iff its complement is open (Definition 3.3 of
Ch. 1). By (1), $X \setminus C$ is $\|\cdot\|$-open $\iff \|\cdot\|'$-open, so $C$ is
$\|\cdot\|$-closed $\iff \|\cdot\|'$-closed.

*(3) Convergence.* Suppose $(x_n) \subseteq X$ and $x \in X$. Applying $(\ast)$ to
the pair $x_n, x$ gives $c\,\|x_n - x\| \le \|x_n - x\|' \le C\,\|x_n - x\|$, so by
the squeeze theorem $\|x_n - x\| \to 0 \iff \|x_n - x\|' \to 0$; this is exactly
$x_n \xrightarrow{\|\cdot\|} x \iff x_n \xrightarrow{\|\cdot\|'} x$, with the same
limit $x$ on both sides.

*(4) Cauchy.* Applying $(\ast)$ to the pair $x_n, x_m$ gives
$c\,\|x_n - x_m\| \le \|x_n - x_m\|' \le C\,\|x_n - x_m\|$, so
$\|x_n - x_m\| \to 0 \iff \|x_n - x_m\|' \to 0$ as $n,m \to \infty$.

*(5) Completeness.* Completeness means every Cauchy sequence converges. By (4) the
two norms have the same Cauchy sequences and by (3) the same convergent sequences,
so $(X, \|\cdot\|)$ is complete $\iff (X, \|\cdot\|')$ is complete.

*(6) Boundedness.* Suppose $A \subseteq B_d(a,R)$. By the first inclusion of
$(\ast\ast)$, $A \subseteq B_{d'}(a,CR)$, so $A$ is $\|\cdot\|'$-bounded.

*(7) Compactness.* Compactness is defined through open covers (Definition 7.1 of
Ch. 1). By (1) the two norms have the same open sets, hence the same open covers of
any $K$ and the same finite subcovers; so $K$ has the finite-subcover property in
one norm $\iff$ in the other.

All seven equivalences hold, which is what was to be shown. $\blacksquare$

### Theorem 6.3 (all norms on a finite-dimensional space are equivalent)
Let $X$ be a vector space over $\mathbb{F}$ with $\dim X = n < \infty$. Then any
two norms on $X$ are equivalent.

*Proof.* Fix a basis $b_1, \dots, b_n$, giving a linear isomorphism
$\mathbb{F}^n \to X$, $(\alpha_1,\dots,\alpha_n) \mapsto \sum_i \alpha_i b_i$.
Transport the Euclidean norm to $X$ by
$\|x\|_2 := (\sum_i |\alpha_i|^2)^{1/2}$ where $x = \sum_i \alpha_i b_i$; this is a
norm on $X$. It suffices to show an **arbitrary** norm $\|\cdot\|$ on $X$ is
equivalent to this reference $\|\cdot\|_2$ (equivalence is transitive).

*Upper bound.* By (N4), (N3), and Cauchy–Schwarz (Theorem 2.2),
$$
\|x\| = \Big\|\sum_i \alpha_i b_i\Big\| \le \sum_i |\alpha_i|\,\|b_i\|
\le \Big(\sum_i |\alpha_i|^2\Big)^{1/2}\Big(\sum_i \|b_i\|^2\Big)^{1/2}
= C\,\|x\|_2, \qquad C := \Big(\sum_i \|b_i\|^2\Big)^{1/2}.
$$
*Lower bound.* We need a constant $m > 0$ with $\|x\| \ge m\,\|x\|_2$. The
strategy is to restrict $\|\cdot\|$ to the **unit sphere**
$S := \{x \in X : \|x\|_2 = 1\}$, show it is continuous there, and use
compactness to extract a positive minimum.

*Step 1 — continuity of $\|\cdot\|$ relative to $\|\cdot\|_2$.* Continuity is
measured with respect to the $\|\cdot\|_2$ topology on $X$ (not yet the
topology of $\|\cdot\|$ itself). By the reverse triangle inequality
(Proposition 1.2),
$$
\big|\|x\| - \|y\|\big| \le \|x - y\| \qquad \text{for all } x,y \in X .
$$
Chaining this with the upper bound $\|x - y\| \le C\|x - y\|_2$ gives
$$
\big|\|x\| - \|y\|\big| \le C\,\|x - y\|_2 .
$$
For $\varepsilon > 0$, take $\delta = \varepsilon/C$: if $\|x - y\|_2 < \delta$
then $|\|x\| - \|y\|| < \varepsilon$. That is condition (2) of Proposition 4.2
of Ch. 1, so $\|\cdot\|$ is **continuous** as a map
$(X, \|\cdot\|_2) \to (\mathbb{R}, |\cdot|)$. 

*Step 2 — compactness of $S$.* We show that $S$ is compact in
$(X, \|\cdot\|_2)$. Compactness lives on $\mathbb{F}^n$, so we transport it
along the coordinate map $T : \mathbb{F}^n \to X$,
$T(\alpha_1, \dots, \alpha_n) = \sum_i \alpha_i b_i$. By the definition of
$\|\cdot\|_2$, we have $\|T\alpha\|_2 = (\sum_i |\alpha_i|^2)^{1/2} = \|\alpha\|_2$,
where the right-hand side is the Euclidean norm on $\mathbb{F}^n$; since $T$ is
linear this gives $\|T\alpha - T\beta\|_2 = \|T(\alpha - \beta)\|_2 =
\|\alpha - \beta\|_2$, so $T : (\mathbb{F}^n, \|\cdot\|_2) \to (X, \|\cdot\|_2)$
is an isometry, hence continuous (Definition 4.5 and Exercise 8 of Ch. 1). Let
$S^{n-1} := \{\alpha \in \mathbb{F}^n : \|\alpha\|_2 = 1\}$ be the Euclidean unit
sphere. It is closed and bounded in $\mathbb{F}^n$, hence compact (Heine–Borel
over $\mathbb{F}$, Prop. 8.2 of Ch. 1). This is the one step that uses the
completeness of $\mathbb{F}$:
over an incomplete field $S^{n-1}$ is still closed and bounded but need not be
compact, and Theorem 6.3 can genuinely fail. From $\|T\alpha\|_2 = \|\alpha\|_2$ we
get
$T\alpha \in S \iff \alpha \in S^{n-1}$, that is $S = T(S^{n-1})$. The continuous
image of a compact set is compact (Theorem 7.10 of Ch. 1), so $S = T(S^{n-1})$ is
compact. Therefore $S$ is compact in $(X, \|\cdot\|_2)$, as required.

*Step 3 — a positive minimum on $S$.* A continuous real function on a compact
set attains its infimum (Theorem 7.10 of Ch. 1), so
$$
m := \min_{x \in S} \|x\| \text{ is attained, say at } x_0 \in S .
$$
Now $m > 0$: if $m = 0$ then $\|x_0\| = 0$, forcing $x_0 = 0$ by (N2). But
$x_0 \in S$ means $\|x_0\|_2 = 1$, so $x_0 \ne 0$ (only the zero vector has
$\|\cdot\|_2 = 0$); contradiction. Thus $\|x\| \ge m = m\,\|x\|_2$ for every
$x \in S$ — the desired lower bound already holds on the sphere, where
$\|x\|_2 = 1$; Step 4 spreads it to all of $X$ by scaling.

*Step 4 — extend to all $x$.* For $x \ne 0$, the vector $x/\|x\|_2$ lies on
$S$, so $\|x/\|x\|_2\| \ge m$. By homogeneity (N3),
$\|x\| = \|x\|_2 \cdot \|x/\|x\|_2\| \ge m\,\|x\|_2$. Together with the upper
bound, $m\|x\|_2 \le \|x\| \le C\|x\|_2$. $\blacksquare$

### Corollary 6.4 (consequences in finite dimensions)
Let $X$ be a finite-dimensional normed space. Then:
1. $X$ is complete (a Banach space), regardless of the norm;
2. every finite-dimensional subspace of *any* normed space is **closed**;
3. in $X$, a set is compact iff it is closed and bounded (Heine–Borel holds);
4. every linear map from $X$ to a normed space is continuous.

*Proof.* Throughout, $\|\cdot\|_2$ and the coordinate map
$T : (\mathbb{F}^n, \|\cdot\|_2) \to (X, \|\cdot\|_2)$ are those of Theorem 6.3's
proof, where $T$ was shown to be an isometry — in particular a bijection, by
Definition 4.5 of Ch. 1.

**(1)** We show $(X, \|\cdot\|)$ is complete for every norm $\|\cdot\|$. Being an
isometry, $T$ preserves distances:
$\|Tu - Tv\|_2 = \|u - v\|_2$. Hence $(u_n) \subseteq \mathbb{F}^n$ is Cauchy
(resp. converges to $u$) iff $(Tu_n)$ is Cauchy (resp. converges to $Tu$), the
equivalences reading in both directions because $T$ is a bijection; so
completeness transfers across $T$. Since $(\mathbb{F}^n, \|\cdot\|_2)$ is complete
(Theorem 5.2), so is $(X, \|\cdot\|_2)$. Now let $\|\cdot\|$ be an arbitrary norm
on $X$: by
Theorem 6.3 it is equivalent to $\|\cdot\|_2$, and completeness transfers across
equivalent norms (Proposition 6.2(5)). Hence $(X, \|\cdot\|)$ is complete; $X$ is a
Banach space in every norm.

**(2)** Let $Y$ be a finite-dimensional subspace of a normed space
$(Z, \|\cdot\|_Z)$; we show $Y$ is closed in $Z$. As a vector subspace, $Y$ inherits
addition and scalar multiplication from $Z$; restricting $\|\cdot\|_Z$ to $Y$ gives a
norm compatible with these operations, so $(Y, \|\cdot\|_Z)$ is a finite-dimensional
normed space. By (1) it is therefore complete. A
complete subspace of a metric space is closed (Proposition 5.9 of Ch. 1), so $Y$
is closed in $Z$.

**(3)** We show a subset of $X$ is compact iff it is closed and bounded. By
Theorem 6.3 all norms on $X$ are equivalent, so by Proposition 6.2(2),(6),(7) they
determine the same closed, bounded, and compact sets; hence it suffices to prove
the claim for $\|\cdot\|_2$. As an isometry $T$ is a bijection preserving distance,
so $T^{-1}$
is also an isometry, and both are homeomorphisms (Exercise 8 of Ch. 1). Isometries
carry bounded sets to bounded sets (Proposition 7.11 of Ch. 1); homeomorphisms
carry closed sets to closed sets (Proposition 4.7 of Ch. 1) and, being continuous,
compact sets to compact sets (Theorem 7.10 of Ch. 1).
Applying these to $T$ and to $T^{-1}$, a set $K \subseteq (X, \|\cdot\|_2)$ is
closed, bounded, or compact iff its preimage $T^{-1}(K) \subseteq
(\mathbb{F}^n, \|\cdot\|_2)$ is, respectively, closed, bounded, or compact. By
Heine–Borel (Theorem 7.7 of Ch. 1) the set $T^{-1}(K)$ is compact iff closed and
bounded; transporting each property back through $T$, so too $K$ is compact iff
closed and bounded. Therefore Heine–Borel holds in $X$.

**(4)** We show every linear $L : X \to Z$, with $(Z, \|\cdot\|_Z)$ a normed
space, is continuous. Suppose $x = \sum_i \alpha_i b_i \in X$. By (N4), (N3), and
Cauchy–Schwarz (Theorem 2.2),
$$
\|Lx\|_Z \le \sum_i |\alpha_i|\,\|Lb_i\|_Z \le C'\|x\|_2, \qquad
C' := \Big(\sum_i \|Lb_i\|_Z^2\Big)^{1/2}.
$$
Hence by linearity $\|Lx - Ly\|_Z = \|L(x - y)\|_Z \le C'\|x - y\|_2$ for all
$x,y \in X$, so $L$ is Lipschitz, hence continuous (Corollary 4.8 of Ch. 1), from
$(X, \|\cdot\|_2)$; by
Theorem 6.3 every norm on $X$ is equivalent to $\|\cdot\|_2$, so $L$ is continuous
in any norm. (Such operator bounds are developed systematically in Chapter 6.)
$\blacksquare$

> **Reading.** Corollary 6.4(1)–(2) are quietly indispensable: they are why,
> later, finite-dimensional approximations (truncated bases, splines with finitely
> many knots) live in *closed, complete* subspaces onto which we may safely
> project. The good behavior of $\mathbb{R}^n$ is not lost when we sit it inside a
> huge function space — finite-dimensional subspaces remain perfectly tame.

---

## 7. Infinite dimensions: norms diverge, and the ball loses compactness

Theorem 6.3 is sharp: in infinite dimensions, norms genuinely disagree, and the
single most consequential failure — non-compactness of the unit ball — appears.

### Proposition 7.1 (inequivalent norms on $C[0,1]$)
On $C[0,1]$ the norms $\|\cdot\|_1$ and $\|\cdot\|_\infty$ are **not** equivalent;
neither are $\|\cdot\|_2$ and $\|\cdot\|_\infty$.

*Proof.* One inequality always holds: $\|f\|_1 = \int_0^1 |f| \le \int_0^1
\|f\|_\infty = \|f\|_\infty$, and likewise $\|f\|_2^2 = \int_0^1 |f|^2 \le
\|f\|_\infty^2$ (monotonicity of the integral). Equivalence would require a reverse bound $\|f\|_\infty \le C\|f\|_1$. But
the moving spikes $f_n$ of Theorem 2.6 (Ch. 1) have $\|f_n\|_\infty = 1$ while
$\|f_n\|_1 = \tfrac{1}{2n} \to 0$, so $\|f_n\|_\infty / \|f_n\|_1 = n \to \infty$:
no finite $C$ works. The $L^2$ case is Exercise 9. $\blacksquare$

> **Reading.** This *is* Theorem 2.6 of Chapter 1, now read through the lens of
> norms: the reason $d_1$ and $d_\infty$ disagreed about convergence is that the
> norms they come from are inequivalent. In infinite dimensions the choice of norm
> is a real choice, with real consequences for which sequences converge and which
> estimators are consistent.
>
> **Exercise 9 (\*necessary).** Show $\|\cdot\|_2$ and $\|\cdot\|_\infty$ are also inequivalent
> on $C[0,1]$, using the spikes $f_n$ to make $\|f_n\|_\infty/\|f_n\|_2 \to
> \infty$.

The deepest infinite-dimensional fact needs one lemma, an "almost-orthogonal
direction" device that substitutes for the perpendicular directions we will only
get honestly in Chapter 3.

### Lemma 7.2 (Riesz's lemma)
Let $Y$ be a **proper closed** subspace of a normed space $X$. For every $\theta
\in (0,1)$ there exists $x \in X$ with $\|x\| = 1$ and
$$
\operatorname{dist}(x, Y) := \inf_{y \in Y} \|x - y\| \ge \theta .
$$

*Proof.* Pick $z \in X \setminus Y$ and let $d = \operatorname{dist}(z, Y)$. Since
$Y$ is closed and $z \notin Y$, we have $d > 0$ (if $d = 0$ there would be $y_k
\in Y$ with $y_k \to z$, forcing $z \in Y$). As $d/\theta > d$, the infimum lets
us choose $y_0 \in Y$ with $\|z - y_0\| \le d/\theta$. Put $x = (z - y_0)/\|z -
y_0\|$, so $\|x\| = 1$. For any $y \in Y$, the vector $y_0 + \|z-y_0\|\,y$ lies in
$Y$, so
$$
\|x - y\| = \frac{\big\|z - (y_0 + \|z-y_0\|\,y)\big\|}{\|z - y_0\|}
\ge \frac{d}{\|z - y_0\|} \ge \frac{d}{d/\theta} = \theta . \qquad\blacksquare
$$

> **Reading (an almost-perpendicular direction).** With an inner product one could
> drop a true perpendicular onto $Y$ and land a unit vector at distance *exactly*
> $1$ from it. A bare normed space has no angles, so "perpendicular" is undefined —
> and Riesz's lemma is the substitute: it produces a unit vector *nearly* orthogonal
> to $Y$, at any distance $\theta < 1$ we care to demand. The proof is that picture
> made literal. Pick a point $z$ off $Y$; because $Y$ is closed, $z$ stands a
> genuine distance $d > 0$ away (a point *in* the closure would have $d = 0$, which
> is why closedness is needed). We cannot always reach the *nearest* point of $Y$ —
> nothing forces the infimum $\operatorname{dist}(z,Y)$ to be attained — but we can
> find $y_0 \in Y$ within a factor $1/\theta$ of it. The leftover $z - y_0$ points
> "away from $Y$", and normalising it gives $x$. Since $y_0$ nearly minimised the
> distance, that direction is nearly perpendicular, and the ratio
> $d / \|z - y_0\| \ge \theta$ measures exactly how nearly. The one algebraic move —
> replacing $y$ by $y_0 + \|z - y_0\|\,y$ — only uses that $Y$ is a subspace (closed
> under scaling and addition), so measuring $x$'s distance to $Y$ is the same as
> measuring $z$'s, which is $\ge d$.
>
> Why settle for $\theta < 1$? Because without a nearest point the value $\theta = 1$
> can be genuinely unreachable; the "almost" is a real feature of angle-free
> geometry, not slack in the proof. What the lemma gives up in sharpness it gains in
> reach — it holds in *every* normed space, with no inner product required. That is
> precisely why it powers Theorem 7.3: fed the growing subspaces
> $Y_n = \operatorname{span}\{x_1,\dots,x_n\}$, it mass-produces unit vectors
> pairwise at least $\tfrac12$ apart — an infinite $\theta$-*separated* family, no
> subsequence of which can be Cauchy. It is the poor man's orthonormal sequence:
> where a Hilbert space would hand us genuine orthonormal vectors (pairwise distance
> $\sqrt2$), Riesz lets us imitate them armed with only a norm.

### Theorem 7.3 (Riesz: the unit ball is compact iff finite-dimensional)
For a normed space $X$, the closed unit ball $\bar B = \{x : \|x\| \le 1\}$ is
compact **if and only if** $\dim X < \infty$.

*Proof.* ($\Leftarrow$) If $\dim X < \infty$, then Heine–Borel holds in $X$
(Corollary 6.4(3)); $\bar B$ is closed and bounded, hence compact.

($\Rightarrow$) We prove the contrapositive: if $\dim X = \infty$, then $\bar B$
is not compact. Build a sequence on the unit sphere with no convergent
subsequence. Choose $x_1$ with $\|x_1\| = 1$, and let $Y_1 = \operatorname{span}
\{x_1\}$, which is finite-dimensional, hence **closed** (Corollary 6.4(2)), and
*proper* since $X$ is infinite-dimensional. By Riesz's lemma (Lemma 7.2; with $\theta =
\tfrac12$) pick $x_2$, $\|x_2\| = 1$, $\operatorname{dist}(x_2, Y_1) \ge \tfrac12$.
Inductively, given $x_1,\dots,x_n$, the span $Y_n$ is closed and proper, so choose
$x_{n+1}$ with $\|x_{n+1}\| = 1$ and $\operatorname{dist}(x_{n+1}, Y_n) \ge
\tfrac12$. Then for all $m < n$, since $x_m \in Y_{n-1}$,
$$
\|x_n - x_m\| \ge \operatorname{dist}(x_n, Y_{n-1}) \ge \tfrac12 .
$$
No subsequence of $(x_n)$ is Cauchy, so none converges (Proposition 5.2 of Ch. 1);
$\bar B$ contains a sequence with no convergent subsequence and is therefore not
(sequentially, hence not) compact. $\blacksquare$

> **Remark (the scalar field must be complete).** The equivalence is not about
> dimension alone — it silently uses that the scalars form a *complete* field. Both
> directions pass through Corollary 6.4: "$\Leftarrow$" invokes Heine–Borel
> (Corollary 6.4(3)), while "$\Rightarrow$" needs each finite-dimensional $Y_n$ to be
> closed (Corollary 6.4(2)); and Corollary 6.4 in turn rests on the completeness of
> $\mathbb{F}^n$ (Theorem 5.2), which is exactly where $\mathbb{F} = \mathbb{R}$ or
> $\mathbb{C}$ being complete enters. So the standing assumption on $\mathbb{F}$ is
> not cosmetic. Over an incomplete field the statement fails already in dimension
> one: regard $\mathbb{Q}$ as a one-dimensional normed space over itself. Its closed
> unit ball $[-1,1] \cap \mathbb{Q}$ is closed and bounded, yet **not** compact —
> rationals increasing to $1/\sqrt{2}$ form a bounded Cauchy sequence with no limit
> in $\mathbb{Q}$, so no subsequence converges. Finite dimension alone therefore does
> not force a compact ball; "compact unit ball $\iff$ finite-dimensional" is a fact
> about finite dimension **and** a complete field.

> **Reading (the dividing line of the book).** This is the general theorem behind
> the marching-bumps example of Chapter 1 (Theorem 7.8 there). It says something
> stark: over a complete scalar field, **compactness of the unit ball is *exactly*
> finite-dimensionality** (that $\mathbb{F} = \mathbb{R}$ or $\mathbb{C}$ is
> essential here — see the remark above).
> Every space FDA works in — $\ell^2$, $L^2[0,1]$, $C[0,1]$ — is
> infinite-dimensional, so in none of them can we assume a bounded sequence has a
> convergent subsequence. The comfortable extreme-value reasoning of $\mathbb{R}^n$
> is gone, and the existence of best fits, principal components, and mean shapes
> must be recovered by other means: convexity and projection (Chapter 3), and
> compact operators (Chapter 7). Holding this theorem in mind is the single best
> way to anticipate why later chapters are shaped as they are.

---

## 8. Which norms have angles? The parallelogram law

Every inner product gives a norm via $\|x\| = \sqrt{\langle x,x\rangle}$, and
such norms carry *angles* — the structure that makes orthogonal projection, and
therefore PCA and least squares, possible. This section is the chapter's one
deliberate **forward reference**: it presumes two definitions from Chapter 3 — an
**inner product** $\langle\cdot,\cdot\rangle$ (Definition 1.1 of Ch. 3) and its
**induced norm** $\|x\| := \sqrt{\langle x,x\rangle}$ (Definition 1.2 of Ch. 3).
For the arguments here it suffices to picture the *real* case: $\langle\cdot,\cdot
\rangle$ is then a symmetric bilinear form with $\langle x,x\rangle > 0$ for
$x \ne 0$ (the complex case and the full theory are developed there). Not every
norm arises this way. A clean test separates the geometric norms from the rest and
points straight at Chapter 3.

### Proposition 8.1 (the parallelogram law is necessary)
If a norm is the one induced by an inner product (Definition 1.2 of Ch. 3), so that
$\|x\|^2 = \langle x,x\rangle$, then for all $x,y$,
$$
\|x + y\|^2 + \|x - y\|^2 = 2\|x\|^2 + 2\|y\|^2 . \tag{PL}
$$

*Proof.* Expand each square by the bilinearity of $\langle\cdot,\cdot\rangle$
(axioms (I1)–(I2) of Definition 1.1 of Ch. 3; real case for brevity):
$$
\|x + y\|^2 = \|x\|^2 + 2\langle x,y\rangle + \|y\|^2, \qquad
\|x - y\|^2 = \|x\|^2 - 2\langle x,y\rangle + \|y\|^2 .
$$
Adding the two, the cross terms $\pm 2\langle x,y\rangle$ cancel, leaving
$\|x+y\|^2 + \|x-y\|^2 = 2\|x\|^2 + 2\|y\|^2$, which is (PL). $\blacksquare$

*Note.* This is a purely algebraic identity in $\langle\cdot,\cdot\rangle$: every
$\|x\|^2$ here abbreviates $\langle x,x\rangle$, and the proof uses only bilinearity
— no triangle inequality or any other norm property of $\sqrt{\langle x,x\rangle}$.
That $\sqrt{\langle x,x\rangle}$ is itself a norm (its triangle inequality needing
Cauchy–Schwarz) is proved separately in Chapter 3 (Definition 1.2 and Theorem 2.1
of Ch. 3); nothing in §8 relies on it, so there is no circularity in using the
notation $\|x\|$ before that fact is available.

### Proposition 8.2 ($p = 2$ is the only inner-product $p$-norm)
On $\mathbb{F}^2$, the norm $\|\cdot\|_p$ satisfies (PL) if and only if $p = 2$;
the supremum norm $\|\cdot\|_\infty$ fails (PL). Consequently, for $p \ne 2$
neither $\ell^p$ nor $L^p$ is given by any inner product.

*Proof.* *Necessity:* test $x = e_1$, $y = e_2$ (so $\|x\|_p = \|y\|_p = 1$,
$\|x \pm y\|_p = 2^{1/p}$ for $p < \infty$). If (PL) holds it must hold there,
and it reads $2 \cdot 2^{2/p} = 4$, i.e. $2^{2/p} = 2$, i.e. $p = 2$. For
$\|\cdot\|_\infty$: $\|x+y\|_\infty = \|x - y\|_\infty = 1$, so the left side is
$2$ while the right side is $4$ — (PL) fails. *Sufficiency:* for $p = 2$, expand
directly over either field: $\|x \pm y\|_2^2 = \sum_i |x_i \pm y_i|^2 = \sum_i
\big(|x_i|^2 \pm 2\,\mathrm{Re}(x_i\overline{y_i}) + |y_i|^2\big)$, and adding the
two versions cancels the cross terms, giving (PL).
A norm failing (PL) cannot come from an inner product by Proposition 8.1, and the
same computation runs inside $\ell^p$ (use $e_1, e_2$) and inside $L^p$ (use two
disjointly supported functions of unit norm, which play the role of $e_1, e_2$).
$\blacksquare$

> **Exercise 10.** Exhibit explicit $f, g \in C[0,1]$ for which the parallelogram
> law fails in $\|\cdot\|_\infty$, confirming directly that the sup norm comes from
> no inner product. (Hint: try $f \equiv 1$ and $g(t) = t$.)

> **Reading (the bridge to Chapter 3).** Among the entire scale of $p$-norms, a
> single value — $p = 2$ — yields a norm with genuine Euclidean geometry: angles,
> perpendicularity, the Pythagorean theorem. This is *why* $\ell^2$ and $L^2$ are
> the protagonists of functional data analysis and every other $\ell^p, L^p$ is a
> supporting character. The next chapter takes the inner product as the primitive
> object, recovers (PL) as a defining feature, and proves the one theorem that
> finite dimensions gave us for free but infinite dimensions do not — the
> existence of the closest point in a (closed, convex) set. With that theorem,
> projection returns, and statistics on functions can begin.

---

## 9. What we built, and the bridge to Chapter 3

We upgraded the bare metric of Chapter 1 to a **norm**: a length compatible with
the vector operations, so that distance, size, and linear combination cohere
(§1). From the concavity of $\ln$ we built the tower **Young $\to$ Hölder $\to$
Minkowski** (§2), which legitimized the $\ell^p$ and $L^p$ norms. We met the model
infinite-dimensional spaces $\ell^p$ (complete) and recorded that $(C[a,b],
\|\cdot\|_p)$ is *incomplete* — its completion being $L^p$ (§3, §5). We proved the
absolute-convergence criterion for completeness (§4), a tool we will reuse to
build $L^p$ in Chapter 5. Then came the great finite/infinite divide:

- in **finite** dimensions, all norms are equivalent (Theorem 6.3), so the space
  is automatically complete, finite-dimensional subspaces are closed, and
  Heine–Borel holds — all of this resting on the completeness of the scalar field
  $\mathbb{F}$ (Prop. 8.2 of Ch. 1), and false without it;
- in **infinite** dimensions, norms diverge (Proposition 7.1) and **Riesz's
  theorem** (Theorem 7.3) shows the closed unit ball is never compact.

Finally the **parallelogram law** singled out $p = 2$ as the unique norm with
Euclidean geometry (§8).

**What is still missing.** A norm measures length but not *angle*. Yet the central
operations of statistics — projecting onto a subspace, decorrelating coordinates,
defining principal components — are all about perpendicularity. Chapter 3 adds the
**inner product**, the structure that defines angle and orthogonality, and proves
the result that rescues us from the loss of compactness: in a complete inner
product space, every closed convex set contains a unique nearest point. That
**projection theorem** is the geometric heart of functional data analysis, and
everything in Part II is built on it.

---

## Appendix A — Solutions to the exercises

**Exercise 1 (reverse triangle).** Already in Proposition 1.2:
$\|x\| = \|(x-y) + y\| \le \|x-y\| + \|y\|$ gives $\|x\| - \|y\| \le \|x-y\|$;
swapping $x,y$ gives $\|y\| - \|x\| \le \|x-y\|$; combine. $\blacksquare$

**Exercise 2 (discrete metric is not a norm metric).** On any nonzero vector space
with the discrete metric $d$, suppose $d(x,y) = \|x-y\|$ for some norm. Pick $x
\ne 0$. Then $\|x\| = d(x,0) = 1$, but $\|2x\| = d(2x,0) = 1$ too, while (N3)
demands $\|2x\| = 2\|x\| = 2$. Contradiction; the discrete metric comes from no
norm. $\blacksquare$

**Exercise 3 ($\|\cdot\|_p \to \|\cdot\|_\infty$).** Fix $x \in \mathbb{F}^n$, let
$M = \|x\|_\infty = \max_i |x_i|$, attained by $m \ge 1$ indices. Then
$M = (M^p)^{1/p} \le \|x\|_p = (\sum_i |x_i|^p)^{1/p} \le (n M^p)^{1/p} =
n^{1/p} M$. Since $n^{1/p} \to 1$ as $p \to \infty$, the squeeze gives $\|x\|_p
\to M = \|x\|_\infty$. (This is why "$\infty$" names the max norm.) $\blacksquare$

**Exercise 4 (Young equality).** Equality in Lemma 2.1 forces equality in the
concavity step $\ln(\frac1p a^p + \frac1q b^q) \ge \frac1p \ln a^p + \frac1q \ln
b^q$. Strict concavity of $\ln$ gives equality iff the two points $a^p$ and $b^q$
coincide, i.e. $a^p = b^q$. $\blacksquare$

**Exercise 5 (Cauchy–Schwarz as a special case).** Put $p = q = 2$ in Theorem 2.2:
$\sum_i |x_i y_i| \le \|x\|_2 \|y\|_2$, which is Cauchy–Schwarz. Then $|\sum_i x_i
y_i| \le \sum_i |x_i y_i| \le \|x\|_2\|y\|_2$ over either field, the first step by
the iterated scalar triangle inequality (Prop. 8.1 of Ch. 1). $\blacksquare$

**Exercise 6.** If $x \in \ell^1$ then $|x_k| \to 0$, so for large $k$, $|x_k|
\le 1$ and $|x_k|^2 \le |x_k|$; hence $\sum |x_k|^2 \le \sum |x_k| < \infty$ and
$x \in \ell^2$. Likewise $\ell^2 \subseteq \ell^\infty$. For the norm chain:
$\|x\|_\infty = \sup_k |x_k| \le (\sum_k |x_k|^2)^{1/2} = \|x\|_2$ (one term under
a sum of non-negative terms), and $\|x\|_2^2 = \sum_k |x_k|^2 \le (\sum_k
|x_k|)^2 = \|x\|_1^2$ (cross terms are non-negative), so $\|x\|_2 \le \|x\|_1$.
$\blacksquare$

**Exercise 7 (integral $p$-norms on a finite interval).** Fix $f \in C[0,1]$ and
$1 \le p < r$. We want $\|f\|_p \le \|f\|_r$, i.e. $\int_0^1 |f|^p \le
(\int_0^1 |f|^r)^{p/r}$ (since $t \mapsto t^{1/p}$ is increasing on
$[0,\infty)$). Write the left side as a Hölder pairing: $|f|^p = |f|^{p/r
\cdot r} = (|f|^r)^{p/r}$, so
$$
\int_0^1 |f|^p = \int_0^1 (|f|^r)^{p/r} \cdot 1 .
$$
Apply integral Hölder (Proposition B.1) with exponents $\alpha = r/p$
and $\beta = r/(r-p)$, which are conjugate since $\frac1\alpha + \frac1\beta =
\frac{p}{r} + \frac{r-p}{r} = 1$:
$$
\int_0^1 |f|^p \le \Big(\int_0^1 |f|^r\Big)^{p/r}
\Big(\int_0^1 1\Big)^{1-p/r} = \|f\|_r^p .
$$
Taking $p$ th roots gives $\|f\|_p \le \|f\|_r$.

*Why the reverse of Exercise 6?* In $\ell^p$, each coordinate contributes
separately and there is no fixed "mass budget," so summability of $|x_k|^p$
gets **harder** as $p$ grows ($\ell^1 \supseteq \ell^2 \supseteq \cdots$). On
$[0,1]$, the interval has **finite length** $\int_0^1 1 = 1$, and Hölder lets a
lower power of $|f|$ borrow control from a higher one. A large exponent $r$
penalizes spikes in $|f|$ more severely, so $\int |f|^r < \infty$ is the
**stronger** condition; once it holds, finiteness of $\int |f|^p$ for smaller
$p < r$ follows automatically. Chapter 5 states the same conclusion as
$L^r[0,1] \subseteq L^p[0,1]$. $\blacksquare$

**Exercise 8 ($\ell^\infty$ complete; $c_0$ closed).** *Completeness:* if
$(x_n)_{n\ge1}$ is Cauchy in $\ell^\infty$ (with $x_n = (x_{n,k})_{k\ge1}$), each
coordinate is Cauchy (since
$|x_{n,k} - x_{m,k}| \le \|x_n - x_m\|_\infty$), giving a pointwise
limit $y = (y_k)_{k\ge1}$. From $\sup_k |x_{n,k} - x_{m,k}| < \varepsilon$ let $m \to \infty$:
$\sup_k |x_{n,k} - y_k| \le \varepsilon$, so $y \in \ell^\infty$ and $x_n
\to y$ uniformly over coordinates. *$c_0$ closed:* let $x_n \in c_0$,
$x_n \to y$ in $\ell^\infty$. Given $\varepsilon$, fix $n$ with $\|x_n -
y\|_\infty < \varepsilon/2$, then $K$ with $|x_{n,k}| < \varepsilon/2$ for $k >
K$; then $|y_k| \le |y_k - x_{n,k}| + |x_{n,k}| < \varepsilon$ for $k > K$, so
$y_k \to 0$, i.e. $y \in c_0$. By Proposition 5.4, $c_0$ is Banach. $\blacksquare$

**Exercise 9 ($\|\cdot\|_2$ vs $\|\cdot\|_\infty$ inequivalent on $C[0,1]$).**
Always $\|f\|_2 \le \|f\|_\infty$. For the reverse, reuse the spikes $f_n$ of
Theorem 2.6 (Ch. 1): $\|f_n\|_\infty = 1$ but $\|f_n\|_2^2 = \int_0^{1/n}(1-nt)^2
dt = \tfrac{1}{3n} \to 0$, so $\|f_n\|_\infty / \|f_n\|_2 = \sqrt{3n} \to \infty$.
No constant $C$ with $\|f\|_\infty \le C\|f\|_2$ exists. $\blacksquare$

**Exercise 10 (parallelogram law fails for $\|\cdot\|_\infty$ on $C[0,1]$).** Take
$f(t) = 1$ (constant) and $g(t) = t$. Then $\|f\|_\infty = 1$, $\|g\|_\infty = 1$,
$\|f+g\|_\infty = \sup_t (1+t) = 2$, $\|f-g\|_\infty = \sup_t |1-t| = 1$. (PL)
would require $2^2 + 1^2 = 2(1) + 2(1)$, i.e. $5 = 4$ — false. So $\|\cdot\|_\infty$
on $C[0,1]$ comes from no inner product. $\blacksquare$

---

## Appendix B — The integral inequalities, proved with the Riemann integral

The Reading after Theorem 2.3 asserted that "replace sums by integrals and the
*same proofs*" give Hölder and Minkowski for functions on $[a,b]$. We make this
precise here. For **continuous** functions the argument needs nothing beyond
Young's inequality (Lemma 2.1) and the elementary properties of the Riemann
integral; no measure theory is involved. The only thing the Riemann integral
cannot supply is *completeness*, and that — not the inequalities — is what will
force the Lebesgue integral in Chapter 5 (see the Note at the end).

**Standing assumptions.** Fix conjugate exponents $p, q \in (1,\infty)$
($\frac1p+\frac1q=1$) and let $f, g \in C[a,b]$. Since $t \mapsto |t|^r$ is
continuous for every $r \ge 1$, and sums, products, and compositions of
continuous functions are continuous, each integrand below ($|f|^p$, $|g|^q$,
$|fg|$, $|f+g|^p$, $|f+g|^{p-1}$, and the normalized versions) is continuous on
$[a,b]$, hence Riemann integrable. Write
$$
\|f\|_p = \Big(\int_a^b |f(t)|^p\,dt\Big)^{1/p}.
$$
We use only the standard properties of the Riemann integral recalled in the
prerequisites: it is **linear**, it is **monotone** (if $\varphi \le \psi$
pointwise with both integrable, then $\int_a^b\varphi \le \int_a^b\psi$), and a
**continuous, non-negative integrand with vanishing integral is identically
zero** (if $h \ge 0$ is continuous and $h(t_0) > 0$, then $h > \tfrac12 h(t_0)$ on
a subinterval around $t_0$, forcing $\int_a^b h > 0$).

### Proposition B.1 (Hölder's inequality, integral form)
For $f, g \in C[a,b]$ and conjugate $p, q \in (1,\infty)$,
$$
\int_a^b |fg| \;\le\; \|f\|_p\,\|g\|_q .
$$

*Proof.* If $\|f\|_p = 0$ then $\int_a^b |f|^p = 0$ with $|f|^p$ continuous and
non-negative, so $|f|^p \equiv 0$, i.e. $f \equiv 0$, and both sides vanish;
likewise if $\|g\|_q = 0$. Otherwise define, for each $t \in [a,b]$,
$$
a(t) = \frac{|f(t)|}{\|f\|_p}, \qquad b(t) = \frac{|g(t)|}{\|g\|_q} .
$$
By Young's inequality (Lemma 2.1) applied at each point $t$,
$$
a(t)\,b(t) \;\le\; \frac{a(t)^p}{p} + \frac{b(t)^q}{q} .
$$
Both sides are continuous, hence integrable; monotonicity and linearity give
$$
\int_a^b a\,b
\;\le\; \frac1p\int_a^b a^p + \frac1q\int_a^b b^q
= \frac1p\cdot\frac{\int_a^b |f|^p}{\|f\|_p^p}
+ \frac1q\cdot\frac{\int_a^b |g|^q}{\|g\|_q^q}
= \frac1p + \frac1q = 1 .
$$
Multiplying through by $\|f\|_p\|g\|_q$ yields $\int_a^b |fg| \le \|f\|_p\|g\|_q$.
$\blacksquare$

This is, symbol for symbol, the proof of Theorem 2.2 with $\sum_i$ replaced by
$\int_a^b$ and the normalized $a_i, b_i$ replaced by the functions $a(t), b(t)$.

### Proposition B.2 (Minkowski's inequality, integral form)
For $f, g \in C[a,b]$ and $1 \le p < \infty$,
$$
\|f+g\|_p \;\le\; \|f\|_p + \|g\|_p .
$$

*Proof.* For $p = 1$, the scalar triangle inequality gives $|f+g| \le |f| + |g|$
pointwise, and monotonicity with linearity give $\int_a^b |f+g| \le \int_a^b |f|
+ \int_a^b |g|$. Now let $p > 1$ with conjugate $q = p/(p-1)$. If $\|f+g\|_p = 0$
there is nothing to prove. Otherwise multiply the pointwise bound $|f+g| \le |f|
+ |g|$ by $|f+g|^{p-1} \ge 0$ and integrate:
$$
\|f+g\|_p^p = \int_a^b |f+g|^p
\;\le\; \int_a^b |f|\,|f+g|^{p-1} + \int_a^b |g|\,|f+g|^{p-1} .
$$
Apply Proposition B.1 to each term with exponents $p$ and $q$. Since
$(p-1)q = p$, the second factor is $\big(\int_a^b |f+g|^{(p-1)q}\big)^{1/q} =
\|f+g\|_p^{p/q}$, so
$$
\int_a^b |f|\,|f+g|^{p-1} \le \|f\|_p\,\|f+g\|_p^{p/q},
\qquad
\int_a^b |g|\,|f+g|^{p-1} \le \|g\|_p\,\|f+g\|_p^{p/q} .
$$
Hence $\|f+g\|_p^p \le \big(\|f\|_p + \|g\|_p\big)\,\|f+g\|_p^{p/q}$. Dividing by
$\|f+g\|_p^{p/q} > 0$ and using $p - \tfrac pq = p\big(1 - \tfrac1q\big) = 1$
gives the claim. $\blacksquare$

Again this is the proof of Theorem 2.3 verbatim, with sums replaced by integrals
and the finite Hölder (Theorem 2.2) replaced by Proposition B.1.

**Consequence: the $p$-norms on $C[a,b]$.** Proposition B.2 supplies the one
missing axiom, so $\|\cdot\|_p$ is a genuine norm on $C[a,b]$ for every
$p \in [1,\infty)$ — completing the claim asserted without proof in Example 1.4.
Checking Definition 1.1:

- **(N1)** $\|f\|_p \ge 0$, since the integrand $|f|^p \ge 0$ has non-negative
  integral;
- **(N2)** $\|f\|_p = 0 \iff f = 0$: if $f \equiv 0$ the integral is $0$;
  conversely $\int_a^b |f|^p = 0$ with $|f|^p$ continuous and non-negative forces
  $f \equiv 0$ by the vanishing-integral property;
- **(N3)** $\|\lambda f\|_p = |\lambda|\,\|f\|_p$, pulling $|\lambda|^p$ out of
  the integral by linearity;
- **(N4)** the triangle inequality is Proposition B.2.

> **Note (Riemann now, Lebesgue later).** Everything above is established with the
> Riemann integral alone; the inequalities and all four norm axioms hold on
> $C[a,b]$ with no appeal to measure theory. What the Riemann integral cannot
> repair is **completeness**. The space $(C[a,b], \|\cdot\|_p)$ is a normed space
> but *not* a Banach space: for $p = 1$ this is exactly Theorem 5.8 of Chapter 1,
> where a Cauchy sequence of continuous functions converges in $\|\cdot\|_1$ to a
> discontinuous limit lying outside $C[a,b]$. Enlarging the space to recover the
> missing limits produces its completion $L^p[a,b]$, and on that larger class the
> definiteness (N2) can no longer be obtained from continuity — a function that is
> nonzero only on a negligible set has zero norm — so it requires
> almost-everywhere identification. Building that larger class and its integral is
> the work of Chapter 5, where Propositions B.1 and B.2 reappear in their final
> form for all of $L^p$. The proofs there are these proofs; only the class of
> admissible $f, g$, and the meaning of "$=0$", change.

---

← [Chapter 1: Metric Spaces](01_metric_spaces.md) · [README](README.md) · → [Chapter 3: Inner product & Hilbert spaces](03_hilbert_spaces.md)
