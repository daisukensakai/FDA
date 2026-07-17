# Chapter 6 — Operators, Functionals, and the Riesz Representation Theorem

*Spaces are the stage; **operators** are the action. A covariance is an operator on
$L^2$; smoothing is an operator; differentiation is an operator (a dangerous,
unbounded one); functional PCA will be the diagonalization of an operator. This
chapter builds the working theory of linear maps between Hilbert (and Banach)
spaces: continuity is the same as boundedness, the operator norm organizes the
maps into a Banach space of their own, every continuous functional on a Hilbert
space is secretly an inner product (Riesz), and every bounded operator has an
adjoint. The chapter ends with the self-adjoint, positive, and Hilbert–Schmidt
operators — exactly the species the covariance operator belongs to.*

**Prerequisites.** [Chapter 2](02_normed_banach.md) (norms, Banach spaces,
finite-dimensional facts), [Chapter 3](03_hilbert_spaces.md) (inner product,
projection, $H = M\oplus M^\perp$), [Chapter 5](05_lebesgue_lp.md) ($L^2$ is a
Hilbert space; integrals).

> **The spine of the chapter.** **Boundedness $=$ continuity** (Theorem 1.3) makes
> "operator" mean "bounded operator," and **Lemma 1.4** records the payoff used
> constantly thereafter: a bounded $T$ passes through convergent series. The
> **Riesz representation theorem**
> (Theorem 4.1, Corollary 4.2) — every continuous functional is $\langle\cdot,y\rangle$ — says a
> Hilbert space *is its own dual*, and from it the **adjoint** $T^*$ exists for
> every bounded $T$ (Theorem 5.1). These two give the language for the rest of the
> book: self-adjoint, positive, and Hilbert–Schmidt operators (§5, §7), of which
> the covariance operator of Part II is the leading example.

---

## 0. Orientation

A linear operator is just a linear map between vector spaces; what is new in
infinite dimensions is that linearity no longer guarantees continuity (Chapter 1
already showed evaluation can be discontinuous). So the first order of business is
to pin down *which* linear maps are continuous — the **bounded** ones — and to
measure their size with the **operator norm**. Then two structural theorems do the
heavy lifting. Riesz representation collapses the potentially mysterious dual space
of a Hilbert space back into the space itself. Adjoints give every operator a
companion, and single out the self-adjoint operators — the infinite-dimensional
analogue of symmetric matrices, and the ones we will diagonalize in Chapter 7 to
do functional PCA in Chapter 10.

---

## 1. Bounded linear operators

Let $X, Y$ be normed spaces over $\mathbb{F}$. A map $T : X \to Y$ is **linear** if
$T(\alpha x + x') = \alpha Tx + Tx'$. We write $Tx$ for $T(x)$.

### Definition 1.1 (bounded operator)
A linear operator $T : X \to Y$ is **bounded** if there is a constant $C \ge 0$
with
$$
\|Tx\|_Y \le C\,\|x\|_X \qquad \text{for all } x \in X.
$$

### Definition 1.2 (operator norm)
The **operator norm** of a bounded $T$ is
$$
\|T\| = \sup_{x \ne 0} \frac{\|Tx\|}{\|x\|} = \sup_{\|x\| \le 1} \|Tx\| = \sup_{\|x\|=1}\|Tx\| ,
$$
the smallest valid $C$. By construction $\|Tx\| \le \|T\|\,\|x\|$ for all $x$.

### Theorem 1.3 (boundedness $=$ continuity)
For a linear operator $T : X \to Y$, the following are equivalent:
1. $T$ is continuous;
2. $T$ is continuous at $0$;
3. $T$ is bounded;
4. $T$ is Lipschitz (hence uniformly continuous).

*Proof.* $(1)\Rightarrow(2)$ is immediate: continuity at every point includes
continuity at $0$. $(2)\Rightarrow(3)$: continuity at $0$ with
$\varepsilon = 1$ gives $\delta > 0$ such that $\|x\| \le \delta \Rightarrow \|Tx\|
\le 1$. For any $x \ne 0$, the vector $\delta x/\|x\|$ has norm $\delta$, so
$\|T(\delta x/\|x\|)\| \le 1$, i.e. $\|Tx\| \le \tfrac1\delta\|x\|$; thus $T$ is
bounded with $C = 1/\delta$. $(3)\Rightarrow(4)$: $\|Tx - Tx'\| = \|T(x-x')\| \le
\|T\|\,\|x - x'\|$, Lipschitz with constant $\|T\|$. $(4)\Rightarrow(1)$: Lipschitz
maps are continuous (Corollary 4.8 of Ch. 1). $\blacksquare$

> **Reading (the central dichotomy).** In finite dimensions every linear map is
> continuous (Corollary 6.4 of Ch. 2), so this theorem is invisible there. In
> infinite dimensions it is the dividing line: bounded operators are the tame,
> usable ones, and "bounded" literally means "a small change in the input function
> produces a controlled change in the output." Every operator a practitioner builds
> on purpose — smoothing, averaging, integral transforms — is bounded; the
> conspicuous exception, differentiation, is *not*, and that single fact (Example
> 1.8) is the reason FDA must regularize.

### Lemma 1.4 (bounded operators pass through convergent series)
If $T : X \to Y$ is bounded and $\sum_n x_n$ converges in $X$, then $\sum_n Tx_n$
converges in $Y$ and
$$
T\Big(\sum_n x_n\Big) = \sum_n T x_n .
$$

*Proof.* Let $s_N = \sum_{n=1}^N x_n$, so $s_N \to s := \sum_n x_n$. Linearity
gives $Ts_N = \sum_{n=1}^N Tx_n$. By Theorem 1.3 and sequential continuity
(Proposition 4.2(3) of Ch. 1), $Ts_N \to Ts$. Hence the series $\sum_n Tx_n$
converges to $Ts$. $\blacksquare$

> **Reading.** This is the operator analogue of passing a limit through an inner
> product (Chapter 3, Proposition 2.6). Finite linearity alone is not enough for
> infinite sums: continuity supplies the missing step $T(\lim s_N) = \lim Ts_N$.
> Every expansion of the form $Tx = \sum_k \langle x, e_k\rangle\, Te_k$ in this
> chapter and the next is licensed by this lemma.

### Example 1.5 (matrices / finite rank)
If $\dim X < \infty$, every linear $T : X \to Y$ is bounded (Corollary 6.4 of
Ch. 2). With orthonormal bases, $T$ is a matrix; its operator norm (for the
Euclidean norms) is its largest singular value. This is the picture Chapter 7
generalizes. $\square$

### Example 1.6 (integral / Fredholm operators — the covariance prototype)
Let $k \in L^2([a,b]^2)$ (a **kernel** — a square-integrable function of two
variables). Define $T_k : L^2[a,b] \to L^2[a,b]$ by
$$
(T_k f)(s) = \int_a^b k(s,t)\, f(t)\, dt .
$$
Think of $k(s,t)$ as a continuum analogue of a matrix entry $A_{st}$: the output
at $s$ is a weighted average of the input values $f(t)$, with weights $k(s,\cdot)$.
We claim $T_k$ is bounded with $\|T_k\| \le \|k\|_{L^2}$.

**Step 1 (pointwise bound).** Fix $s$ and view the integral as an inner product in
$t$. Cauchy–Schwarz on $L^2[a,b]$ gives
$$
\bigl|(T_k f)(s)\bigr|
= \Bigl|\int_a^b k(s,t)\, f(t)\, dt\Bigr|
\le \Bigl(\int_a^b |k(s,t)|^2\,dt\Bigr)^{1/2}
\Bigl(\int_a^b |f(t)|^2\,dt\Bigr)^{1/2}
= \|f\| \Bigl(\int_a^b |k(s,t)|^2\,dt\Bigr)^{1/2} .
$$
Squaring both sides,
$$
|(T_k f)(s)|^2
\le \|f\|^2 \int_a^b |k(s,t)|^2\, dt .
$$
(This holds for almost every $s$: for each fixed $s$, the slice $t\mapsto k(s,t)$
lies in $L^2[a,b]$ for a.e.\ $s$, by Fubini–Tonelli below.)

**Step 2 (integrate in $s$).** Integrate the inequality over $s$:
$$
\|T_k f\|^2
= \int_a^b |(T_k f)(s)|^2\, ds
\le \|f\|^2 \int_a^b \Bigl(\int_a^b |k(s,t)|^2\, dt\Bigr) ds .
$$
The double integral on the right is exactly $\|k\|_{L^2([a,b]^2)}^2$: Fubini–Tonelli
(Ch.\ 5 Facts 4.5) lets us rewrite the iterated integral as
$\iint_{[a,b]^2} |k(s,t)|^2\, ds\,dt$, and guarantees that
$s\mapsto \int_a^b |k(s,t)|^2\,dt$ is measurable (so the outer integral is well
defined). Thus
$$
\|T_k f\|^2 \le \|k\|_{L^2}^2 \|f\|^2 ,
$$
i.e.\ $\|T_k f\| \le \|k\|_{L^2}\|f\|$, so $T_k$ is bounded with
$\|T_k\| \le \|k\|_{L^2}$.

**This is the single most important operator in the book:** the covariance
operator of a random function (Chapter 9) is exactly of this form, with $k$ the
covariance kernel. $\square$

### Example 1.7 (multiplication operators)
For $\varphi \in L^\infty[a,b]$, the operator $(M_\varphi f)(t) = \varphi(t)f(t)$
is bounded on $L^2$ with $\|M_\varphi\| = \|\varphi\|_\infty$ (Exercise 2). $\square$

### Example 1.8 (differentiation is unbounded)
Let $D = \tfrac{d}{dt}$ on the (dense) domain of $C^1$ functions inside $L^2[0,1]$.
The functions $f_n(t) = \sin(n\pi t)$ have $\|f_n\|^2 = \int_0^1 \sin^2(n\pi t)\,dt
= \tfrac12$, a constant, while $f_n'(t) = n\pi\cos(n\pi t)$ has $\|f_n'\|^2 =
\tfrac{(n\pi)^2}{2} \to \infty$. So $\|Df_n\|/\|f_n\| = n\pi \to \infty$: no bound
$C$ exists, and $D$ is **unbounded** (indeed not extendable to a continuous
operator on $L^2$). $\square$

> **In practice (why differentiation must be tamed).** Example 1.8 is the precise
> reason you cannot simply differentiate noisy functional data: differentiation
> *amplifies high frequencies without limit*, so a tiny high-frequency wiggle (the
> noise) becomes an enormous error in the derivative. The cures of Chapter 11 —
> smoothing, penalized/regularized estimation, projecting onto a smooth subspace —
> are all ways of replacing the unbounded $D$ with a bounded approximation. The
> theory tells the practitioner *that this is necessary*, not optional.

> **Exercise 1.** With orthonormal bases, show a finite-dimensional operator acts
> as a matrix $A = (a_{ij})$, $a_{ij} = \langle Te_j, f_i\rangle$.
>
> **Exercise 2 (\*necessary).** Show $M_\varphi$ is bounded on $L^2$ iff $\varphi \in L^\infty$,
> with $\|M_\varphi\| = \|\varphi\|_\infty$.
>
> **Exercise 3.** Verify the norms in Example 1.8 ($\|f_n\|^2 = \tfrac12$,
> $\|f_n'\|^2 = (n\pi)^2/2$) to confirm $D$ is unbounded.

---

## 2. The space $B(X,Y)$ of bounded operators

Write $B(X,Y)$ for the set of all bounded linear operators $X\to Y$. When the
domain and codomain coincide we abbreviate
$$
B(X) := B(X,X).
$$
Composition is then an internal operation on $B(X)$: if $T\in B(X)$, the iterates
$T^2 = TT$, $T^3 = T\,T^2$, and so on all lie in $B(X)$, with
$\|T^k\| \le \|T\|^k$ by the submultiplicativity proved next. (That is what makes
the Neumann series $\sum_k T^k$ a series *in* $B(X)$.)

A **linear functional** on a vector space $X$ over $\mathbb{F}$ is a linear map
$\varphi : X \to \mathbb{F}$ — an operator whose values are scalars. If $X$ is
normed, $\varphi$ is a **bounded linear functional** when
$\varphi \in B(X,\mathbb{F})$, i.e. $|\varphi(x)| \le C\|x\|$ for some $C$ and
all $x$. The **dual space** of $X$ is
$$
X^* := B(X,\mathbb{F}),
$$
the space of all bounded linear functionals on $X$. In operator-theoretic
contexts below, “functional” alone means a *bounded* linear functional (an
element of some dual), unless continuity is explicitly denied — as for
evaluation on $(C[a,b],d_1)$ in Chapter 1.

### Theorem 2.1 ($B(X,Y)$ is a normed space; Banach when $Y$ is)
The set $B(X,Y)$ of bounded operators $X \to Y$, with the operator norm, is a
normed space. The operator norm is **submultiplicative**: for $T \in B(X,Y)$ and
$S \in B(Y,Z)$, $\|ST\| \le \|S\|\,\|T\|$. If $Y$ is complete, then $B(X,Y)$ is
complete (a Banach space).

*Proof.* That $\|\cdot\|$ is a norm is Exercise 4; submultiplicativity:
$\|STx\| \le \|S\|\,\|Tx\| \le \|S\|\,\|T\|\,\|x\|$. For completeness, let $(T_n)$
be Cauchy in $B(X,Y)$. For each $x$, $\|T_n x - T_m x\| \le \|T_n - T_m\|\,\|x\|$,
so $(T_n x)$ is Cauchy in the complete space $Y$ and converges; define $Tx := \lim_n
T_n x$. Linearity: $T(\lambda x + x') = \lim_n (\lambda T_n x + T_n x') = \lambda
Tx + Tx'$, since limits respect addition and scaling (as in Ch. 2, (N3)–(N4)).
Boundedness: $(\|T_n\|)$ is Cauchy
hence bounded by some $C$, and $\|Tx\| = \lim_n \|T_n x\| \le C\|x\|$. Convergence
in operator norm: given $\varepsilon$, take $N$ with $\|T_n - T_m\| < \varepsilon$
for $m,n \ge N$; for each $n \ge N$, letting $m \to \infty$ in $\|T_n x - T_m x\|
< \varepsilon\|x\|$ gives $\|T_n x - Tx\| \le \varepsilon\|x\|$ for all $x$, i.e.
$\|T_n - T\| \le \varepsilon$. So $T_n \to T$. $\blacksquare$

### Corollary 2.2 (continuity of operator multiplication)
Submultiplicativity makes composition continuous in the operator norm. Precisely:
if $A \in B(Y,Z)$ and $B \in B(X,Y)$ are fixed, the maps $T \mapsto AT$ on
$B(X,Y)$ and $T \mapsto TB$ on $B(Y,Z)$ are (Lipschitz) continuous. Moreover,
composition $(A,B)\mapsto AB$ is **jointly continuous**
$B(Y,Z)\times B(X,Y)\to B(X,Z)$.

*Proof.* Left multiplication: $\|AT - AS\| = \|A(T-S)\| \le \|A\|\,\|T-S\|$. Right
multiplication is the same with the factors swapped. For joint continuity, if
$A_n\to A$ and $B_n\to B$ then
$$
\|A_n B_n - AB\|
= \|A_n(B_n-B) + (A_n-A)B\|
\le \|A_n\|\,\|B_n-B\| + \|A_n-A\|\,\|B\|;
$$
convergent sequences are bounded, so $\|A_n\|$ is bounded and both terms vanish.
$\blacksquare$

### Corollary 2.3 (the dual space is always Banach)
For any normed space $X$, the dual $X^* = B(X, \mathbb{F})$ is a Banach space.

*Proof.* $X^* = B(X, \mathbb{F})$ by the convention above, and the scalar field
$\mathbb{F}$ is complete — $\mathbb{R}$ from real analysis (Ch. 1, §5),
$\mathbb{C}$ by Prop. 8.2 of Ch. 1 — so Theorem 2.1 applies with
$Y = \mathbb{F}$. $\blacksquare$

### Proposition 2.4 (Neumann series)
Let $X$ be a Banach space and $T \in B(X)$ with $\|T\| < 1$. Then $I - T$ is
invertible, with bounded inverse
$$
(I - T)^{-1} = \sum_{k=0}^\infty T^k, \qquad \|(I-T)^{-1}\| \le \frac{1}{1 - \|T\|}.
$$

*Proof.* By submultiplicativity $\|T^k\| \le \|T\|^k$, so $\sum_k \|T^k\| \le
\sum_k \|T\|^k = \tfrac{1}{1-\|T\|} < \infty$; since $B(X)$ is Banach (Theorem 2.1),
the series converges to some $S \in B(X)$ (absolute-convergence criterion,
Theorem 4.3 of Ch. 2), and the same estimate yields
$\|S\| \le \sum_k \|T\|^k = 1/(1-\|T\|)$.

It remains to check that $S$ is the two-sided inverse of $I-T$. Write
$S_n := \sum_{k=0}^n T^k$ for the partial sums, so $S_n \to S$ in operator
norm. Expanding and cancelling gives the geometric telescoping
$$
(I-T)S_n
= (I-T)(I + T + T^2 + \cdots + T^n)
= I - T^{n+1},
$$
and likewise $S_n(I-T) = I - T^{n+1}$. Now
$\|T^{n+1}\| \le \|T\|^{n+1} \to 0$ because $\|T\| < 1$, so $T^{n+1} \to 0$ in
$B(X)$. Left and right multiplication by the fixed operator $I-T$ are continuous
(Corollary 2.2), so
$$
(I-T)S_n \to (I-T)S, \qquad S_n(I-T) \to S(I-T).
$$
Passing to the limit in the telescoping identities therefore yields
$(I-T)S = I$ and $S(I-T) = I$. Thus $I-T$ is invertible with
$(I-T)^{-1} = S$. $\blacksquare$

> **Reading.** The Neumann series is the operator analogue of the geometric series
> $\frac{1}{1-x} = \sum x^k$, and it is the reason "small perturbations of an
> invertible operator stay invertible." It will reappear when we study resolvents
> $(T - \lambda I)^{-1}$ and the spectrum in Chapter 7.

> **Exercise 4 (\*necessary).** Prove the operator norm is a norm on $B(X,Y)$ and is
> submultiplicative, $\|ST\| \le \|S\|\|T\|$.

---

## 3. Linear functionals on a Hilbert space

The dual $X^* = B(X,\mathbb{F})$ is the space of bounded linear functionals on $X$
(§2). For a general Banach space its elements need not have a concrete
description. For a **Hilbert** space $H$, by contrast, every bounded linear
functional is an inner product against a fixed vector. We first record the easy
direction (inner products give functionals); Theorem 4.1 will prove the converse.

### Proposition 3.1 (inner products are functionals)
Let $H$ be a Hilbert space and $y \in H$ fixed. Then $\varphi_y(x) := \langle x, y
\rangle$ is a bounded linear functional with $\|\varphi_y\| = \|y\|$.

*Proof.* Linearity is linearity of the inner product in the first slot.
Boundedness: $|\varphi_y(x)| = |\langle x,y\rangle| \le \|x\|\,\|y\|$ by
Cauchy–Schwarz, so $\|\varphi_y\| \le \|y\|$. Equality: if $y \ne 0$, take $x =
y/\|y\|$ (unit norm); then $\varphi_y(x) = \langle y,y\rangle/\|y\| = \|y\|$, so
$\|\varphi_y\| \ge \|y\|$. $\blacksquare$

### Example 3.2 (functionals you have already met)
- On $L^2[a,b]$: for fixed $g$, $f \mapsto \int_a^b f\overline g = \langle f, g
  \rangle$ is bounded with norm $\|g\|_2$ — a *weighted average* or *contrast* of
  the data.
- On $C[a,b]$ with $\|\cdot\|_\infty$: evaluation $\operatorname{ev}_{t_0}(f) =
  f(t_0)$ is bounded with norm $1$. But on $L^2[a,b]$ evaluation is **not** a
  bounded functional — indeed not even well defined, since elements are a.e.
  classes (Chapter 5, §5). This asymmetry is the seed of Chapter 8. $\square$

> **Exercise 5.** On $(C[0,1],\|\cdot\|_\infty)$, show that
> $\|\operatorname{ev}_{t_0}\| = 1$. (Hint: $|\operatorname{ev}_{t_0}(f)| \le
> \|f\|_\infty$, and the constant function $f\equiv 1$ attains equality.) Why does
> this *not* contradict Proposition 3.1 / Theorem 4.1 (“every bounded functional on
> a Hilbert space is an inner product”)?

> **Reading.** Proposition 3.1 says every
> inner-product map $\langle\cdot,y\rangle$ lies in $H^*$. The Riesz theorem
> (Theorem 4.1) says these are *all* of $H^*$: every bounded linear functional on
> a Hilbert space is of that form. There is no clash with Example 3.2.
> Evaluation on $C[a,b]$ lives on a space that is **not** Hilbert, so Riesz does
> not apply; evaluation on $L^2$ is **not** an element of $(L^2)^*$, so it is
> outside the class the theorem classifies.

---

## 4. The Riesz representation theorem

### Theorem 4.1 (Riesz–Fréchet representation)
Let $H$ be a Hilbert space. For every $\varphi \in H^*$ there is a **unique** $y
\in H$ with
$$
\varphi(x) = \langle x, y\rangle \quad\text{for all } x \in H, \qquad \text{and}\qquad \|\varphi\| = \|y\| .
$$

*Proof.*
*Existence.* If $\varphi = 0$, take $y = 0$. Otherwise let $M = \ker\varphi$:
closed because $\varphi$ is continuous, and proper because $\varphi \ne 0$. By the
orthogonal decomposition (Theorem 5.3 of Ch. 3), $H = M \oplus M^\perp$. If
$M^\perp = \{0\}$ we would have $H = M$, contradicting properness; so choose a
unit vector $z \in M^\perp$ and set $y = \overline{\varphi(z)}\,z$. To check
$\varphi(x) = \langle x,y\rangle$ for arbitrary $x \in H$, form
$$
u = \varphi(x)\,z - \varphi(z)\,x .
$$
Then $\varphi(u) = 0$, so $u \in M$, and therefore $u \perp z$. Expanding
$\langle u, z\rangle = 0$ gives
$$
\varphi(x) = \varphi(z)\langle x, z\rangle = \langle x,\, \overline{\varphi(z)}\,z\rangle
= \langle x, y\rangle ,
$$
as required.

*Uniqueness.* If $\langle x,y\rangle = \langle x,y'\rangle$ for all $x$, then
$\langle x, y-y'\rangle = 0$ for all $x$; take $x = y-y'$ to get $y = y'$.

*Norm.* $\|\varphi\| = \|\varphi_y\| = \|y\|$ by Proposition 3.1. $\blacksquare$

### Corollary 4.2 ($H$ is its own dual)
The map $J : H \to H^*$, $J(y) = \varphi_y = \langle\cdot, y\rangle$, is a
conjugate-linear isometric bijection. Thus $H$ is, up to conjugation, **its own
dual.**

*Proof.* Conjugate-linearity: $J(\lambda y) = \langle\cdot, \lambda y\rangle =
\overline\lambda\langle\cdot, y\rangle = \overline\lambda J(y)$. Isometry (hence
injectivity) is Proposition 3.1; surjectivity is Theorem 4.1. $\blacksquare$

> **Reading (a geometric view of the same proof).** The auxiliary $u$ obscures a
> simple picture: $M^\perp$ is one-dimensional (any nonzero functional has
> one-dimensional cokernel), so $M^\perp = \operatorname{span}\{z\}$ and every
> $x$ splits as $x = m + \langle x,z\rangle z$ with $m\in M$. Then
> $\varphi(x) = \varphi(z)\langle x,z\rangle$ at once — no $u$ required. Making
> $\dim M^\perp = 1$ precise is a worthwhile exercise; the argument above avoids
> that lemma by manufacturing $u\in M$ directly.
>
> **Remark (intuition).** A nonzero continuous linear functional only “sees” one
> direction: it kills a hyperplane $M$ and distinguishes vectors by how much they
> stick out of $M$. So $\varphi$ is really orthogonal projection onto that leftover
> line $M^\perp$, followed by a scalar scaling into $\mathbb{F}$. The representing
> vector $y$ is just that line, with length and phase chosen to match the scaling.

> **Reading (Hilbert space is self-dual).** This theorem is why Hilbert spaces are
> so much friendlier than general Banach spaces: the dual, which could be an exotic
> new object, is just $H$ again. Three payoffs follow immediately. (i) **Adjoints
> exist** (§5) — the whole reason is Riesz. (ii) **Weak convergence** $x_n
> \rightharpoonup x$ ("$\langle x_n, y\rangle \to \langle x,y\rangle$ for all $y$")
> is exactly convergence against every functional. (iii) Every conceivable
> *linear summary of a function* — a weighted average $\int fg$, a finite contrast,
> a linear regression coefficient — is, by Riesz, an inner product with some
> **representing function** $y$. The data speak to a linear method only through
> $\langle f, y\rangle$; identifying the representer $y$ is identifying *what the
> method actually measures.*

> **Exercise 6.** Find the representing function $y \in L^2[0,1]$ for each
> functional: (a) $\varphi(f) = \int_0^1 t\,f(t)\,dt$; (b) $\varphi(f) =
> \int_0^{1/2} f$.

---

## 5. Adjoint operators

### Theorem 5.1 (existence and properties of the adjoint)
Let $H, K$ be Hilbert spaces and $T \in B(H,K)$. There is a unique $T^* \in B(K,H)$,
the **adjoint**, with
$$
\langle Tx, y\rangle_K = \langle x, T^* y\rangle_H \qquad \text{for all } x \in H,\ y \in K.
$$
Moreover $\|T^*\| = \|T\|$, $T^{**} = T$, $(ST)^* = T^*S^*$, $(\alpha T)^* =
\overline\alpha\,T^*$, and $\|T^*T\| = \|T\|^2$.

*Proof.*
*Construction.* Fix $y \in K$. The map $x \mapsto \langle Tx, y\rangle_K$ is a
continuous linear functional on $H$: linearity is clear, and
$|\langle Tx,y\rangle_K| \le \|Tx\|_K\,\|y\|_K \le \|T\|\,\|x\|_H\,\|y\|_K$ by
Cauchy–Schwarz in $K$ and the definition of $\|T\|$. So Riesz (Theorem 4.1)
supplies a unique $w \in H$ with $\langle Tx, y\rangle_K = \langle x, w\rangle_H$
for all $x$. Define $T^*y := w$. Uniqueness of $w$ makes $T^*$ well defined as a
map $K \to H$, and by construction $\langle Tx, y\rangle_K = \langle x,
T^*y\rangle_H$.

*Uniqueness of $T^*$.* If $S$ also satisfies $\langle Tx, y\rangle_K = \langle x,
Sy\rangle_H$ for all $x,y$, then $\langle x, (T^*-S)y\rangle_H = 0$ for all $x$.
Taking $x = (T^*-S)y$ gives $(T^*-S)y = 0$; thus $S = T^*$.

*Linearity.* For $y,y' \in K$ and $\lambda \in \mathbb{F}$, and every $x \in H$,
$$
\langle x,\, T^*(\lambda y + y')\rangle_H
= \langle Tx,\, \lambda y + y'\rangle_K
= \overline\lambda\langle Tx, y\rangle_K + \langle Tx, y'\rangle_K
= \langle x,\, \lambda T^*y + T^*y'\rangle_H
$$
(conjugate-linearity of the second slot; Exercise 1 of Ch. 3). Thus
$\langle x,\, T^*(\lambda y + y')\rangle_H = \langle x,\, \lambda T^*y + T^*y'\rangle_H$
for all $x$: the two vectors $T^*(\lambda y + y')$ and $\lambda T^*y + T^*y'$
represent the **same** continuous linear functional on $H$. By uniqueness of the
Riesz representer (Theorem 4.1), they are equal:
$T^*(\lambda y + y') = \lambda T^*y + T^*y'$.

*Boundedness and $\|T^*\| = \|T\|$.* Apply the defining identity with
$x = T^*y$:
$$
\|T^*y\|_H^2 = \langle T^*y, T^*y\rangle_H = \langle T(T^*y), y\rangle_K .
$$
Cauchy–Schwarz in $K$, then the operator-norm bound on $T$, give
$$
\bigl|\langle T(T^*y), y\rangle_K\bigr|
\le \|T(T^*y)\|_K\,\|y\|_K
\le \|T\|\,\|T^*y\|_H\,\|y\|_K .
$$
The left side of the previous display is real and nonnegative, so
$\|T^*y\|_H^2 \le \|T\|\,\|T^*y\|_H\,\|y\|_K$. If $T^*y = 0$ the claim
$\|T^*y\|_H \le \|T\|\,\|y\|_K$ is immediate; otherwise divide by $\|T^*y\|_H$ to
get the same. Hence $\|T^*\| \le \|T\|$.

Next we show $T^{**}=T$, which upgrades the inequality to equality of norms.
Starting from $\langle x, T^*y\rangle_H = \langle Tx, y\rangle_K$ and using
conjugate-symmetry of the inner product,
$$
\langle T^*y, x\rangle_H = \overline{\langle x, T^*y\rangle_H}
= \overline{\langle Tx, y\rangle_K} = \langle y, Tx\rangle_K .
$$
The identity $\langle T^*y, x\rangle_H = \langle y, Tx\rangle_K$ is exactly the
defining relation for the adjoint of $T^*$, with roles of $H$ and $K$ swapped —
so $T^{**}=T$. The inequality already proved, applied to $T^*$ instead of $T$,
gives $\|T^{**}\| \le \|T^*\|$, i.e. $\|T\| \le \|T^*\|$. Combined with
$\|T^*\| \le \|T\|$ we get $\|T^*\| = \|T\|$.

*Algebraic rules.* Let $S \in B(K,L)$ for a third Hilbert space $L$, and fix
$y \in L$. Then for every $x \in H$,
$$
\langle STx, y\rangle_L = \langle Tx, S^*y\rangle_K = \langle x, T^*S^*y\rangle_H ,
$$
so $T^*S^*y$ satisfies the defining identity for $(ST)^*y$. By uniqueness of the
adjoint, $(ST)^* = T^*S^*$. Likewise,
$$
\langle \alpha Tx, y\rangle_K = \alpha\langle Tx, y\rangle_K = \alpha\langle x,
T^*y\rangle_H = \langle x, \overline\alpha\,T^*y\rangle_H ,
$$
so $(\alpha T)^*y = \overline\alpha\,T^*y$, i.e. $(\alpha T)^* =
\overline\alpha\,T^*$.

*C\*-identity.* Submultiplicativity gives $\|T^*T\| \le \|T^*\|\|T\| =
\|T\|^2$. For the reverse, the defining identity with this $T$ and with probe
$Tx$ yields $\|Tx\|_K^2 = \langle Tx, Tx\rangle_K = \langle T^*Tx, x\rangle_H$,
and Cauchy–Schwarz then gives
$$
\|Tx\|_K^2 = \langle T^*Tx, x\rangle_H \le \|T^*Tx\|_H\,\|x\|_H
\le \|T^*T\|\,\|x\|_H^2 .
$$
Taking the supremum over $\|x\|_H \le 1$ produces $\|T\|^2 \le \|T^*T\|$. Thus
$\|T^*T\| = \|T\|^2$.
$\blacksquare$

> **Remark (intuition).** Fix a direction $y\in K$. The number $\langle Tx,y\rangle$
> asks how much the image $Tx$ points along $y$ — a linear measurement on the
> domain. By Riesz that measurement is secretly an inner product against some
> unique vector in $H$; that vector is $T^*y$. So $T$ pushes vectors forward,
> while $T^*$ pulls probes backward: the same pairing can be read in either
> space.

### Definition 5.2 (the operator zoo)
A bounded operator $T \in B(H)$ is:
- **self-adjoint** if $T^* = T$ (so $\langle Tx, y\rangle = \langle x, Ty\rangle$);
- **positive** (semidefinite) if $\langle Tx, x\rangle \ge 0$ for all $x$ (this
  forces $T$ self-adjoint over $\mathbb{C}$);
- **unitary** if $T^*T = TT^* = I$ (it preserves the inner product);
- **normal** if $T^*T = TT^*$.

> **Reading.** Self-adjoint $=$ "symmetric/Hermitian matrix," positive $=$
> "positive-semidefinite matrix" — the infinite-dimensional analogues, verbatim. In
> finite dimensions, with an orthonormal basis, $T \leftrightarrow$ matrix $A$ and
> $T^* \leftrightarrow A^*$ (conjugate transpose); self-adjoint $\leftrightarrow A =
> A^*$. Chapter 7 will prove that self-adjoint operators of the right (compact)
> kind can be **diagonalized** exactly as symmetric matrices are — and that
> diagonalization, applied to a **positive self-adjoint** covariance operator, *is*
> functional PCA.

### Example 5.3 (adjoints of our examples)

> **Proof-essential.** Cited in the proof of **Theorem 3.3** of Chapter 9 (the
> covariance operator is self-adjoint).

- **Integral operator** $T_k$ (Example 1.6): $(T_k)^* = T_{k^*}$ with $k^*(s,t) =
  \overline{k(t,s)}$ (Exercise 8). In particular, a **Hermitian** kernel —
  $k(s,t) = \overline{k(t,s)}$ — forces $T_k$ self-adjoint. *Real symmetric
  kernels* — $k(s,t) = k(t,s)$ — are the main FDA case; covariance kernels are
  symmetric, hence their operators are self-adjoint.
- **Multiplication** $M_\varphi$: $(M_\varphi)^* = M_{\overline\varphi}$, so
  self-adjoint iff $\varphi$ is real.
- **Orthogonal projection** $P_M$: $P_M^* = P_M$ and $P_M^2 = P_M$ (Theorem 4.4 of
  Ch. 3), and it is positive: $\langle P_M x, x\rangle = \langle P_M x, P_M x
  \rangle = \|P_M x\|^2 \ge 0$. $\square$

> **Exercise 7.** Show the right shift $R$ on $\ell^2$ has adjoint the left shift,
> so $R$ is not self-adjoint (nor even normal).
>
> **Exercise 8 (\*necessary).** Prove $(T_k)^* = T_{k^*}$ with $k^*(s,t) =
> \overline{k(t,s)}$, and deduce that a Hermitian kernel forces $T_k$
> self-adjoint.

### Example 5.4 (the Brownian covariance operator — a preview of Part II)
On $L^2[0,1]$ let $T$ be the integral operator with kernel $k(s,t) = \min(s,t)$.
It is self-adjoint (the kernel is real symmetric) and **positive**: using
$\min(s,t) = \int_0^1 \mathbf 1_{[0,s]}(u)\mathbf 1_{[0,t]}(u)\,du$ and Fubini
(Ch. 5, Facts 4.5) to reorder the integrals — applicable because the triple
integral of the absolute value is at most $\|f\|_1^2 \le \|f\|_2^2 < \infty$
(Exercise 6 of Ch. 5 on $[0,1]$); with real scalars, anticipating Part II —
$$
\langle Tf, f\rangle = \iint \min(s,t) f(s)f(t)\,ds\,dt
= \int_0^1\Big(\int_u^1 f(s)\,ds\Big)^2 du \ge 0 .
$$
This $k$ is the **covariance kernel of Brownian motion**, and $T$ is its
covariance operator. In Chapter 10 we will diagonalize exactly this operator; its
eigenfunctions turn out to be $\sqrt2\,\sin\big((n-\tfrac12)\pi t\big)$ with
eigenvalues $\big((n-\tfrac12)\pi\big)^{-2}$ — the Karhunen–Loève expansion of
Brownian motion. Keep it in mind as the worked example toward which Part II builds.
$\square$

> **Exercise 9.** Show every orthogonal projection is positive, and that a positive
> operator satisfies $\langle Tx,x\rangle \in \mathbb{R}$ and $\langle Tx, y\rangle
> = \overline{\langle Ty, x\rangle}$ (a "Cauchy–Schwarz for $T$": $|\langle Tx,y
> \rangle|^2 \le \langle Tx,x\rangle\langle Ty,y\rangle$).

---

## 6. The finite-dimensional picture

It is worth seeing the abstractions reduce to familiar linear algebra. Choose
orthonormal bases of finite-dimensional $H, K$. Then $T \in B(H,K)$ is represented
by a matrix $A = (a_{ij})$ with $a_{ij} = \langle Te_j, f_i\rangle$, and:

- composition $\leftrightarrow$ matrix product; the operator norm (Euclidean) is
  the **largest singular value** $\sigma_{\max}(A)$;
- the adjoint $T^*$ $\leftrightarrow$ the conjugate transpose $A^*$;
- self-adjoint $\leftrightarrow$ Hermitian ($A = A^*$); positive $\leftrightarrow$
  positive-semidefinite; unitary $\leftrightarrow$ $A^*A = I$.

Everything in §1–§5 is the honest infinite-dimensional extension of these
statements; the subtlety is only that infinite matrices need convergence control —
which boundedness, and (next chapter) compactness, provide.

---

## 7. Hilbert–Schmidt operators

One class of operators sits exactly where functional data analysis needs it: large
enough to contain all the integral operators we use, small enough to be
diagonalizable (Chapter 7). Let $H$ be a separable Hilbert space with orthonormal
basis $(e_k)$.

### Definition 7.1 (Hilbert–Schmidt operator)
$T \in B(H)$ is **Hilbert–Schmidt (HS)** if
$$
\|T\|_{\mathrm{HS}}^2 := \sum_{k} \|T e_k\|^2 < \infty .
$$
We call $\|T\|_{\mathrm{HS}}$ the **Hilbert–Schmidt norm** of $T$. It is a
*new* quantity, separate from the operator norm $\|T\|$ of §1 (the latter measures
uniform stretch; the former measures the square-summable total stretch of an
orthonormal basis). The value $\|T\|_{\mathrm{HS}}$ is independent of the
orthonormal basis (Exercise 10), and the two norms are related by
$\|T\| \le \|T\|_{\mathrm{HS}}$: for $x = \sum_k\langle x,e_k\rangle e_k$,
$$
\|Tx\| = \Big\|\sum_k \langle x, e_k\rangle\,Te_k\Big\|
\le \sum_k |\langle x, e_k\rangle|\,\|Te_k\|
\le \Big(\sum_k|\langle x,e_k\rangle|^2\Big)^{1/2}\Big(\sum_k\|Te_k\|^2\Big)^{1/2}
= \|x\|\,\|T\|_{\mathrm{HS}},
$$
where the first equality is Lemma 1.4 (applied to the Fourier expansion of $x$);
the first inequality is the triangle inequality for the norm; the second is
Cauchy–Schwarz in real $\ell^2$ (Theorem 2.1 of Ch. 3) applied to the sequences
$(|\langle x,e_k\rangle|)$ and $(\|Te_k\|)$ — both lie in $\ell^2$, since
$\sum_k|\langle x,e_k\rangle|^2 = \|x\|^2 < \infty$ (Parseval, Theorem 3.2(3) of
Ch. 4) and $\sum_k\|Te_k\|^2 = \|T\|_{\mathrm{HS}}^2 < \infty$ by hypothesis;
and the last equality is again that Parseval identity. Boundedness alone does
*not* make the sum finite: the identity is in $B(H)$ but
$\|I\|_{\mathrm{HS}}^2 = \sum_k 1 = \infty$ whenever $H$ is
infinite-dimensional.

> **Remark.** Restricted to the class of Hilbert–Schmidt operators,
> $\|\cdot\|_{\mathrm{HS}}$ is in fact a norm (and that class is a Hilbert space
> under the associated inner product). We will not need the norm axioms — later
> chapters use only the *value* of $\|T\|_{\mathrm{HS}}$, the comparison
> $\|T\|\le\|T\|_{\mathrm{HS}}$, and the identity $\|T_k\|_{\mathrm{HS}}=\|k\|_{L^2}$
> of Theorem 7.2 — so we omit the verification.

> **Exercise 10.** Show $\|T\|_{\mathrm{HS}}$ is independent of the orthonormal
> basis, and equals $\|T^*\|_{\mathrm{HS}}$. (Hint: expand $\sum_k\|Te_k\|^2$ via
> Parseval — Theorem 3.2(3) of Ch. 4 — against a second basis.)

### Theorem 7.2 (integral operators with $L^2$ kernels are Hilbert–Schmidt)
On $H = L^2[a,b]$, the integral operator $T_k$ with kernel $k \in L^2([a,b]^2)$ is
Hilbert–Schmidt, with
$$
\|T_k\|_{\mathrm{HS}} = \|k\|_{L^2([a,b]^2)} .
$$

The proof rests on a product-basis fact, which we isolate and prove.

### Lemma 7.3 (product basis)
*Let $(e_k)_{k\ge1}$ be an orthonormal basis of
$L^2[a,b]$. Then the functions $E_{ij}(s,t) := e_i(s)\,\overline{e_j(t)}$
($i,j \ge 1$) form a countable orthonormal basis of $L^2([a,b]^2)$.*

*Proof.* *Orthonormality.* By Fubini (Ch. 5, Facts 4.5; the integrand is a
product of $L^2$ factors, integrable by Cauchy–Schwarz in each variable —
$\iint |e_i(s)e_{i'}(s)e_j(t)e_{j'}(t)| =
\bigl(\int|e_i||e_{i'}|\bigr)\bigl(\int|e_j||e_{j'}|\bigr) \le 1$),
$$
\langle E_{ij}, E_{i'j'}\rangle
= \int\! e_i(s)\overline{e_{i'}(s)}\,ds \cdot \int\! \overline{e_j(t)}\,e_{j'}(t)\,dt
= \delta_{ii'}\,\overline{\delta_{jj'}} = \delta_{ii'}\delta_{jj'} .
$$
*Completeness.* We use the totality test (Theorem 3.2(5) of Ch. 4). Suppose
$F \in L^2([a,b]^2)$ satisfies $\langle F, E_{ij}\rangle = 0$ for all $i,j$. For
each $j$ define $\varphi_j(s) := \int_a^b F(s,t)\,e_j(t)\,dt$: by Cauchy–Schwarz,
$|\varphi_j(s)|^2 \le \int|F(s,t)|^2 dt$, whose $s$-integral is $\|F\|^2 <
\infty$ (Tonelli, Facts 4.5 of Ch. 5), so $\varphi_j \in L^2[a,b]$. Then for
every $i$,
$$
0 = \langle F, E_{ij}\rangle
= \int_a^b \Big(\int_a^b F(s,t)\,e_j(t)\,dt\Big)\overline{e_i(s)}\,ds
= \langle \varphi_j, e_i\rangle
$$
(Fubini again), so by totality of $(e_i)$, $\varphi_j = 0$ a.e. — for every $j$.
Off the null union of these exceptional sets (Exercise 1 of Ch. 5), the section
$F(s,\cdot) \in L^2[a,b]$ is orthogonal to every $\overline{e_j}$; since
$(\overline{e_j})$ is again an orthonormal basis (conjugation preserves
orthonormality, and $\langle g, \overline{e_j}\rangle = 0\ \forall j$ iff
$\langle e_j, \overline g\rangle = 0\ \forall j$ iff $\overline g = 0$ iff
$g = 0$), we get $F(s,\cdot) = 0$ in $L^2$, i.e. $\int|F(s,t)|^2\,dt = 0$, for
a.e. $s$. Integrating in $s$ (Tonelli), $\|F\|^2 = 0$, so $F = 0$. $\blacksquare$

*Proof of Theorem 7.2.* Let $(e_k)$ be an orthonormal basis of $L^2[a,b]$
(one exists: Theorems 7.3 of Ch. 5 and 4.3 of Ch. 4). By the Lemma and the
Fourier expansion (Theorem 3.2(2) of Ch. 4), $k = \sum_{i,j} c_{ij} E_{ij}$ with
$c_{ij} = \langle k, E_{ij}\rangle$ and, by Parseval (Theorem 3.2(3) of Ch. 4),
$\sum_{i,j}|c_{ij}|^2 = \|k\|_{L^2}^2$. Direct computation with Fubini (Facts
4.5 of Ch. 5) gives
$$
\langle T_k e_j, e_i\rangle
= \int_a^b\!\Big(\int_a^b k(s,t)\,e_j(t)\,dt\Big)\overline{e_i(s)}\,ds
= \langle k, E_{ij}\rangle = c_{ij} .
$$
For each $j$, Parseval in $L^2[a,b]$ gives $\|T_k e_j\|^2 = \sum_i |\langle T_k
e_j, e_i\rangle|^2 = \sum_i |c_{ij}|^2$; summing over $j$,
$$
\|T_k\|_{\mathrm{HS}}^2 = \sum_j \|T_k e_j\|^2 = \sum_{i,j}|c_{ij}|^2
= \|k\|_{L^2([a,b]^2)}^2 .
$$
$\blacksquare$

> **Reading (why this class is the right home).** Theorem 7.2 puts every integral
> operator with an $L^2$ kernel into the Hilbert–Schmidt class — and the
> covariance operator (Chapter 9) has a square-integrable kernel whenever the
> random function has finite "total variance." So the covariance operator is
> Hilbert–Schmidt. In the next chapter we prove every Hilbert–Schmidt operator is
> **compact**, and every compact self-adjoint operator is **diagonalizable** — at
> which point the covariance operator's eigenfunctions become the principal
> components of functional data.

### Theorem 7.4 (every Hilbert–Schmidt operator is an integral operator)

> **⏭️ Skippable.** The load-bearing fact for FDA is Theorem 7.2 ($L^2$ kernel
> $\Rightarrow$ Hilbert–Schmidt). The converse — every HS operator on $L^2[a,b]$
> is some $T_k$, with uniqueness of the kernel — is structural bookkeeping. It is
> cited only in Exercise 11 below and in the optional Mercer argument of Chapter
> 8; nothing on the FDA spine depends on it.

Every Hilbert–Schmidt operator on $L^2[a,b]$ is $T_k$ for a unique kernel
$k \in L^2([a,b]^2)$. Together with Theorem 7.2, the correspondence
$k \leftrightarrow T_k$ is an isometric bijection between $L^2([a,b]^2)$ and the
Hilbert–Schmidt operators on $L^2[a,b]$.

*Proof.* Let $(e_k)$ be an orthonormal basis of $L^2[a,b]$ (as in Theorem 7.2),
and put $c_{ij} := \langle Te_j, e_i\rangle$. By Parseval, $\sum_{i,j}|c_{ij}|^2
= \sum_j\|Te_j\|^2 = \|T\|_{\mathrm{HS}}^2 < \infty$, so by Riesz–Fischer
(Theorem 2.3 of Ch. 4, applied in $L^2([a,b]^2)$ with the product basis of the
Lemma above) the series $k := \sum_{i,j} c_{ij}E_{ij}$ converges in
$L^2([a,b]^2)$. By Theorem 7.2, $\langle T_k e_j, e_i\rangle = c_{ij} =
\langle Te_j, e_i\rangle$ for all $i,j$. Hence $(T - T_k)e_j \perp e_i$ for every
$i$, so $(T - T_k)e_j = 0$ by totality (Theorem 3.2(5) of Ch. 4), for every $j$;
a bounded operator vanishing on the basis vectors vanishes on their span and, by
continuity, on its closure — all of $L^2[a,b]$. Thus $T = T_k$. *Uniqueness of
the kernel:* if $T_k = T_{k'}$ then $\langle k - k', E_{ij}\rangle =
\langle (T_k - T_{k'})e_j, e_i\rangle = 0$ for all $i,j$, so $k = k'$ by the Lemma
and totality. $\blacksquare$

> **Exercise 11.** Using Exercise 8 and the uniqueness of kernels in Theorem 7.4,
> show the converse: if $T_k$ is self-adjoint, then $k(s,t) = \overline{k(t,s)}$
> for a.e.\ $(s,t)$. Conclude that $T_k$ is self-adjoint **iff** the kernel is
> Hermitian a.e.

---

## 8. What we built, and the bridge to Chapter 7

We developed the theory of linear maps between function spaces:

- **boundedness $=$ continuity** (Theorem 1.3), the fact that bounded operators
  **pass through convergent series** (Lemma 1.4), the operator norm, and the
  cautionary unbounded derivative (Example 1.8) that forces regularization;
- $B(X,Y)$ as a **Banach space** (Theorem 2.1), so the dual $X^*$ is always Banach,
  with the Neumann series for invertibility (Prop. 2.4);
- the **Riesz representation theorem** (Theorem 4.1, Corollary 4.2): a Hilbert space is its own
  dual, every functional is $\langle\cdot, y\rangle$;
- **adjoints** $T^*$ for every bounded $T$ (Theorem 5.1), and the **self-adjoint,
  positive, unitary** operators — symmetric/positive-definite matrices grown up;
- the **Hilbert–Schmidt** operators (§7): every integral operator with an $L^2$
  kernel is HS (Theorem 7.2) — the home of the covariance operator — and
  conversely every HS operator on $L^2$ is such an integral operator (Theorem
  7.3, skippable).

**What is still missing.** We can now *name* the covariance operator (positive,
self-adjoint, Hilbert–Schmidt) but not yet *diagonalize* it. In finite dimensions
the spectral theorem diagonalizes every symmetric matrix into an orthonormal basis
of eigenvectors with real eigenvalues — the foundation of PCA. The
infinite-dimensional version is delicate: a bounded self-adjoint operator need not
have a single eigenvalue (Example: multiplication by $t$ on $L^2[0,1]$). The
miracle is that **compact** self-adjoint operators behave just like symmetric
matrices: a complete orthonormal basis of eigenfunctions, real eigenvalues
accumulating only at $0$. Chapter 7 proves this **spectral theorem for compact
self-adjoint operators**, shows Hilbert–Schmidt $\Rightarrow$ compact (so it
applies to the covariance operator), and thereby supplies the exact mechanism that
Chapter 10 calls functional principal component analysis.

---

## Appendix A — Solutions to the exercises

**Exercise 1 (finite-dimensional operators).** By Corollary 6.4 of Chapter 2 every
linear map on a finite-dimensional space is bounded. With orthonormal bases
$(e_j)$ of $H$ and $(f_i)$ of $K$, $Te_j = \sum_i a_{ij} f_i$ with $a_{ij} =
\langle Te_j, f_i\rangle$; then for $x = \sum_j x_j e_j$, $Tx = \sum_i(\sum_j
a_{ij}x_j)f_i$, i.e. $T$ acts as the matrix $A = (a_{ij})$ on coordinate vectors.
$\blacksquare$

**Exercise 2 (multiplication operator).** $\|M_\varphi f\|^2 = \int|\varphi f|^2
\le \|\varphi\|_\infty^2\int|f|^2$, so $\|M_\varphi\| \le \|\varphi\|_\infty$. For
the reverse, on any set $E = \{|\varphi| > \|\varphi\|_\infty - \varepsilon\}$ of
positive measure (must be positive by Definition 5.1 of chapter 5), $f = \mathbf 1_E/\sqrt{m(E)}$ has $\|f\| = 1$ and $\|M_\varphi
f\|^2 = \tfrac{1}{m(E)}\int_E |\varphi|^2 \ge (\|\varphi\|_\infty - \varepsilon)^2$;
let $\varepsilon \to 0$. So $\|M_\varphi\| = \|\varphi\|_\infty$. (And $M_\varphi$
is bounded iff $\varphi \in L^\infty$.) $\blacksquare$

**Exercise 3 (differentiation unbounded).** With $f_n(t) = \sin(n\pi t)$,
$\|f_n\|^2 = \tfrac12$ and $\|f_n'\|^2 = (n\pi)^2/2$, so the ratio $\|f_n'\|/\|f_n\|
= n\pi \to \infty$. No constant $C$ bounds $\|Df\|\le C\|f\|$ on the $C^1$ functions,
so $D$ is unbounded. $\blacksquare$

**Exercise 4.** *(Operator norm is a norm.)* Nonnegativity and $\|T\| = 0
\Rightarrow Tx = 0\ \forall x \Rightarrow T = 0$ are clear. Homogeneity:
$\|\alpha T\| = \sup_{\|x\|\le1}\|\alpha Tx\| = |\alpha|\sup\|Tx\| = |\alpha|\|T\|$.
Triangle: $\|(S+T)x\| \le \|Sx\| + \|Tx\| \le (\|S\|+\|T\|)\|x\|$, so $\|S+T\| \le
\|S\| + \|T\|$. Submultiplicativity was shown in the text. $\blacksquare$

**Exercise 5 (evaluation on $C[0,1]$).** For $f\in C[0,1]$,
$|\operatorname{ev}_{t_0}(f)| = |f(t_0)| \le \|f\|_\infty$, so
$\|\operatorname{ev}_{t_0}\| \le 1$. The constant $f\equiv 1$ has
$\|f\|_\infty = 1$ and $\operatorname{ev}_{t_0}(f) = 1$, so
$\|\operatorname{ev}_{t_0}\| \ge 1$. Thus $\|\operatorname{ev}_{t_0}\| = 1$.
This does not contradict Proposition 3.1 / Theorem 4.1 because
$(C[0,1],\|\cdot\|_\infty)$ is **not** a Hilbert space (the parallelogram law
fails for $\|\cdot\|_\infty$ — Chapter 2, Exercise 10), so those results do not
apply. (On the Hilbert space $L^2[0,1]$, evaluation is not even a bounded
functional; Example 3.2.) $\blacksquare$

**Exercise 6 (representers).** (a) $\varphi(f) = \int_0^1 t f(t)\,dt = \langle f,
y\rangle$ with $y(t) = t$ (real, so no conjugate). (b) $\varphi(f) = \int_0^{1/2} f
= \int_0^1 f\cdot \mathbf 1_{[0,1/2]} = \langle f, \mathbf 1_{[0,1/2]}\rangle$, so
$y = \mathbf 1_{[0,1/2]}$. Both representers lie in $L^2[0,1]$, as Riesz
guarantees. $\blacksquare$

**Exercise 7 (adjoint of the shift).** On $\ell^2$ the right shift $R(x_1,x_2,\dots)
= (0,x_1,x_2,\dots)$ has adjoint the left shift $L(x_1,x_2,\dots) = (x_2,x_3,\dots)$:
$\langle Rx, y\rangle = \sum_{k\ge2} x_{k-1}\overline{y_k} = \sum_{j\ge1} x_j
\overline{y_{j+1}} = \langle x, Ly\rangle$. Since $R \ne L$, $R$ is not
self-adjoint (it is not even normal: $LR = I \ne RL$). $\blacksquare$

**Exercise 8 (adjoint kernel).** For $T_k$, $\langle T_k f, g\rangle = \iint k(s,t)
f(t)\overline{g(s)}\,dt\,ds = \int f(t)\overline{\big(\int \overline{k(s,t)} g(s)
\,ds\big)}\,dt = \langle f, T_{k^*}g\rangle$ with $k^*(t,s) = \overline{k(s,t)}$,
i.e. $(T_k)^* = T_{k^*}$, $k^*(s,t) = \overline{k(t,s)}$. If the kernel is
Hermitian, $k = k^*$, so $T_k = T_{k^*} = (T_k)^*$ and $T_k$ is self-adjoint.
$\blacksquare$

**Exercise 9 (positivity facts).** $\langle P_M x, x\rangle = \langle P_M x, P_M x
\rangle = \|P_M x\|^2 \ge 0$, so projections are positive. For positive $T$:
$\langle Tx,x\rangle \ge 0$ is real by definition; over $\mathbb{C}$, polarization
shows $\langle Tx,y\rangle = \overline{\langle Ty,x\rangle}$, i.e. $T$ is
self-adjoint. The form $(x,y) \mapsto \langle Tx,y\rangle$ is then a positive
semidefinite Hermitian form, so the Cauchy–Schwarz argument of Chapter 3 (Theorem
2.1) applies verbatim, giving $|\langle Tx,y\rangle|^2 \le \langle Tx,x\rangle
\langle Ty,y\rangle$. $\blacksquare$

**Exercise 10 (HS norm is basis-independent).** Let $(e_k)$ and $(f_j)$ be two
orthonormal bases of $H$, and assume for the moment that $\sum_k\|Te_k\|^2 <
\infty$ (otherwise both sides of what we claim are infinite, and there is nothing
to prove for that choice of basis).

*Step 1 (expand against the second basis).* For each fixed $k$, Parseval
(Theorem 3.2(3) of Ch. 4) applied to the vector $Te_k$ in the basis $(f_j)$
gives
$$
\|Te_k\|^2 = \sum_j |\langle Te_k, f_j\rangle|^2 .
$$
Summing over $k$,
$$
\sum_k\|Te_k\|^2 = \sum_k\sum_j |\langle Te_k, f_j\rangle|^2 .
$$
(The double sum of nonnegative terms may be rearranged freely — Tonelli for
counting measure.)

*Step 2 (pass to the adjoint).* By definition of the adjoint (Theorem 5.1),
$\langle Te_k, f_j\rangle = \langle e_k, T^*f_j\rangle$, so
$$
\sum_k\sum_j |\langle Te_k, f_j\rangle|^2
= \sum_j\sum_k |\langle e_k, T^*f_j\rangle|^2 .
$$
For each fixed $j$, Parseval applied to $T^*f_j$ in the basis $(e_k)$ gives
$\sum_k |\langle e_k, T^*f_j\rangle|^2 = \|T^*f_j\|^2$. Summing over $j$,
$$
\sum_k\|Te_k\|^2 = \sum_j\|T^*f_j\|^2 .
$$

*Step 3 (same-basis comparison, then independence).* Specialize Step 2 to the
case $(f_j) = (e_k)$:
$$
\sum_k\|Te_k\|^2 = \sum_k\|T^*e_k\|^2 .
$$
So on every fixed orthonormal basis, the HS sum for $T$ equals that for $T^*$.

To compare two different bases, apply that same-basis identity to the operator
$T^*$ on the basis $(f_j)$: $\sum_j\|T^*f_j\|^2 = \sum_j\|T^{**}f_j\|^2$. By
Theorem 5.1 we have $T^{**} = T$, so $\sum_j\|T^*f_j\|^2 = \sum_j\|Tf_j\|^2$.
Feeding this into Step 2,
$$
\sum_k\|Te_k\|^2 = \sum_j\|T^*f_j\|^2 = \sum_j\|Tf_j\|^2 .
$$
Thus the HS sum for $T$ is the same in every orthonormal basis: $\|T\|_{\mathrm{HS}}$
is well-defined. Combined with the same-basis comparison above,
$\|T\|_{\mathrm{HS}} = \|T^*\|_{\mathrm{HS}}$. $\blacksquare$

**Exercise 11 (self-adjoint $\Rightarrow$ Hermitian kernel).** By Exercise 8,
$(T_k)^* = T_{k^*}$. Self-adjointness means $T_k = (T_k)^*$, hence $T_k =
T_{k^*}$. Theorem 7.4 supplies uniqueness of the $L^2$ kernel, so $k = k^*$ in
$L^2([a,b]^2)$, i.e. $k(s,t) = \overline{k(t,s)}$ for a.e.\ $(s,t)$. Combined
with the forward direction of Exercise 8, $T_k$ is self-adjoint iff the kernel is
Hermitian a.e. $\blacksquare$

---

← [Chapter 5: The Lebesgue spaces $L^p$](05_lebesgue_lp.md) · [README](README.md) · → [Chapter 7: Compact operators & the spectral theorem](07_compact_spectral.md)
