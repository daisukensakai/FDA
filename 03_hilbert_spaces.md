# Chapter 3 — Inner Product and Hilbert Spaces

*A norm measures length; it cannot measure angle. Yet every central operation of
statistics — projecting data onto a model, removing the mean, decorrelating
coordinates, extracting principal components — is the geometry of
**perpendicularity**. This chapter takes the inner product as the primitive
object, recovers angle and orthogonality, and proves the one theorem that gives
functional data analysis its spine: in a complete inner product space, every
closed convex set has a unique nearest point. Completeness and convexity together
buy back exactly what Riesz's theorem took away in Chapter 2 — and projection
returns.*

**Prerequisites.** [Chapter 1](01_metric_spaces.md) (completeness, closed sets,
continuity, and the complex-scalar facts of §8 there — conjugate and modulus
arithmetic), [Chapter 2](02_normed_banach.md) (norms, the parallelogram law,
Banach spaces, the loss of compactness in infinite dimensions).

> **The spine of the chapter.** **Cauchy–Schwarz** (Theorem 2.1) turns the inner
> product into a norm and gives us angles. The **parallelogram law** (Theorem 2.5)
> is the algebraic fingerprint of an inner product — and it is the engine of the
> **projection theorem** (Theorem 4.1), which is the whole point: it makes a
> distance-minimizing sequence *Cauchy*, so completeness can deliver the minimizer
> that compactness no longer can. From projection flows the orthogonal
> decomposition $H = M \oplus M^\perp$ (Theorem 5.3) and, in the next chapters,
> Fourier expansion, the Riesz representation theorem, and functional PCA.

---

## 0. Orientation

In $\mathbb{R}^n$ the dot product $x \cdot y = \sum_i x_i y_i$ does three jobs at
once: it gives length ($\|x\|^2 = x\cdot x$), it gives angle ($x\cdot y = \|x\|
\|y\|\cos\theta$), and through "$x \cdot y = 0$ means perpendicular" it gives the
projections behind least squares and PCA. We abstract exactly this structure to
function spaces. The single new theorem we must earn — because infinite dimensions
withhold it — is the existence of a *closest point*. In $\mathbb{R}^n$ it came free
from compactness (a minimizing sequence has a convergent subsequence). Chapter 2
showed that route is closed in infinite dimensions. The inner product reopens it
by a different door: the parallelogram law forces minimizing sequences to be
Cauchy, and completeness finishes the job. That is the chapter in one breath.

Throughout, $\mathbb{F}$ is $\mathbb{R}$ or $\mathbb{C}$, and $\overline{\lambda}$
is the complex conjugate, whose arithmetic is Prop. 8.1 of Ch. 1 (in the real
case, $\overline{\lambda}=\lambda$ and every conjugate below may be ignored).

---

## 1. Inner products

### Definition 1.1 (inner product, inner product space)
An **inner product** on a vector space $X$ over $\mathbb{F}$ is a map
$\langle\cdot,\cdot\rangle : X \times X \to \mathbb{F}$ such that for all $x,y,z
\in X$ and $\lambda \in \mathbb{F}$:

- **(I1) Conjugate symmetry:** $\langle x, y\rangle = \overline{\langle y, x\rangle}$;
- **(I2) Linearity in the first slot:** $\langle \lambda x + z,\, y\rangle =
  \lambda\langle x,y\rangle + \langle z,y\rangle$;
- **(I3) Positive definiteness:** $\langle x,x\rangle \ge 0$, with equality iff
  $x = 0$.

The pair $(X, \langle\cdot,\cdot\rangle)$ is an **inner product space** (or
*pre-Hilbert space*). By (I1) the quantity $\langle x,x\rangle$ is real, so (I3)
makes sense. From (I1)–(I2) the second slot is **conjugate-linear**:
$\langle x,\, \lambda y + z\rangle = \overline{\lambda}\langle x,y\rangle + \langle x,z\rangle$
(Exercise 1).

### Definition 1.2 (the induced norm)
On an inner product space set $\|x\| := \sqrt{\langle x,x\rangle}$, well defined by
(I3). We prove in §2 that this is a norm; until then it is just a notation.

> **Reading.** $\langle x,y\rangle$ measures *how much $x$ and $y$ point the same
> way*. The real part is a signed overlap; its sign distinguishes "aligned" from
> "opposed," and its vanishing will mean "unrelated" — the geometric content of
> *uncorrelated* in statistics. Everything in this chapter is the working-out of
> that one intuition.

### Example 1.3 (the running cast of inner product spaces)
1. **$\mathbb{F}^n$:** $\langle x,y\rangle = \sum_{i=1}^n x_i \overline{y_i}$,
   the (Hermitian) dot product; $\|x\| = \|x\|_2$ of Chapter 2. Our
   finite-dimensional anchor.
2. **$\ell^2$:** $\langle x,y\rangle = \sum_{k=1}^\infty x_k \overline{y_k}$. The
   series converges absolutely by Cauchy–Schwarz/Hölder ($\sum|x_k\overline{y_k}|
   \le \|x\|_2\|y\|_2$), so the inner product is well defined (Exercise 2), and it
   satisfies the inner-product axioms (Exercise 3). Its norm is the $\ell^2$ norm;
   $\ell^2$ is complete (Theorem 5.2 of Ch. 2).
3. **$C[a,b]$ with the $L^2$ inner product:**
   $$
   \langle f,g\rangle = \int_a^b f(t)\,\overline{g(t)}\,dt , \qquad
   \|f\| = \Big(\int_a^b |f|^2\Big)^{1/2} = \|f\|_2 .
   $$
   Positive definiteness uses continuity exactly as in Example 1.9 of Chapter 1.
   This space is an inner product space but, by Theorem 5.3 of Chapter 2, **not
   complete** — a pre-Hilbert space with holes.
4. **$L^2[a,b]$:** the completion of (3) — our central protagonist — formally
   constructed in Chapter 5 (Definition 5.2 of Ch. 5), where it is proved complete
   (Riesz–Fischer, Theorem 6.1 of Ch. 5) and identified as the completion of
   $C[a,b]$ (Corollary 7.2 of Ch. 5). A *complete* inner product space; the exact
   properties we assume of it before Chapter 5 are itemized in Assumption 3.3.
5. **Weighted versions:** $\langle f,g\rangle_w = \int_a^b f\overline{g}\,w$, for a
   fixed continuous weight $w > 0$, is another inner product (Exercise 4),
   encoding "some regions of the domain matter more." $\square$

> **Exercise 1 (\*necessary).** Prove the second slot is conjugate-linear, as claimed in
> Definition 1.1:
> $$
> \langle x,\, \lambda y + z\rangle = \overline{\lambda}\langle x,y\rangle + \langle x,z\rangle .
> $$
>
> **Exercise 2 (\*necessary).** Show the $\ell^2$ inner product $\sum_k x_k\overline{y_k}$
> converges absolutely for $x,y \in \ell^2$, so that it is well defined.
>
> **Exercise 3 (\*necessary).** Show the $\ell^2$ inner product of Example 1.3(2) obeys
> conjugate symmetry (I1) and linearity in the first slot (I2).
>
> **Exercise 4 (\*necessary).** Verify that $\langle f,g\rangle_w = \int_a^b f\overline g\,w$ is
> an inner product on $C[a,b]$ when $w$ is continuous and strictly positive.

---

## 2. Cauchy–Schwarz and the geometry it unlocks

### Theorem 2.1 (Cauchy–Schwarz inequality)
For all $x, y$ in an inner product space,
$$
|\langle x, y\rangle| \le \|x\|\,\|y\|,
$$
with equality **iff** $x, y$ are linearly dependent.

*Proof.* If $y = 0$, both sides are $0$. Otherwise put $\lambda =
\langle x,y\rangle / \|y\|^2$. By (I3),
$$
0 \le \langle x - \lambda y,\, x - \lambda y\rangle
= \|x\|^2 - \overline{\lambda}\langle x,y\rangle - \lambda\overline{\langle x,y\rangle}
+ |\lambda|^2 \|y\|^2 .
$$
Each of the middle terms equals $|\langle x,y\rangle|^2/\|y\|^2$, and the last
equals the same; collecting,
$$
0 \le \|x\|^2 - \frac{|\langle x,y\rangle|^2}{\|y\|^2}.
$$
Rearranging gives $|\langle x,y\rangle|^2 \le \|x\|^2\|y\|^2$. Equality forces
$\langle x-\lambda y, x-\lambda y\rangle = 0$, hence $x = \lambda y$ by (I3): $x$
and $y$ are dependent (and conversely dependence gives equality directly).
$\blacksquare$

### Corollary 2.2 (the induced norm is a norm)
$\|x\| = \sqrt{\langle x,x\rangle}$ is a norm; hence every inner product space is a
normed space, and (Chapter 2) a metric space.

*Proof.* (N1)–(N3) are immediate from (I2)–(I3). For (N4),
$$
\|x+y\|^2 = \|x\|^2 + 2\,\mathrm{Re}\langle x,y\rangle + \|y\|^2
\le \|x\|^2 + 2|\langle x,y\rangle| + \|y\|^2
\le \|x\|^2 + 2\|x\|\|y\| + \|y\|^2 = (\|x\|+\|y\|)^2,
$$
using $\mathrm{Re}\,\lambda \le |\lambda|$ (Prop. 8.1 of Ch. 1) in the first step and
Cauchy–Schwarz in the last; take square roots. $\blacksquare$

The inner product now delivers the full vocabulary of Euclidean geometry.

### Definition 2.3 (angle, orthogonality, orthonormal sets)
For nonzero $x,y$ in a *real* inner product space, Cauchy–Schwarz (Theorem 2.1)
gives $|\langle x,y\rangle| \le \|x\|\,\|y\|$, so $\langle x,y\rangle/(\|x\|\|y\|)
\in [-1,1]$. The **angle** between them is
$$
\theta := \arccos\!\left(\frac{\langle x,y\rangle}{\|x\|\,\|y\|}\right) \in [0,\pi],
$$
where $\arccos : [-1,1] \to [0,\pi]$ is the inverse of $\cos|_{[0,\pi]}$ — a
standard fact from a real-analysis course, in which the trigonometric functions and
their inverses are constructed analytically. In any inner product space, $x$ and
$y$ are **orthogonal**, written $x \perp y$, if $\langle x,y\rangle = 0$ (for real
spaces, exactly $\theta = \pi/2$). More generally, $x$ is **orthogonal to a subset**
$S \subseteq H$, written $x \perp S$, if $x \perp s$ for every $s \in S$. A family
$\{e_i\}$ is **orthogonal** if its
members are pairwise orthogonal, and **orthonormal** if additionally $\|e_i\| = 1$
for all $i$ (so $\langle e_i, e_j\rangle = \delta_{ij}$).

### Proposition 2.4 (Pythagoras)
If $x \perp y$ then $\|x + y\|^2 = \|x\|^2 + \|y\|^2$. More generally, if
$x_1,\dots,x_n$ are pairwise orthogonal, $\big\|\sum_{i} x_i\big\|^2 = \sum_i
\|x_i\|^2$.

*Proof.* Expand $\|x+y\|^2 = \|x\|^2 + 2\,\mathrm{Re}\langle x,y\rangle + \|y\|^2$;
orthogonality kills the middle term. The general case expands $\langle \sum_i x_i,
\sum_j x_j\rangle = \sum_{i,j}\langle x_i,x_j\rangle$ and drops the off-diagonal
terms. $\blacksquare$

### Theorem 2.5 (parallelogram law and polarization)
In any inner product space, for all $x,y$:
$$
\|x+y\|^2 + \|x-y\|^2 = 2\|x\|^2 + 2\|y\|^2 \tag{parallelogram}
$$
and the inner product is recovered from the norm by **polarization**:
$$
\langle x,y\rangle = \tfrac14\big(\|x+y\|^2 - \|x-y\|^2\big) \quad(\mathbb{F}=\mathbb{R}),
\qquad
\langle x,y\rangle = \tfrac14\sum_{k=0}^{3} i^{k}\,\|x + i^{k} y\|^2 \quad(\mathbb{F}=\mathbb{C}).
$$

*Proof.* Add the expansions of $\|x\pm y\|^2 = \|x\|^2 \pm 2\,\mathrm{Re}\langle
x,y\rangle + \|y\|^2$ to get the parallelogram law; subtract them to get
$\mathrm{Re}\langle x,y\rangle = \tfrac14(\|x+y\|^2 - \|x-y\|^2)$, which is the
real polarization identity. The complex formula follows by applying the real one
to real and imaginary parts (Exercise 5). $\blacksquare$

> **Reading (the converse, completing Chapter 2 §8).** Chapter 2 showed the
> parallelogram law is *necessary* for a norm to come from an inner product.
> Polarization shows how to *recover* the inner product when it holds, and the
> **Jordan–von Neumann theorem** states the converse in full: a norm satisfies the
> parallelogram law **iff** it comes from an inner product (the polarization
> formula then *is* that inner product; the only real work is checking additivity
> $\langle x+x', y\rangle = \langle x,y\rangle + \langle x',y\rangle$, a continuity
> argument). Thus "inner-product norm" $=$ "parallelogram norm" exactly. Combined
> with Proposition 8.2 of Chapter 2, the upshot is decisive: among all $L^p$ and
> $\ell^p$ spaces, **only $p=2$ is a Hilbert space.** This is why $L^2$ and
> $\ell^2$ are the protagonists of functional data analysis.

### Proposition 2.6 (joint continuity of the inner product)
If $x_n \to x$ and $y_n \to y$ (in norm), then $\langle x_n, y_n\rangle \to
\langle x,y\rangle$.

*Proof.* Add and subtract, then use Cauchy–Schwarz and boundedness of convergent
sequences ($\|y_n\| \le \|y\| + \|y_n - y\|$, the reverse triangle inequality of
Ch. 2, Proposition 1.2):
$$
|\langle x_n,y_n\rangle - \langle x,y\rangle|
\le |\langle x_n - x, y_n\rangle| + |\langle x, y_n - y\rangle|
\le \|x_n - x\|\,\|y_n\| + \|x\|\,\|y_n - y\| \to 0. \qquad\blacksquare
$$

> **Reading (why continuity matters).** Proposition 2.6 lets us pass limits through
> inner products — for instance, $\langle \sum_k x_k, y\rangle = \sum_k \langle
> x_k, y\rangle$ for convergent series. Every interchange of "sum" and "inner
> product" in the Fourier theory of Chapter 4 is licensed by this one fact.

> **Exercise 5 (\*necessary).** Derive the complex polarization identity from the real one by
> replacing $y$ with $iy$ and tracking real and imaginary parts.
>
> **Exercise 6.** Show that pairwise orthogonal *nonzero* vectors are linearly
> independent. (Hint: pair a vanishing combination with each $e_j$.)

---

## 3. Hilbert spaces

### Definition 3.1 (Hilbert space)
A **Hilbert space** is a complete inner product space — an inner product space
that is a Banach space under its induced norm.

### Example 3.2 (the protagonists)
- $\mathbb{F}^n$ (dot product), $\ell^2$ (Theorem 5.2 of Ch. 2): Hilbert.
- $L^2[a,b]$: Hilbert — the completion of $C[a,b]$ under $\|\cdot\|_2$, our
  canonical infinite-dimensional Hilbert space. We take it on credit here; the
  construction is Chapter 5's, and the exact properties we assume until then are
  collected as the working interface of Assumption 3.3.
- $C[a,b]$ with $\langle f,g\rangle = \int f\overline g$: an inner product space
  that is **not** complete (Theorem 5.3 of Ch. 2) — *pre-Hilbert*. The
  distinction is not pedantic: the projection theorem below **requires**
  completeness, and indeed can fail on $C[a,b]$ (Exercise 7). $\square$

### Assumption 3.3 (a working interface for $L^2[a,b]$, discharged in Chapter 5)
Fix real numbers $a < b$ and a scalar field $\mathbb{F} \in \{\mathbb{R}, \mathbb{C}\}$.
Chapter 5 constructs $L^2[a,b]$ and proves properties (L1)–(L4); until then we assume
$L^2[a,b]$ exists and satisfies them, and we use the integral symbol $\int_a^b(\cdot)\,dt$
— a map to $\mathbb{F}$ — only as fixed by (L3)–(L4).

- **(L1) It is a Hilbert space.** $L^2[a,b]$ is a Hilbert space (Definition 3.1) over
  $\mathbb{F}$: a complete inner product space, with inner product written $\langle f,
  g\rangle$ and induced norm $\|f\|_2 = \langle f,f\rangle^{1/2}$. *(Chapter 5:
  completeness is Riesz–Fischer, Theorem 6.1.)*
- **(L2) Continuous functions embed densely.** There is a linear, norm-preserving
  (hence injective) map $C[a,b] \hookrightarrow L^2[a,b]$ with dense image, through
  which we regard $C[a,b]$ as a subspace of $L^2[a,b]$; the inverse on this image sends
  an element back to the continuous function it represents — its **pullback**. In
  particular every constant function and every polynomial lies in $L^2[a,b]$. *(Chapter
  5: Corollary 7.2.)*
- **(L3) The inner product is the integral.** For $f, g \in C[a,b]$,
  $$
  \langle f, g\rangle = \int_a^b f(t)\,\overline{g(t)}\,dt ,
  $$
  the ordinary integral of the continuous function $f\overline g$. For general $f, g
  \in L^2[a,b]$ we **define** $\int_a^b f\,\overline{g}\,dt := \langle f, g\rangle$; by
  (L2) and continuity of the inner product (Proposition 2.6) this is the unique
  continuous extension of the previous line from $C[a,b]$ to all of $L^2[a,b]$.
- **(L4) Integral calculus.** The map $\int_a^b(\cdot)\,dt$ is $\mathbb{F}$-linear and
  normalized ($\int_a^b 1\,dt = b - a$). Moreover, **whenever an integrand is Riemann
  integrable, the map returns the ordinary Riemann integral**. Precisely: if $h \in
  L^2[a,b]$ is the image under the embedding (L2) of a Riemann-integrable function
  $[a,b] \to \mathbb{F}$ — every continuous function qualifies, and injectivity of the
  embedding makes the representative unique — then $\int_a^b h\,dt$ equals the usual
  Riemann integral $\int_a^b h(t)\,dt$. With Cauchy–Schwarz (Theorem 2.1),
  $\big|\int_a^b f\,\overline g\,dt\big| = |\langle f, g\rangle| \le \|f\|_2\,\|g\|_2
  < \infty$, so every pairing is finite.

These are the **only** properties of $L^2[a,b]$ and of the integral used anywhere
before Chapter 5, and Chapter 5 (Definition 5.2 onward) establishes every one of them
— so nothing is assumed here that is not later earned. Chapters 1–2 use even less:
there the integral acts only on continuous functions, where by (L3)–(L4) it is the
ordinary Riemann integral. $\square$

> **In practice.** When a statistician says "the data live in $L^2$," the word
> doing the work is the *completeness*: it guarantees that limits of approximations
> — Fourier truncations, smoothing-spline fits, sample means of random functions —
> actually exist as functions in the space. Pre-Hilbert spaces like $C[a,b]$ are
> too small to contain their own limits, which is why the theory is built on $L^2$,
> not on continuous functions alone.

> **Exercise 7 (\*necessary).** Explain why the projection theorem (Theorem 4.1, below) can fail
> on the pre-Hilbert space $(C[0,1], \|\cdot\|_2)$ — i.e. which step of its proof
> needs completeness.

---

## 4. The projection theorem

Here is the theorem that makes everything else possible. Let $X$ be a vector
space over $\mathbb{F}$ (so $\mathbb{R}$ or $\mathbb{C}$). A set $C \subseteq X$ is
**convex** if it contains the segment between any two of its points: $c, c' \in C$
and $t \in [0,1]$ (real) imply $(1-t)c + t c' \in C$. Even when the ambient space
is complex, the convex combinations use real coefficients.

### Theorem 4.1 (nearest point in a closed convex set)
Let $H$ be a Hilbert space and $C \subseteq H$ a nonempty **closed convex** set.
For every $x \in H$ there is a **unique** point $p \in C$ minimizing the distance
to $x$:
$$
\|x - p\| = \min_{c \in C} \|x - c\| =: d .
$$

*Proof.* Let $d = \inf_{c\in C}\|x - c\| \ge 0$ and pick a **minimizing sequence**
$c_n \in C$ with $\|x - c_n\| \to d$. The whole proof is to show $(c_n)$ is Cauchy.
Apply the parallelogram law (Theorem 2.5) to the vectors $x - c_n$ and $x - c_m$:
$$
\|c_m - c_n\|^2 + \|2x - (c_n + c_m)\|^2 = 2\|x - c_n\|^2 + 2\|x - c_m\|^2 .
$$
The middle term is $\big\|2x - (c_n+c_m)\big\|^2 = 4\big\|x - \tfrac{c_n+c_m}{2}
\big\|^2$, and **by convexity** $\tfrac{c_n+c_m}{2} \in C$, so $\big\|x -
\tfrac{c_n+c_m}{2}\big\| \ge d$. Therefore
$$
\|c_m - c_n\|^2 = 2\|x - c_n\|^2 + 2\|x - c_m\|^2 - 4\Big\|x - \tfrac{c_n+c_m}{2}\Big\|^2
\le 2\|x-c_n\|^2 + 2\|x-c_m\|^2 - 4d^2 .
$$
As $m,n \to \infty$ the right side tends to $2d^2 + 2d^2 - 4d^2 = 0$, so $(c_n)$ is
Cauchy. By **completeness** of $H$, $c_n \to p$ for some $p \in H$; by
**closedness** of $C$, $p \in C$; by continuity of the norm (Proposition 4.1 of
Ch. 2), $\|x - p\| = \lim_n
\|x - c_n\| = d$. For **uniqueness**, if $p'$ also attains $d$, the same identity
applied to $x-p$ and $x-p'$ gives $\|p - p'\|^2 \le 2d^2 + 2d^2 - 4\|x -
\tfrac{p+p'}{2}\|^2$; **by convexity** $\tfrac{p+p'}{2} \in C$, so $\big\|x -
\tfrac{p+p'}{2}\big\| \ge d$ and the right side is $\le 0$, hence $p = p'$.
$\blacksquare$

> **Reading (this is the chapter).** Read the proof again with Chapter 2 in mind.
> In $\mathbb{R}^n$ we would have extracted a convergent subsequence of $(c_n)$ by
> compactness — but Riesz's theorem (Theorem 7.3 of Ch. 2) forbids that in
> infinite dimensions. The inner product rescues us: the **parallelogram law**
> converts "the values $\|x-c_n\|$ bottom out at $d$" into "the points $c_n$ bunch
> together," and **completeness** then produces the limit. *Convexity +
> completeness replace compactness.* This is the precise mechanism by which Hilbert
> spaces remain tractable where general Banach spaces do not, and it is why every
> existence theorem in Part II ultimately routes through $L^2$.
>
> **Exercise 8.** Show the hypothesis "closed" is essential: in $\ell^2$, the
> subspace of finitely supported sequences is not closed, and some points have no
> nearest point in it.

### Corollary 4.2 (variational characterization)
With $H, C, x$ as above, $p \in C$ is *the* nearest point **iff**
$$
\mathrm{Re}\,\langle x - p,\; c - p\rangle \le 0 \qquad \text{for all } c \in C .
$$

*Proof.* For $c\in C$ and $t\in[0,1]$, convexity gives $p + t(c-p)\in C$, and
$$
\varphi(t) := \|x - p - t(c-p)\|^2 = \|x-p\|^2 - 2t\,\mathrm{Re}\langle x-p, c-p\rangle + t^2\|c-p\|^2 .
$$
If $p$ is nearest, $\varphi$ is minimized at $t=0$ on $[0,1]$, so $\varphi'(0) =
-2\,\mathrm{Re}\langle x-p,c-p\rangle \ge 0$, giving the inequality. Conversely, if
the inequality holds then for any $c$, $\|x-c\|^2 = \|x-p\|^2 - 2\,\mathrm{Re}
\langle x-p,c-p\rangle + \|c-p\|^2 \ge \|x-p\|^2$, so $p$ is nearest.
$\blacksquare$

> **Reading.** Geometrically: from the optimal $p$, every direction into $C$ makes
> a non-acute angle with the "error" $x-p$ — you cannot decrease the distance by
> moving into $C$. When $C$ is a *subspace*, "every direction into $C$" means *all*
> of $C$, and the inequality sharpens to an equality: the error is exactly
> perpendicular to the model. That is the next theorem, and it is the geometry of
> least squares.

### Theorem 4.3 (orthogonal projection onto a closed subspace)
Let $M$ be a **closed subspace** of a Hilbert space $H$, and let $x \in H$. The
following are equivalent for a vector $m \in H$:

1. **Nearest point:** $m \in M$ and $\|x - m\| = \min_{c \in M}\|x - c\|$;
2. **Orthogonal decomposition:** $x = m + n$ with $m \in M$ and $n \perp M$;
3. **Normal equations:** $m \in M$ and $x - m \perp M$.

Moreover, such an $m$ exists and is unique. We write $P_M x := m$ for this unique
vector and call $P_M$ the **orthogonal projection** onto $M$. Equivalently: every
$x \in H$ has a unique decomposition $x = m + n$ with $m \in M$ and $n \perp M$,
and that $m$ is necessarily the nearest point of $M$ to $x$.

*Proof.* Suppose $M$ is a closed subspace of a Hilbert space $H$ and $x \in H$.
Conditions (2) and (3) say the same thing: with $n := x - m$, "$x = m + n$ where
$m \in M$ and $n \perp M$" reads verbatim as "$m \in M$ and $x - m \perp M$."
Moreover $M$ is a **nonempty closed convex** subset of $H$ — it contains $0$ (a
subspace), it is closed by hypothesis, and for $c, c' \in M$ and $t \in [0,1]$ the
combination $(1-t)c + tc'$ again lies in $M$ — so Theorem 4.1 and Corollary 4.2
apply with $C = M$. It remains to prove **(1) $\Leftrightarrow$ (3)** and then to
exhibit the unique such $m$.

*(1) $\Rightarrow$ (3).* Suppose $m$ satisfies (1) and set $n := x - m$. By
Corollary 4.2, $\mathrm{Re}\langle n,\, c - m\rangle \le 0$ for all $c \in M$.
Suppose $u \in M$. Since $M$ is a subspace, $m + u$ and $m - u$ lie in $M$; the
choice $c = m + u$ gives $\mathrm{Re}\langle n, u\rangle \le 0$, and $c = m - u$
gives $\mathrm{Re}\langle n, u\rangle \ge 0$, so $\mathrm{Re}\langle n, u\rangle = 0$.
If $\mathbb{F} = \mathbb{R}$ then $\langle n, u\rangle$ is real, so this is already
$\langle n, u\rangle = 0$. If $\mathbb{F} = \mathbb{C}$, apply the same to $iu \in M$:
by conjugate-linearity of the second slot (Exercise 1), $\langle n, iu\rangle =
-i\langle n, u\rangle$, and since $\mathrm{Re}(-iz) = \mathrm{Im}(z)$ for every
$z \in \mathbb{C}$,
$$
\mathrm{Im}\langle n, u\rangle = \mathrm{Re}\big(-i\langle n, u\rangle\big)
= \mathrm{Re}\langle n, iu\rangle = 0 .
$$
Both parts vanish, so $\langle n, u\rangle = 0$ for every $u \in M$; that is,
$x - m = n \perp M$, which is (3).

*(3) $\Rightarrow$ (1).* Suppose $m$ satisfies (3), so $m \in M$ and $x - m \perp M$.
For any $c \in M$ the vector $m - c$ lies in $M$, hence $x - m \perp m - c$, and
Pythagoras (Proposition 2.4) gives
$$
\|x - c\|^2 = \big\|(x - m) + (m - c)\big\|^2 = \|x - m\|^2 + \|m - c\|^2 \ge \|x - m\|^2 .
$$
Thus $\|x - m\| = \min_{c \in M}\|x - c\|$, which is (1).

*Existence and uniqueness.* By Theorem 4.1 there is a unique $m \in M$ satisfying
(1); by the equivalence (1) $\Leftrightarrow$ (3) just proved, this same $m$ is the
unique vector satisfying (2) and (3) as well. Hence $P_M x := m$ is well defined.
$\blacksquare$

### Theorem 4.4 (properties of the projection)
Let $M$ be a closed subspace and $P = P_M$. Then:

1. $P$ is **linear**;
2. **Pythagoras / norm reduction:** $\|x\|^2 = \|Px\|^2 + \|x - Px\|^2$, so $\|Px\| \le \|x\|$;
3. **idempotent:** $P^2 = P$, with $Px = x \iff x \in M$;
4. **self-adjoint:** $\langle Px, y\rangle = \langle x, Py\rangle$ for all $x,y$.

*Proof.* (1) If $x = m + n$ and $x' = m' + n'$ are the orthogonal decompositions from
Theorem 4.3, then $\lambda x + x' = (\lambda m + m') + (\lambda n + n')$ with
$\lambda m + m' \in M$ and $\lambda n + n'$ again $\perp M$ (vectors orthogonal to
$M$ are closed under linear combinations). By uniqueness of the orthogonal
decomposition in Theorem 4.3 — equivalently, by the normal-equations
characterization (3) there — we get
$P(\lambda x + x') = \lambda m + m' = \lambda Px + Px'$.
(No separate nearest-point check is needed: Theorem 4.3 already equates nearest
point with $m \in M$ and $x-m \perp M$.)
(2) $x = Px + (x-Px)$ with $Px \perp (x-Px)$, so Pythagoras (Prop. 2.4) gives the
identity, whence $\|Px\|\le\|x\|$.
(3) If $x\in M$ its nearest point in $M$ is itself, so $Px=x$; for general $x$,
$Px\in M$ so $P(Px)=Px$.
(4) Using $x = Px + (x-Px)$ and $y = Py + (y-Py)$ with cross terms
$\langle Px, y-Py\rangle = 0 = \langle x-Px, Py\rangle$,
$$
\langle Px, y\rangle = \langle Px, Py\rangle = \langle x, Py\rangle. \qquad\blacksquare
$$

> **Reading (least squares is projection).** Properties (1)–(4) are the abstract
> form of the normal equations. In $\mathbb{R}^n$, projecting the data vector onto
> the column space of a design matrix is exactly $P_M$, and "residual $\perp$
> model" ($x - Px \perp M$) *is* the least-squares optimality condition. The same
> statement, verbatim, governs functional regression and the Karhunen–Loève
> expansion in Part II — only now $M$ is a subspace of functions. Linear
> regression and functional PCA are one theorem (Theorem 4.3) wearing different
> clothes.
>
> **Exercise 9.** Conversely, show that any bounded linear $P$ with $P^2 = P$ and
> $\langle Px,y\rangle = \langle x,Py\rangle$ is the orthogonal projection onto the
> closed subspace $\operatorname{ran}P$.

---

## 5. Orthogonal complements and the decomposition $H = M \oplus M^\perp$

### Definition 5.1 (orthogonal complement)
For any subset $S \subseteq H$, the **orthogonal complement** is
$S^\perp = \{ x \in H : \langle x, s\rangle = 0 \text{ for all } s \in S\}$.

### Proposition 5.2 ($S^\perp$ is always a closed subspace)
For any $S \subseteq H$, $S^\perp$ is a closed linear subspace of $H$.

*Proof.* Linearity: if $x, x' \in S^\perp$ then $\langle \lambda x + x', s\rangle
= \lambda\langle x,s\rangle + \langle x',s\rangle = 0$ for every $s\in S$. Closed:
$S^\perp = \bigcap_{s\in S} \{x : \langle x,s\rangle = 0\}$, an intersection of
preimages of the closed set $\{0\}$ under the continuous maps $x\mapsto \langle
x,s\rangle$ (continuous by Proposition 2.6); each is closed, and intersections of
closed sets are closed. $\blacksquare$

### Theorem 5.3 (orthogonal decomposition)
If $M$ is a **closed** subspace of a Hilbert space $H$, then
$$
H = M \oplus M^\perp ,
$$
meaning every $x$ writes uniquely as $x = m + n$ with $m \in M$, $n \in M^\perp$;
moreover $M = (M^\perp)^\perp$.

*Proof.* Existence and uniqueness of the decomposition are Theorem 4.3 (with
$m = P_M x$, $n = x - P_M x$). For $M = (M^\perp)^\perp$: clearly $M \subseteq
(M^\perp)^\perp$ (each $m\in M$ is orthogonal to all of $M^\perp$). Conversely take
$x \in (M^\perp)^\perp$ and decompose $x = m + n$ ($m\in M$, $n\in M^\perp$). Then
$n = x - m \in (M^\perp)^\perp$ as well (both $x$ and $m$ are), so $n \in M^\perp
\cap (M^\perp)^\perp$, forcing $\langle n,n\rangle = 0$, i.e. $n = 0$ and $x = m
\in M$. $\blacksquare$

### Corollary 5.4 (a density test we will need)
For a subspace $M$ (not necessarily closed), $\overline{M} = (M^\perp)^\perp$;
consequently $M$ is **dense** in $H$ if and only if $M^\perp = \{0\}$.

*Proof.* We must show (i) $\overline M = (M^\perp)^\perp$ and (ii) that $M$ is
dense in $H$ — meaning $\overline M = H$ — iff $M^\perp = \{0\}$.

*Step 1: $M^\perp = (\overline M)^\perp$.* Since $M \subseteq \overline M$, any
vector orthogonal to all of $\overline M$ is in particular orthogonal to all of
$M$, so $(\overline M)^\perp \subseteq M^\perp$. Conversely, suppose $x \in
M^\perp$ and let $y \in \overline M$. Choose $m_n \in M$ with $m_n \to y$. Then
$$
\langle x, y\rangle = \lim_n \langle x, m_n\rangle = 0,
$$
using continuity of the inner product (Proposition 2.6) for the first equality
and $x \perp m_n$ for the second. Hence $x \in (\overline M)^\perp$, giving
$M^\perp \subseteq (\overline M)^\perp$. The two inclusions yield $M^\perp =
(\overline M)^\perp$.

*Step 2: $\overline M = (M^\perp)^\perp$.* The set $\overline M$ is a closed
subspace of $H$: it is closed by definition of closure, and it is a subspace
because if $x_n \to x$ and $y_n \to y$ with $x_n, y_n \in M$, then $\lambda x_n +
y_n \in M$ and $\lambda x_n + y_n \to \lambda x + y$ (Ch. 2 (N3)–(N4)), so
$\lambda x + y \in \overline M$. Applying Theorem 5.3 to the
closed subspace $\overline M$ gives $((\overline M)^\perp)^\perp = \overline M$;
substituting Step 1,
$$
(M^\perp)^\perp = ((\overline M)^\perp)^\perp = \overline M,
$$
which is (i).

*Step 3: the density test.* Suppose $M$ is dense, i.e. $\overline M = H$. By
Step 1, $M^\perp = (\overline M)^\perp = H^\perp$, and $H^\perp = \{0\}$ because
any $x \in H^\perp$ satisfies $\langle x,x\rangle = 0$, forcing $x = 0$; thus
$M^\perp = \{0\}$. Conversely suppose $M^\perp = \{0\}$. By (i), $\overline M =
(M^\perp)^\perp = \{0\}^\perp = H$, so $M$ is dense. Therefore $M$ is dense iff
$M^\perp = \{0\}$. $\blacksquare$

> **Reading.** Corollary 5.4 is the workhorse of Chapter 4: to prove an
> orthonormal system is "complete" (rich enough to expand every function) we will
> show the only vector orthogonal to all of it is $0$. The whole theory of Fourier
> series reduces to that single check, thanks to this corollary.

### Example 5.5 (the mean is a projection)
In $H = L^2[0,1]$ (the on-credit Hilbert space of Assumption 3.3), let $M =
\{\text{constant functions}\} = \operatorname{span}\{\mathbf{1}\}$, where
$\mathbf{1}(t) \equiv 1$. The constant $\mathbf 1$ is continuous, hence lies in
$L^2[0,1]$ by (L2). Then $M$ is one-dimensional, hence closed
(Corollary 6.4 of Ch. 2), with $\|\mathbf{1}\|^2 = \int_0^1 1\,dt = 1$ by
normalization (L4).
The projection of $f$ onto $M$ is the multiple $c\,\mathbf{1}$ with $f - c\mathbf{1}
\perp \mathbf{1}$, i.e. $\langle f - c\mathbf{1}, \mathbf{1}\rangle = 0$:
$$
c = \frac{\langle f, \mathbf{1}\rangle}{\|\mathbf{1}\|^2} = \int_0^1 f(t)\,dt =: \bar f ,
$$
where $\int_0^1 f = \langle f, \mathbf{1}\rangle$ is the pairing of (L3) (finite by
(L4) with Cauchy–Schwarz). So $P_M f = \bar f\,\mathbf{1}$: **orthogonal projection
onto the constants is the mean.** The residual $f - \bar f$ is the *centered* function, and it is orthogonal
to the constants by construction. $\square$

> **Reading (the foundation of FDA centering).** Example 5.5 is small but it is the
> seed of Part II. Centering functional data ($f_i \mapsto f_i - \bar f$) is
> orthogonal projection; the sample mean function is the projection of the data
> onto constants; and "variance about the mean" is the squared norm of the
> residual, $\|f - \bar f\|^2$, by Pythagoras (Theorem 4.4(2)). When we build the
> covariance operator and functional PCA in Chapter 10, every object will be a
> projection or a residual in $L^2$ — exactly the constructions of this chapter,
> scaled up from one dimension to infinitely many.

### Example 5.6 (best polynomial approximation exists and is unique)
Work in $L^2[a,b]$ as given by Assumption 3.3. The monomials $1, t, \dots, t^n$ are
continuous, so by (L2) they lie in $L^2[a,b]$ and $M = \mathcal{P}_n =
\{\text{polynomials of degree }\le n\} = \operatorname{span}\{1, t, \dots, t^n\}$ is
a finite-dimensional (hence closed, Corollary 6.4 of Ch. 2) subspace of $L^2[a,b]$.
By Theorem 4.3, every $f \in L^2[a,b]$ has a **unique best $L^2$-approximation** by a
polynomial of degree $\le n$, namely $P_{\mathcal{P}_n} f$, characterized by
$f - P_{\mathcal{P}_n} f \perp \mathcal{P}_n$, i.e. orthogonal to $1, t, \dots, t^n$.
Computing it amounts to solving the normal equations against a basis — best done
with an *orthonormal* basis (Legendre polynomials), which is precisely the subject
of Chapter 4.

Nothing here reaches past Assumption 3.3: the subspace $\mathcal{P}_n$ and all the
pairings $\langle f, t^k\rangle = \int_a^b f(t)\,t^k\,dt$ live in the continuous
world of (L2)–(L4), and the single credited fact is completeness (L1), which is what
makes the projection theorem (Theorem 4.3) apply. $\square$

> **Exercise 10.** (Projection onto a line.) For $u \ne 0$, show the projection onto
> $M = \operatorname{span}\{u\}$ is $P_M x = \dfrac{\langle x,u\rangle}{\|u\|^2}\,u$,
> and verify $x - P_M x \perp u$. (Example 5.5 is the case $u = \mathbf 1$.)
>
> **Exercise 11.** Show $\|x - P_M x\| = \operatorname{dist}(x, M)$ and, using
> Pythagoras, that $\|P_M x\|^2 = \|x\|^2 - \operatorname{dist}(x,M)^2$.
>
> **Exercise 12.** (The ANOVA identity in one function.) For $f \in L^2[0,1]$ with
> mean $\bar f = \int_0^1 f$ and centered part $g = f - \bar f$, show $g \perp
> \mathbf 1$ and $\|f\|^2 = \bar f^2 + \|g\|^2$.

---

## 6. What we built, and the bridge to Chapter 4

The inner product gave the metric of Chapter 1 and the norm of Chapter 2 an extra
dimension of structure — **angle** — and with it:

- **Cauchy–Schwarz** (Theorem 2.1), making the induced norm a genuine norm and
  defining angle and orthogonality;
- **Pythagoras, the parallelogram law, and polarization** (§2), the last
  identifying inner-product norms exactly (Jordan–von Neumann), and pinning
  $L^2,\ell^2$ as the *only* Hilbert spaces among the $L^p,\ell^p$;
- **Hilbert spaces** (§3): complete inner product spaces, where limits of
  approximations exist;
- the **projection theorem** (Theorem 4.1) — *convexity + completeness replace the
  compactness lost in Chapter 2* — and from it **orthogonal projection** onto
  closed subspaces (Theorems 4.3–4.4), the geometry of least squares;
- the decomposition $H = M \oplus M^\perp$ (Theorem 5.3) and the **density test**
  $M^\perp = \{0\} \iff \overline M = H$ (Corollary 5.4).

We even saw, in miniature, that **the sample mean is a projection** (Example 5.5)
— the first statistical theorem of the book.

**What is still missing.** Projection lets us find the best approximation *within*
a given subspace, but to *compute* it we want coordinates: an orthonormal basis in
which projection becomes "keep the relevant coordinates, drop the rest," and every
function becomes a list of numbers $\langle f, e_k\rangle$. Chapter 4 builds
**orthonormal bases** and the **Fourier expansion** $f = \sum_k \langle f,
e_k\rangle e_k$, proves Bessel's inequality and Parseval's identity, settles when a
system is *complete* (using Corollary 5.4), and establishes the structural
punchline that every separable infinite-dimensional Hilbert space is a perfect
copy of $\ell^2$ — so that $L^2[0,1]$, the home of functional data, is literally
$\ell^2$ in disguise. With coordinates in hand, the operators of Chapters 6–7 and
the statistics of Part II become concrete.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** *Conjugate-linearity in the second slot:* by (I1) then (I2),
$$
\langle x, \lambda y + z\rangle
= \overline{\langle \lambda y + z, x\rangle}
= \overline{\lambda\langle y,x\rangle + \langle z,x\rangle}
= \overline{\lambda}\,\overline{\langle y,x\rangle} + \overline{\langle z,x\rangle}
= \overline{\lambda}\langle x,y\rangle + \langle x,z\rangle .
$$
$\blacksquare$

**Exercise 2.** *Absolute convergence of the $\ell^2$ inner product:* by
Hölder/Cauchy–Schwarz on partial sums, $\sum_{k=1}^N |x_k\overline{y_k}| \le
(\sum_{k=1}^N|x_k|^2)^{1/2}(\sum_{k=1}^N|y_k|^2)^{1/2} \le \|x\|_2\|y\|_2$; the
partial sums of $\sum|x_k\overline{y_k}|$ are bounded and increasing, so the series
converges absolutely, hence converges to a finite scalar. Thus $\langle x,y\rangle$
is well defined for every $x,y \in \ell^2$. $\blacksquare$

**Exercise 3.** *The $\ell^2$ inner product satisfies (I1) and (I2).* Throughout,
the series involved converge (Exercise 2), so their partial sums have limits.
*(I1) Conjugate symmetry.* Suppose $x,y \in \ell^2$, and let $S_N := \sum_{k=1}^N
x_k\overline{y_k}$ and $T_N := \sum_{k=1}^N y_k\overline{x_k}$ be the $N$-th partial
sums of $\langle x,y\rangle$ and $\langle y,x\rangle$ (both converge by Exercise 2).
Term by term, $y_k\overline{x_k} = \overline{x_k\overline{y_k}}$, so $T_N =
\overline{S_N}$: the partial sums of $\langle y,x\rangle$ are exactly the conjugates
of those of $\langle x,y\rangle$. Write $S_N = a_N + i b_N$ with $a_N, b_N$ real.
Convergence in $\mathbb{C} = \mathbb{R}^2$ is componentwise (Example 2.3 of Ch. 1),
so $S_N \to a + i b =: \langle x,y\rangle$ gives $a_N \to a$ and $b_N \to b$
separately. Conjugation negates the imaginary coordinate, hence $T_N = \overline{S_N}
= (a_N, -b_N) \to (a, -b) = \overline{\langle x,y\rangle}$; but $T_N$ is the
partial-sum sequence of $\langle y,x\rangle$, so its limit is $\langle y,x\rangle$.
Therefore $\langle y,x\rangle = \overline{\langle x,y\rangle}$, that is $\langle x,y
\rangle = \overline{\langle y,x\rangle}$ — which is (I1). This uses no continuity of
conjugation, only that a complex sequence converges iff its two real coordinates
do.

*(I2) Linearity in the first slot.* Suppose $x,z \in \ell^2$ and $\lambda \in
\mathbb{F}$. Then $\lambda x + z \in \ell^2$. For each $N$, splitting the partial
sum gives
$$
\sum_{k=1}^N (\lambda x_k + z_k)\overline{y_k}
= \lambda\sum_{k=1}^N x_k\overline{y_k} + \sum_{k=1}^N z_k\overline{y_k}.
$$
Each series on the right converges (Exercise 2), so the limit passes linearly:
$$
\langle \lambda x + z,\, y\rangle
= \lambda\langle x,y\rangle + \langle z,y\rangle .
$$
$\blacksquare$

**Exercise 4.** For continuous $w>0$ on $[a,b]$: $\langle f,g\rangle_w = \int_a^b
f\overline g\,w$ inherits (I1) (conjugate symmetry, since $w$ real) and (I2)
(linearity of the integral). For (I3), $\langle f,f\rangle_w = \int_a^b |f|^2 w \ge
0$, and if it is $0$ then, as $|f|^2 w$ is continuous and $\ge 0$ with $w>0$, we
get $|f|^2 \equiv 0$ (the Example 1.9 argument of Ch. 1), so $f=0$. Hence
$\langle\cdot,\cdot\rangle_w$ is an inner product. $\blacksquare$

**Exercise 5.** *Real polarization:* subtract $\|x-y\|^2 = \|x\|^2 -
2\langle x,y\rangle + \|y\|^2$ from $\|x+y\|^2 = \|x\|^2 + 2\langle x,y\rangle +
\|y\|^2$ to get $\|x+y\|^2 - \|x-y\|^2 = 4\langle x,y\rangle$. *Complex:* the real
part of $\langle x,y\rangle$ is $\tfrac14(\|x+y\|^2-\|x-y\|^2)$ as before;
replacing $y$ by $iy$ and using $\langle x, iy\rangle = \overline i\langle x,y
\rangle = -i\langle x,y\rangle$ shows $\tfrac14(\|x+iy\|^2 - \|x-iy\|^2) =
\mathrm{Re}\langle x, iy\rangle = \mathrm{Re}(-i\langle x,y\rangle) = \mathrm{Im}
\langle x,y\rangle$. Combining real and imaginary parts gives the four-term
formula. $\blacksquare$

**Exercise 6.** Suppose $\sum_{i=1}^n \alpha_i e_i = 0$ with the $e_i$ pairwise
orthogonal and nonzero. Pairing with $e_j$: $0 = \langle \sum_i \alpha_i e_i, e_j
\rangle = \alpha_j \|e_j\|^2$, and $\|e_j\|^2 > 0$ forces $\alpha_j = 0$. As $j$
was arbitrary, all coefficients vanish: the family is independent. $\blacksquare$

**Exercise 7 (projection can fail in a pre-Hilbert space).** Explain why
Theorem 4.1 may fail on the incomplete space $C[0,1]$ with $\|\cdot\|_2$.
*Solution:* the proof produces a Cauchy minimizing sequence and then invokes
completeness to get the limit; on $C[0,1]$ that limit may lie in the completion
$L^2[0,1] \setminus C[0,1]$ (a discontinuous function), so no minimizer exists *in
$C[0,1]$*. Completeness is exactly what the theorem cannot do without.
$\blacksquare$

**Exercise 8 (a non-closed subspace has no projection).** In $\ell^2$ let $M$ be
the subspace of *finitely supported* sequences (eventually $0$). Show $M$ is not
closed and that $x = (1, \tfrac12, \tfrac13, \dots)\cdot$(normalize) has no nearest
point in $M$. *Solution (sketch):* $M$ is dense in $\ell^2$ (truncations converge),
so $\overline M = \ell^2 \ne M$; for any $x \notin M$, $\inf_{m\in M}\|x-m\| = 0$
(by density) but $0$ is not attained since $x \notin M$. The hypothesis "closed" in
Theorem 4.1 is essential. $\blacksquare$

**Exercise 9 (idempotent + self-adjoint $\Rightarrow$ orthogonal projection).** If
a bounded linear $P$ on $H$ satisfies $P^2 = P$ and $\langle Px,y\rangle = \langle
x, Py\rangle$, show $M = \operatorname{ran} P$ is closed and $P = P_M$. *Solution
(sketch):* $\operatorname{ran}P = \ker(I-P)$ is closed (kernel of a continuous
map); for $x$, $x - Px \in \ker P$ and for $m = Pu \in M$, $\langle x - Px, m
\rangle = \langle x-Px, Pu\rangle = \langle P(x-Px), u\rangle = \langle Px - P^2x,
u\rangle = 0$, so $x - Px \perp M$, identifying $Px$ as the orthogonal projection.
$\blacksquare$

**Exercise 10.** $M = \operatorname{span}\{u\}$ is one-dimensional, hence closed.
Seek $P_M x = cu$ with $x - cu \perp u$: $0 = \langle x - cu, u\rangle = \langle
x,u\rangle - c\|u\|^2$, so $c = \langle x,u\rangle/\|u\|^2$ and $P_M x = \frac
{\langle x,u\rangle}{\|u\|^2}u$. By construction $x - P_M x \perp u$, and by
Theorem 4.3 this is *the* projection. $\blacksquare$

**Exercise 11.** By Theorem 4.3, $P_M x$ is the nearest point of $M$, so $\|x -
P_M x\| = \min_{m\in M}\|x-m\| = \operatorname{dist}(x,M)$. Pythagoras
(Theorem 4.4(2)) gives $\|x\|^2 = \|P_M x\|^2 + \|x - P_M x\|^2$, i.e. $\|P_M x\|^2
= \|x\|^2 - \operatorname{dist}(x,M)^2$. $\blacksquare$

**Exercise 12 (orthogonality of centered data to constants).** In $L^2[0,1]$, show
the centered function $g = f - \bar f$ (with $\bar f = \int_0^1 f$) satisfies
$\langle g, \mathbf 1\rangle = 0$ and $\|f\|^2 = \bar f^2 + \|g\|^2$. *Solution:*
$\langle g,\mathbf 1\rangle = \int_0^1 (f - \bar f) = \bar f - \bar f = 0$;
Pythagoras on $f = \bar f\,\mathbf 1 + g$ (orthogonal summands) gives $\|f\|^2 =
\|\bar f\,\mathbf 1\|^2 + \|g\|^2 = \bar f^2 + \|g\|^2$. (This is the decomposition
"total $=$ mean part $+$ variation," the ANOVA identity in one function.)
$\blacksquare$

---

← [Chapter 2: Normed & Banach spaces](02_normed_banach.md) · [README](README.md) · → [Chapter 4: Orthonormal bases & Fourier series](04_orthonormal_fourier.md)
