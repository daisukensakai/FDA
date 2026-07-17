# Prologue — Why a function can be a datum, and what that costs us

*The motivating overture to the book: no theorems, only the problem seen whole.
Its job is to make every later chapter feel inevitable — to show why statistics
on functions forces us through functional analysis, and why the timing of a curve
turns out to be data in its own right.*

> **The spine of the prologue.** One sentence governs the whole book: *to do
> statistics on functions, give the set of functions a geometry, then make sure
> the geometry respects what you care about.* Functional analysis (Part I) builds
> the geometry; classical FDA (Part II) does statistics in it; elastic FDA
> (Part III) repairs the geometry when the naive choice betrays us.

---

## 0. Orientation

Before any definitions, let us see the problem whole. This prologue has no
theorems and assumes nothing beyond the idea of a function and a little
calculus. Read it once now for the story, and perhaps again after Part I, when
the words "Hilbert space" and "operator" have become concrete.

---

## 1. A datum that is a curve

Here are four situations. In each, a single observation is naturally a *whole
function*, not a number or a short list of numbers.

- **Growth.** Measure a child's height every month from birth to age 18. The
  child's datum is a growth *curve* $h(t)$, $t \in [0, 18]$. We have $n$
  children; we have $n$ curves.
- **Handwriting.** A signature is a moving pen tip: a curve
  $t \mapsto (x(t), y(t))$ in the plane. Each signing is one such curve.
- **Spectroscopy.** Shine light through a sample; the absorbance as a function of
  wavelength, $a(\lambda)$, identifies the chemical. Each sample is one spectrum.
- **Weather.** The temperature at a station over a year is a function
  $T(t)$, $t \in [0, 365]$. Each station-year is one curve.

In each case the underlying object is a function on an interval. We sample it at
finitely many points because instruments are finite — but the *thing itself* is
a function, and the sampling points are an accident of measurement, often
different from one datum to the next. **Functional data analysis (FDA)** is
statistics done when each observation is a function.

The first instinct of someone trained on vectors is: *a function sampled at 100
points is just a vector in $\mathbb{R}^{100}$ — use ordinary multivariate
statistics.* This instinct is not wrong so much as it is fragile, and seeing
exactly how it breaks is the cleanest motivation for everything that follows.

- The sampling grid may differ across data (one child measured monthly, another
  weekly). The "coordinates" of the two vectors don't correspond.
- Two curves sampled at 100 vs. 1000 points live in $\mathbb{R}^{100}$ vs.
  $\mathbb{R}^{1000}$ — different spaces. But they are the *same kind of object*.
  The natural home cannot depend on the grid.
- The coordinates are not exchangeable the way they are in a generic vector:
  height at month 7 is almost equal to height at month 8. There is a smoothness,
  an *order*, a continuity that multivariate methods ignore and waste.

So the honest move is to take seriously that the datum lives in a space of
functions, and to ask what structure that space has. That question is
functional analysis.

> **Reading.** The shift is the same one that turns arithmetic into geometry. As
> long as a datum is a list of numbers, we manipulate the numbers. The moment we
> say "the datum is a *point* in a space," we may instead reason about distance,
> direction, projection, and curvature — and let geometry do the work. The whole
> payoff of Part I is that the geometry of $\mathbb{R}^n$ you already trust has a
> faithful, if subtler, analogue for functions.

---

## 2. What "doing statistics" demands of a space

Strip statistics down to its most basic operations and ask what each one needs.
This is the argument that *generates* the definitions of Part I; watch each
demand call the next structure into being.

**To average, we must add and scale.** The sample mean is
$\bar{f} = \frac{1}{n}\sum_{i=1}^n f_i$. For this to make sense, $f_i + f_j$ and
$c\,f_i$ must again be objects of the same kind. So the space of data must be a
**vector space**. (Functions on $[0,1]$ form one: add them pointwise, scale them
pointwise.) → *Chapter 2.*

**To speak of error, spread, and convergence, we must measure size and
distance.** "The estimate is close to the truth," "the residual is small," "the
sequence of approximations converges" — all require a notion of *how big* a
function is and *how far apart* two functions are. A vector space equipped with a
sensible notion of length is a **normed space**; if, in addition, every sequence
that *ought* to converge actually does (Cauchy sequences have limits), it is a
**Banach space**. Completeness is not pedantry: it is the guarantee that limits
of our approximations stay inside the space, so that estimators and series
expansions are well defined. → *Chapters 1–2.*

**To project, decorrelate, and define principal components, we must measure
angle.** The deepest tools of multivariate statistics — least squares,
uncorrelated coordinates, principal component analysis — are all *orthogonal
projection* in disguise. Projection needs more than length; it needs a notion of
perpendicularity, i.e. an **inner product**. A complete inner product space is a
**Hilbert space**, and it is the natural and generous home for functional data.
→ *Chapters 3–5.* The single most important example is

$$
L^2[0,1] \;=\; \Big\{\, f : [0,1] \to \mathbb{R} \;\Big|\; \int_0^1 f(t)^2\,dt < \infty \,\Big\},
\qquad
\langle f, g\rangle = \int_0^1 f(t)\,g(t)\,dt .
$$

This is the continuous analogue of $\mathbb{R}^n$ with the dot product: sums
become integrals, and the "number of coordinates" becomes infinite. Almost
everything you know about $\mathbb{R}^n$ — Pythagoras, Cauchy–Schwarz,
projection onto a subspace, orthonormal bases, diagonalizing a symmetric
operator — has a Hilbert-space counterpart, and those counterparts *are* the
methods of FDA. **Functional PCA**, for instance, is exactly the spectral theorem
(diagonalization of a symmetric operator) applied to a covariance operator on
$L^2$. → *Chapters 7, 10.*

So Part I is not a detour. It is the construction of the playing field on which
every statistical method in Parts II and III is defined.

> **The dictionary you are about to learn.** Keep this table nearby; Part I fills
> in every row, and Part II uses them.
>
> | Finite-dimensional ($\mathbb{R}^n$) | Functional ($L^2[0,1]$) |
> |---|---|
> | vector $x=(x_1,\dots,x_n)$ | function $f(t)$, $t\in[0,1]$ |
> | dot product $\sum_i x_i y_i$ | inner product $\int_0^1 f g\,dt$ |
> | length $\sqrt{\sum_i x_i^2}$ | norm $\sqrt{\int_0^1 f^2\,dt}$ |
> | orthonormal basis $e_1,\dots,e_n$ | orthonormal system (e.g. Fourier) |
> | covariance matrix $\Sigma$ | covariance operator $\mathcal{C}$ |
> | eigenvectors of $\Sigma$ (PCA) | eigenfunctions of $\mathcal{C}$ (fPCA) |
> | symmetric matrix, spectral theorem | compact self-adjoint operator, spectral theorem |

---

## 3. The infinite dimension bites back

The analogy above is seductive: replace sums by integrals, let $n\to\infty$, and
read off the theorems. If that were the whole story — if a Hilbert space of
functions were *nothing more* than "$\mathbb{R}^n$ with $n=\infty$" — there
would be little left to prove. It is not the whole story. Infinity changes the
rules, and those changes are exactly the content of functional analysis. Three
previews, each a theorem we will actually prove:

- **Closed and bounded is no longer compact.** In $\mathbb{R}^n$, a bounded
  sequence has a convergent subsequence (Bolzano–Weierstrass), and this is why
  optima exist, estimators converge, and extreme-value arguments work. In
  infinite dimensions this fails: the unit ball is bounded and closed but *not*
  compact (Chapters 1 and 2). Existence of minimizers — of a best fit, of a mean
  shape — can no longer be taken for granted and must be re-earned. The tool that
  re-earns it for the operators we care about is **compactness of the covariance
  operator** (Chapter 7).
- **Not every linear map is continuous.** On $\mathbb{R}^n$ every linear map is
  automatically continuous. On function spaces, evaluation, differentiation, and
  other natural operations can be *discontinuous* — a small-in-norm change to $f$
  causing a large change in the output. Continuity becomes a hypothesis to be
  checked, captured by **boundedness** of operators (Chapter 6). This is why
  spaces where evaluation *is* continuous — **reproducing kernel Hilbert spaces**
  (Chapter 8) — are so prized in practice.
- **Different notions of "close" genuinely disagree.** On $\mathbb{R}^n$ all
  reasonable norms are equivalent: they induce the same convergent sequences. On
  function spaces they do not. A sequence of functions can converge "on average"
  (in $L^2$) while having a tall thin spike that never goes away in the supremum
  sense. Choosing the metric is therefore a *modeling* decision with real
  consequences, not a formality (Chapters 1–2). Keep this in your pocket: it is
  the seed of Part III.

None of these is a pathology to be feared. Each is a precise phenomenon with a
precise resolution, and learning the resolutions *is* learning the subject.

---

## 4. The twist that makes the data "elastic"

Now the deepest point, the one that gives Part III its name and this book its
destination.

Return to the growth curves — our **running example for the whole book.**
Children grow in two distinct ways. One child may simply be *taller* than another
at every age — that is variation in **amplitude** (the $y$-axis, the values). But
children also differ in the *timing* of their growth: the adolescent growth
spurt comes at age 12 for one, age 14 for another. That is variation in **phase**
(the $x$-axis, the schedule). The very same spurt, the same shape of curve, is
merely shifted and stretched in time.

Suppose we naively average the curves. The early spurt and the late spurt land at
different ages, so the average has *two* small blurry bumps instead of *one*
crisp spurt. The mean curve is a feature that *no individual child exhibits*. The
standard $L^2$ machinery, applied without care, manufactures an artifact. It
measures the vertical gap between curves at each fixed time, but the curves were
never meant to be compared at fixed times — they should be compared *spurt to
spurt*.

```
  height'        early spurt      late spurt              naive mean of the two
   (rate)            ╱╲              ╱╲                       ╱╲    ╱╲
                    ╱  ╲            ╱  ╲          ⟶          ╱  ╲  ╱  ╲
        ___________╱    ╲__________╱    ╲___            ___╱    ╲╱    ╲___
                 age 12           age 14                  two bumps, not one
```

The cure is to recognize that the $x$-axis itself is partly data. Allow the time
of each curve to be re-parameterized by a **warping function** — a smooth,
increasing change of clock $\gamma : [0,1] \to [0,1]$ — and ask for the warping
that best aligns the curves before comparing them. The collection of all warpings
of a fixed curve is its **orbit**; the genuine object of interest is the orbit
(the shape), not any single parameterization of it. → *Chapter 13.*

But this raises a subtle and beautiful problem. If we are allowed to slide the
$x$-axis freely, the $L^2$ distance can be driven almost to zero by *pinching* —
warping nearly all of one curve into a tiny sliver — comparing two utterly
different curves and declaring them close. The $L^2$ metric is **not invariant**
under warping, and so it is the wrong ruler for shapes (Chapter 14). We need a
notion of distance that the warping group cannot cheat: a distance $d$ with

$$
d(f, g) \;=\; d(f \circ \gamma,\; g \circ \gamma)
\qquad\text{for every warping } \gamma .
$$

There is an essentially unique Riemannian metric with this invariance — the
**Fisher–Rao metric**, which arrives unexpectedly from information geometry (the
geometry of probability distributions). It is the right ruler (Chapter 15). By
itself it is hard to compute with, because it is curved. The decisive
simplification is a change of variables, the **square-root velocity transform
(SRVF)**, under which the complicated Fisher–Rao geometry becomes the *ordinary,
flat $L^2$ geometry* (Chapter 16). After the transform, all the Hilbert-space
machinery of Part I applies again — but now to objects whose distances are
warping-invariant. We can finally separate **amplitude** (the shape, after
optimal alignment) from **phase** (the warping needed to align), put a proper
metric on each, average curves so that the mean shows one crisp spurt, and run
PCA on shapes (Chapters 17–18). That is **elastic FDA**, and it is where this
book is headed.

> **In practice.** This is not an academic nicety. In growth studies, brain-imaging
> time series, mass spectrometry, speech, and gesture, ignoring phase variation
> blurs every estimate, inflates every variance, and hides the very effects one
> is hunting for. Practitioners who align first and analyze second routinely find
> structure that vanishes under naive averaging. The mathematics of Part III is
> what makes "align first" precise, principled, and reproducible.

---

## 5. The map of the journey

Putting it together, here is the logic of the three parts, each stage forced by
the last:

1. **Data are functions** $\Rightarrow$ we need a vector space of functions
   *(Part I, Ch. 2)*.
2. **Statistics needs distance and limits** $\Rightarrow$ norms and completeness:
   Banach spaces *(Ch. 1–2)*.
3. **Statistics needs angle and projection** $\Rightarrow$ inner products:
   Hilbert spaces, with $L^2$ the central example *(Ch. 3–5)*.
4. **Infinite dimension breaks finite intuition** $\Rightarrow$ operators,
   boundedness, compactness, spectra *(Ch. 6–8)*.
5. **Now do statistics:** mean, covariance, and functional PCA as the spectral
   theorem *(Part II, Ch. 9–11)*.
6. **The timing is data too** $\Rightarrow$ warping, and the discovery that the
   $L^2$ ruler is not warping-invariant *(Ch. 12–14)*.
7. **Demand invariance** $\Rightarrow$ the Fisher–Rao metric, made computable by
   the SRVF, yielding amplitude/phase separation and statistics on shapes
   *(Part III, Ch. 15–19)*.

Every arrow is a theorem or a construction we will actually carry out. Nothing is
asserted on authority. We begin where all geometry begins: with the notion of
distance.

---

← [README](README.md) · → [Chapter 1: Metric Spaces](01_metric_spaces.md)


\newpage

# Chapter 1 — Metric Spaces

*The first and most primitive structure: a notion of distance. From it alone we
get "close," "limit," "continuous," "complete," and "compact" — the four words on
which all of analysis, and all of functional data analysis, ultimately rests. We
develop each one, prove the facts we will reuse for the rest of the book, and meet
the two phenomena that make infinite dimensions different from $\mathbb{R}^n$:
metrics that genuinely disagree, and spaces with holes in them.*

**Prerequisites.** The [Prologue](00_prologue.md); undergraduate real analysis
(sequences, $\varepsilon$–$\delta$ limits, the completeness of $\mathbb{R}$,
uniform convergence, the Riemann integral). §8 additionally uses the arithmetic
of complex numbers and the basic trigonometric facts (the Pythagorean identity,
angle addition, the derivatives of $\sin$ and $\cos$, and that $\cos t = 1$
exactly when $t \in 2\pi\mathbb{Z}$). Nothing else.

> **The spine of the chapter.** Three results carry the weight. **Completeness**
> (§5) is the property that limits of our approximations stay inside the space —
> without it, estimators and series may converge to nothing. The **incompleteness
> of $(C[a,b],d_1)$** (Theorem 5.8) is the single fact that forces the Lebesgue
> spaces of Chapter 5 upon us. And the **failure of compactness in infinite
> dimensions** (Theorem 7.8) is why existence of best fits and mean shapes must
> be re-earned later, by compact operators (Chapter 7). Watch for these three.

---

## 0. Orientation

Every statistical statement about functions is, at bottom, a statement about
*nearness*: an estimate is *near* the truth, a residual is *small*, a sequence of
approximations *converges*. Before we can add functions, measure their angle, or
diagonalize an operator, we must be able to say how far apart two of them are.

The astonishing economy of analysis is that a single function — a *distance* —
suffices to define all four of the foundational notions we need:

$$
\text{distance} \;\Longrightarrow\;
\underbrace{\text{convergence}}_{\S2}
\;\Longrightarrow\;
\underbrace{\text{open/closed, topology}}_{\S3}
\;\Longrightarrow\;
\underbrace{\text{continuity}}_{\S4},
\qquad
\underbrace{\text{completeness}}_{\S5,6},
\quad
\underbrace{\text{compactness}}_{\S7}.
$$

We will need no vector-space structure in this chapter — only a set and a way to
measure distance on it. (We add the vector structure in Chapter 2.) This is
deliberate: it shows exactly how much of analysis is "free," requiring only
distance, and isolates what genuinely needs linearity for later. The chapter
closes (§8) by recording, once and for all, the short list of facts about
complex scalars that Chapters 2 onward will cite.

---

## 1. Metrics and metric spaces

### Definition 1.1 (metric, metric space)
Let $M$ be a non-empty set. A **metric** on $M$ is a function
$d : M \times M \to \mathbb{R}$ such that for all $x,y,z \in M$:

- **(M1) Non-negativity:** $d(x,y) \ge 0$.
- **(M2) Identity of indiscernibles:** $d(x,y) = 0 \iff x = y$.
- **(M3) Symmetry:** $d(x,y) = d(y,x)$.
- **(M4) Triangle inequality:** $d(x,z) \le d(x,y) + d(y,z)$.

The pair $(M,d)$ is a **metric space**. We call the elements of $M$ **points**,
even when — as for us — they are functions.

> **Reading (what each axiom is for).** (M2) says distance separates points:
> distinct objects are genuinely apart, and only an object is at distance $0$ from
> itself. (M3) says distance has no direction. (M4) is the workhorse — it is the
> abstract content of "a detour is never shorter than going straight," and almost
> every estimate in this book is, in the end, an application of it. (M1) is
> actually *implied* by the others (Proposition 1.2), but we keep it for emphasis.

### Proposition 1.2 (non-negativity is automatic)
(M2), (M3), (M4) together imply (M1).

*Proof.* Fix $x,y$. By (M4) with $z = x$: $d(x,x) \le d(x,y) + d(y,x)$. By (M2),
$d(x,x) = 0$; by (M3), $d(y,x) = d(x,y)$. Hence $0 \le 2\,d(x,y)$, i.e.
$d(x,y) \ge 0$. $\blacksquare$

We now meet the metrics that will recur throughout the book — our **running cast**
of spaces.

### Example 1.3 (the real line)
$M = \mathbb{R}$, $d(x,y) = |x-y|$. Axioms (M1)–(M3) are immediate; (M4) is the
ordinary triangle inequality for absolute value, $|a+b|\le|a|+|b|$, applied to
$a = x-y$, $b = y-z$. $\square$

### Example 1.4 (the discrete metric)
On *any* non-empty set $M$, define
$$
d(x,y) = \begin{cases} 0 & x = y,\\ 1 & x \ne y.\end{cases}
$$
(M1)–(M3) are clear. For (M4): if $x = z$ the left side is $0$; if $x \ne z$ the
left side is $1$, and then $x,y,z$ cannot all be equal, so at least one of
$d(x,y), d(y,z)$ is $1$, making the right side $\ge 1$. This shows *every* set
carries a metric — distance is a very weak requirement. $\square$

### Example 1.5 (Euclidean space $\mathbb{R}^n$)
$M = \mathbb{R}^n$, with $x = (x_1,\dots,x_n)$, and
$$
d_2(x,y) = \Big(\textstyle\sum_{i=1}^n (x_i - y_i)^2\Big)^{1/2}.
$$
This is our **finite-dimensional anchor** — the space whose geometry we will
imitate for functions. Axioms (M1)–(M3) are clear; (M4) requires work, which we
do now because the same computation seeds the inner-product geometry of Chapter 3.

### Lemma 1.6 (Cauchy–Schwarz in $\mathbb{R}^n$)
For all $a, b \in \mathbb{R}^n$,
$$
\Big(\sum_{i=1}^n a_i b_i\Big)^2 \;\le\; \Big(\sum_{i=1}^n a_i^2\Big)\Big(\sum_{i=1}^n b_i^2\Big).
$$

*Proof.* The quadratic $q(\lambda) = \sum_{i}(a_i + \lambda b_i)^2 \ge 0$ for all
$\lambda \in \mathbb{R}$. Expanding,
$q(\lambda) = \big(\sum b_i^2\big)\lambda^2 + 2\big(\sum a_i b_i\big)\lambda + \big(\sum a_i^2\big)$.
A real quadratic $A\lambda^2 + B\lambda + C$ with $A \ge 0$ that is non-negative
for all $\lambda$ has discriminant $B^2 - 4AC \le 0$ (if $A>0$; if $A=0$ then all
$b_i=0$ and the claim is $0\le 0$). Thus
$4\big(\sum a_i b_i\big)^2 - 4\big(\sum b_i^2\big)\big(\sum a_i^2\big) \le 0$,
which is the claim. $\blacksquare$

### Proposition 1.7 (triangle inequality in $\mathbb{R}^n$; Minkowski)
Writing $\|x\|_2 = (\sum_i x_i^2)^{1/2}$, we have $\|a + b\|_2 \le \|a\|_2 + \|b\|_2$,
and consequently $d_2$ satisfies (M4).

*Proof.* Expand and apply Lemma 1.6:
$$
\|a+b\|_2^2 = \sum (a_i + b_i)^2 = \|a\|_2^2 + 2\sum a_i b_i + \|b\|_2^2
\le \|a\|_2^2 + 2\|a\|_2\|b\|_2 + \|b\|_2^2 = (\|a\|_2 + \|b\|_2)^2.
$$
Take square roots. For (M4), put $a = x - y$, $b = y - z$, so $a + b = x - z$:
$d_2(x,z) = \|x-z\|_2 \le \|x-y\|_2 + \|y-z\|_2 = d_2(x,y) + d_2(y,z)$. $\blacksquare$

> **Reading.** Two other natural distances on $\mathbb{R}^n$ are
> $d_1(x,y) = \sum_i |x_i - y_i|$ (the "taxicab" distance) and
> $d_\infty(x,y) = \max_i |x_i - y_i|$. Their triangle inequalities follow at once
> from the scalar inequality $|a+b|\le|a|+|b|$ (Exercise 2). All three will
> reappear as the $p$-norms in Chapter 2.

Now the spaces that this book is really about: spaces whose points are functions.

### Example 1.8 (continuous functions, the supremum metric)
Let $C[a,b]$ be the set of continuous functions $f : [a,b] \to \mathbb{R}$.
Because a continuous function on a closed bounded interval is bounded and attains
its bounds (a fact from real analysis we will re-derive as Theorem 7.10), the
quantity
$$
d_\infty(f,g) \;=\; \sup_{t \in [a,b]} |f(t) - g(t)| \;=\; \max_{t\in[a,b]}|f(t)-g(t)|
$$
is a finite real number. (M1)–(M3) are clear. For (M4), fix $t$; then
$|f(t)-h(t)| \le |f(t)-g(t)| + |g(t)-h(t)| \le d_\infty(f,g) + d_\infty(g,h)$.
The right side is an upper bound for $|f(t)-h(t)|$ valid for every $t$, hence it
bounds the supremum: $d_\infty(f,h) \le d_\infty(f,g) + d_\infty(g,h)$. $\square$

> **Reading.** $d_\infty(f,g)$ small means the graphs of $f$ and $g$ are
> *uniformly* close — nowhere do they differ by much. This is the strictest
> everyday notion of "two functions are alike."

### Example 1.9 (continuous functions, the $L^1$ metric)

> **Proof-essential.** Cited in the proof of **Theorem 5.8** ($(C[0,1], d_1)$ is not
> complete).

On the *same* set $C[a,b]$, define instead
$$
d_1(f,g) \;=\; \int_a^b |f(t) - g(t)|\,dt .
$$
The integrand is continuous, hence Riemann-integrable, so $d_1$ is well defined.
(M1) and (M3) are clear. (M4) follows by integrating the pointwise inequality
$|f(t)-h(t)| \le |f(t)-g(t)| + |g(t)-h(t)|$ and using monotonicity and additivity
of the integral. For (M2) we need: if $\int_a^b |f - g| = 0$ with $f-g$
continuous, then $f = g$. Indeed if $f(t_0) \ne g(t_0)$ then $|f-g|$ is continuous
and positive near $t_0$, contributing positive area — so the integral is positive,
a contradiction. (This last step *uses continuity essentially*; drop it and (M2)
fails — a fact that returns to haunt us in Chapter 5.) $\square$

> **Reading.** $d_1(f,g)$ small means $f$ and $g$ are close *on average*: the
> total area between their graphs is small. Crucially, this tolerates large
> disagreements on tiny sets. **Examples 1.8 and 1.9 put two different metrics on
> the very same set of functions.** Whether they define the same notion of
> "convergent sequence" is the question of §2 — and the answer, *no*, is the first
> deep fact of the subject.

### Proposition 1.10 (subspaces; the reverse triangle inequality)
Let $(M,d)$ be a metric space.

1. **(Subspace metric.)** If $S \subseteq M$ is non-empty, then $d$ restricted to
   $S \times S$ is a metric on $S$. Thus *every subset of a metric space is again
   a metric space.*
2. **(Reverse triangle inequality.)** For all $x,y,z$,
   $|\,d(x,z) - d(y,z)\,| \le d(x,y)$.

*Proof.* (1) Axioms (M1)–(M4) hold for all points of $M$, in particular for all
points of $S$. (2) By (M4), $d(x,z) \le d(x,y) + d(y,z)$, so
$d(x,z) - d(y,z) \le d(x,y)$. Swapping $x,y$ (using (M3)) gives
$d(y,z) - d(x,z) \le d(x,y)$. Together these bound the absolute value.
$\blacksquare$

> **Exercise 1.** Verify directly that the discrete metric (Example 1.4) satisfies
> (M1)–(M3), completing the check begun there.
>
> **Exercise 2 (\*necessary).** Show $d_1(x,y) = \sum_i|x_i-y_i|$ and
> $d_\infty(x,y) = \max_i|x_i-y_i|$ are metrics on $\mathbb{R}^n$.
>
> **Exercise 3.** On $C[a,b]$, is $\rho(f,g) = \big|\int_a^b (f-g)\,dt\big|$ a
> metric? Which axiom fails?

---

## 2. Convergence and limits

With distance in hand, "tends to" needs no new idea: a sequence converges if its
distance to the limit shrinks to $0$.

### Definition 2.1 (convergence)
A sequence $(x_n)_{n\ge1}$ in a metric space $(M,d)$ **converges** to $x \in M$,
written $x_n \to x$ or $\lim_n x_n = x$, if $d(x_n, x) \to 0$ as $n \to \infty$ in
$\mathbb{R}$; that is, for every $\varepsilon > 0$ there is $N$ with
$d(x_n, x) < \varepsilon$ for all $n \ge N$. A sequence is **convergent** if it
converges to some point of $M$.

> **Note.** The limit must lie in $M$. Completeness — every Cauchy sequence
> converging in $M$ — is not automatic; see §5.

> **Reading.** Convergence in $(M,d)$ is *defined by reduction* to convergence of
> the real sequence $d(x_n,x) \to 0$, which you already understand. Every theorem
> about limits in $M$ is thus, secretly, a theorem about real sequences. This is
> the recurring trick of metric-space analysis.

### Proposition 2.2 (uniqueness of limits)
A sequence in a metric space has at most one limit.

*Proof.* Suppose $x_n \to x$ and $x_n \to x'$. By (M4) and (M3),
$0 \le d(x,x') \le d(x,x_n) + d(x_n,x') \to 0 + 0 = 0$.
So $d(x,x') = 0$, and by (M2), $x = x'$. $\blacksquare$

> **Reading (for the theorist).** Proposition 2.2 is exactly the place axiom (M2)
> earns its keep: without "$d(x,x')=0 \Rightarrow x=x'$," limits could fail to be
> unique. This is the metric-space shadow of the *Hausdorff* separation property
> in general topology.

### Example 2.3 (convergence in $\mathbb{R}^n$ is coordinatewise)

> **Proof-essential.** Cited in the proof of **Theorem 5.6** ($\mathbb{R}^n$ is
> complete).

In $(\mathbb{R}^n, d_2)$, $x^{(k)} \to x$ iff $x^{(k)}_j \to x_j$ for every
coordinate $j \in \{1,\dots,n\}$.

*Proof.* Write $\delta_j^{(k)} = |x_j^{(k)} - x_j|$ and
$M^{(k)} = \max_{1\le j\le n} \delta_j^{(k)}$.

*($\Rightarrow$)* Fix any coordinate index $i$. Then $\delta_i^{(k)}$ is one
nonnegative term in $d_2(x^{(k)}, x)^2 = \sum_{j=1}^n (\delta_j^{(k)})^2$, so
$\delta_i^{(k)} \le d_2(x^{(k)}, x)$. If $d_2(x^{(k)}, x) \to 0$, then
$\delta_i^{(k)} \to 0$; since $i$ was arbitrary, $x_j^{(k)} \to x_j$ for every
$j$.

*($\Leftarrow$)* Each squared gap is at most $(M^{(k)})^2$, so
$d_2(x^{(k)}, x)^2 = \sum_{j=1}^n (\delta_j^{(k)})^2 \le n(M^{(k)})^2$, hence
$d_2(x^{(k)}, x) \le \sqrt{n}\,M^{(k)}$. If $x_j^{(k)} \to x_j$ for each $j$, then
$M^{(k)} \to 0$, so $d_2(x^{(k)}, x) \to 0$. $\square$

### Example 2.4 (convergence in $d_\infty$ is uniform convergence)

> **Proof-essential.** Cited in the proof of **Theorem 5.7** ($(C[a,b], d_\infty)$ is
> complete).

In $(C[a,b], d_\infty)$, $f_n \to f$ means $\sup_t |f_n(t) - f(t)| \to 0$ — which
is precisely the definition of **uniform convergence** $f_n \rightrightarrows f$
from real analysis. So the sup-metric *is* uniform convergence, repackaged as
distance. $\square$

### Example 2.5 (convergence in $d_1$ is convergence in mean)
In $(C[a,b], d_1)$, $f_n \to f$ means $\int_a^b |f_n - f|\,dt \to 0$: the area
between the graphs vanishes. This is **convergence in mean** (the $L^1$ sense).
$\square$

We now reach the crucial demonstration promised in the Prologue: the choice of
metric is not cosmetic. The same sequence of functions can converge under one
metric and *fail to converge* under another.

### Theorem 2.6 (different metrics genuinely disagree)
On $C[0,1]$ there is a sequence that converges to $0$ in $d_1$ but does not
converge to $0$ in $d_\infty$. Hence convergence in $d_1$ does not imply
convergence in $d_\infty$.

*Proof.* Define the **moving spike** $f_n$ (a tent of height $1$ and base width
$2/n$ pushed against the origin):
$$
f_n(t) = \begin{cases}
1 - n t, & 0 \le t \le 1/n,\\
0, & 1/n \le t \le 1.
\end{cases}
$$
Each $f_n$ is continuous, with a peak of height $1$ at $t=0$ falling linearly to
$0$ at $t = 1/n$. Then
$$
d_1(f_n, 0) = \int_0^1 |f_n| \,dt = \int_0^{1/n}(1 - nt)\,dt = \frac{1}{2n} \xrightarrow[n\to\infty]{} 0,
$$
so $f_n \to 0$ in $d_1$. But $d_\infty(f_n, 0) = \sup_t |f_n(t)| = f_n(0) = 1$ for
**every** $n$, so $f_n \not\to 0$ in $d_\infty$ — indeed it stays at distance $1$.
$\blacksquare$

> **Reading (the seed of Part III).** The spike has small *area* but full
> *height*. "Close on average" and "close everywhere" are different demands, and a
> sequence can satisfy one while flouting the other. The data-analytic moral:
> **the metric is a modeling choice.** If your science cares about peaks
> (a contaminant spike in a spectrum, a momentary surge in a signal), $d_1$ will
> declare two curves close that $d_\infty$ — and your science — call far apart.
> Choosing the geometry to match what you care about is the whole program of this
> book, and reaches its climax when we discover that *even $d_\infty$ and $d_1$
> are the wrong rulers for curves that differ in timing* (Chapter 14).
>
> **Exercise 4.** Theorem 2.6 shows $d_1$-convergence does not imply
> $d_\infty$-convergence. Check the reverse: does $f_n \to f$ in $d_\infty$ imply
> $f_n \to f$ in $d_1$ on $C[0,1]$? (Hint: bound $\int_0^1 |f_n - f|\,dt$ by
> $d_\infty(f_n,f)$.) One direction is automatic — which? Conclude that on
> $C[0,1]$, $d_\infty$-convergence is *strictly stronger* than $d_1$-convergence.

---

## 3. Topology and the metric topology

Convergence already lets us do analysis, but a cleaner language — *topology* —
organizes "nearness" into sets. We first give the **general** definition: a topology
is an axiomatic notion of "open set," with no metric in sight. We then show that
every metric *induces* one (Theorem 3.5). The payoff is immediate in §4, where
continuity acquires its most flexible characterization.

### Definition 3.1 (topology, topological space)
A **topology** on a set $X$ is a collection $\tau$ of subsets of $X$ — called the
**open sets** — satisfying:

- **(T1)** $\varnothing \in \tau$ and $X \in \tau$;
- **(T2) arbitrary unions:** if $U_i \in \tau$ for all $i$ in any index set $I$,
  then $\bigcup_{i\in I} U_i \in \tau$;
- **(T3) finite intersections:** if $U_1,\dots,U_k \in \tau$, then
  $U_1 \cap \dots \cap U_k \in \tau$.

The pair $(X,\tau)$ is a **topological space**, and a set $F \subseteq X$ is
**closed** if its complement $X \setminus F$ is open. Nothing here mentions
distance: open sets are merely a distinguished family closed under the operations
(T2)–(T3). The power of the abstraction is that the notions to come — continuity
(§4), compactness (§7), and others such as connectedness — can be phrased through
$\tau$ alone, never mentioning a metric.

> **Reading (why these three axioms).** The asymmetry between (T2) and (T3) —
> *arbitrary* unions but only *finite* intersections — is essential, not a blemish;
> we see concretely why just after Theorem 3.5 ("Why 'finite' in (3)?"). Dually, by
> De Morgan, the closed sets are closed under *arbitrary* intersections and *finite*
> unions.

We now exhibit the source of open sets we actually use — a metric — and show it
induces a topology in the sense of Definition 3.1.

### Definition 3.2 (open ball)
For $x \in M$ and $r > 0$, the **open ball** of radius $r$ about $x$ is
$$
B(x, r) = \{\, y \in M : d(x,y) < r \,\}.
$$
The **closed ball** is $\bar B(x,r) = \{ y : d(x,y) \le r\}$.

### Definition 3.3 (open set, closed set in a metric space)
A set $U \subseteq M$ is **open** if every point of $U$ is the center of some open
ball contained in $U$: for each $x \in U$ there is $r>0$ with $B(x,r) \subseteq U$.
A set $F \subseteq M$ is **closed** if its complement $M \setminus F$ is open.

### Proposition 3.4 (open balls are open)
For every $x$ and $r>0$, the set $B(x,r)$ is open.

*Proof.* Let $y \in B(x,r)$, so $d(x,y) < r$. Put $\rho = r - d(x,y) > 0$. If
$z \in B(y,\rho)$ then, by (M4), $d(x,z) \le d(x,y) + d(y,z) < d(x,y) + \rho = r$,
so $z \in B(x,r)$. Thus $B(y,\rho) \subseteq B(x,r)$, proving openness.
$\blacksquare$

### Theorem 3.5 (a metric induces a topology — the metric topology)
Let $\tau$ be the collection of all open subsets of $(M,d)$ (Definition 3.3). Then
$\tau$ is a topology on $M$ in the sense of Definition 3.1 — the **metric topology**.
Concretely:

1. $\varnothing \in \tau$ and $M \in \tau$;
2. any union $\bigcup_{i \in I} U_i$ of sets in $\tau$ is in $\tau$;
3. any *finite* intersection $U_1 \cap \dots \cap U_k$ of sets in $\tau$ is in $\tau$.

*Proof.* (1) $\varnothing$ is open vacuously; $M$ is open since every ball lies in
$M$. (2) If $x \in \bigcup_i U_i$ then $x \in U_{i_0}$ for some $i_0$; openness of
$U_{i_0}$ gives a ball $B(x,r) \subseteq U_{i_0} \subseteq \bigcup_i U_i$. (3) If
$x \in \bigcap_{j=1}^k U_j$, choose $r_j>0$ with $B(x,r_j) \subseteq U_j$, and set
$r = \min(r_1,\dots,r_k) > 0$; then $B(x,r) \subseteq U_j$ for every $j$, hence
$B(x,r) \subseteq \bigcap_j U_j$. $\blacksquare$

> **Reading (for the theorist — metrizability).** Theorem 3.5 says *every metric
> space is a topological space*, so the metric notions of "open" and "closed" are
> instances of the abstract ones in Definition 3.1. The converse fails: not every
> topology arises from a metric. A topological space whose topology *does* come from
> some metric is called **metrizable**; some important spaces are not (the weak
> topologies of Chapter 6), which is exactly why the general language of Definition
> 3.1 is worth having. We will use topological language where it clarifies, but our
> spaces will almost always be metric.

### Why "finite" in (3)?
Infinite intersections of open sets need not be open: in $\mathbb{R}$,
$\bigcap_{n\ge1} (-\tfrac1n, \tfrac1n) = \{0\}$, which is not open. This is not a
defect; it is the reason closed sets (where the roles of finite/arbitrary swap by
De Morgan) are an independent and necessary notion.

### Definition 3.6 (interior, closure, limit point)
Let $A \subseteq M$.
- The **interior** $A^\circ$ is the union of all open subsets of $A$:
  $$
  A^\circ = \bigcup \{\, U : U \text{ open and } U \subseteq A \,\}.
  $$
- The **closure** $\bar A$ is the intersection of all closed sets containing $A$:
  $$
  \bar A = \bigcap \{\, F : F \text{ closed and } A \subseteq F \,\}.
  $$
- A point $x$ is a **limit point** (or accumulation point) of $A$ if every ball
  $B(x,r)$ contains a point of $A$ other than $x$.

From Definition 3.6, the extremal character of $A^\circ$ and $\bar A$ follows at
once — no ad hoc largest or smallest set is assumed.

### Corollary 3.7 (interior is the largest open subset)
$A^\circ$ is open, $A^\circ \subseteq A$, and is the largest open subset of $A$.

*Proof.* The union is non-empty ($\varnothing \subseteq A$) and open by
Theorem 3.5(2); every open $U \subseteq A$ lies in it. $\blacksquare$

### Corollary 3.8 (closure is the smallest closed superset)
$\bar A$ is closed, $A \subseteq \bar A$, and is the smallest closed set containing
$A$.

*Proof.* The intersection is non-empty ($A \subseteq M$ and $M$ is closed). Its
complement is a union of open sets $M\setminus F$, hence open. $\blacksquare$

### Corollary 3.9 (interior via balls)
$x \in A^\circ$ iff $B(x,r) \subseteq A$ for some $r>0$.

*Proof.* Open balls are open (Proposition 3.4); conversely, any open $U$ with
$x \in U \subseteq A$ contains some $B(x,r)$ (Definition 3.3). $\blacksquare$

In a metric space, closeness can always be detected by sequences — a convenience
not available in general topological spaces, and one we will lean on constantly.

### Proposition 3.10 (sequential description of closure and closedness)
Let $A \subseteq M$.
1. $A$ is closed if and only if it contains the limit of every convergent
   sequence of its points: $a_n \in A,\ a_n \to x \implies x \in A$.
2. $x \in \bar A$ if and only if there is a sequence $(a_n)$ in $A$ with
   $a_n \to x$.

*Proof.* (1) ($\Rightarrow$) Let $A$ be closed, $a_n \in A$, $a_n \to x$. If $x \notin A$,
then $x$ lies in the open set $M\setminus A$, so some $B(x,r) \subseteq M\setminus
A$; but $a_n \to x$ forces $a_n \in B(x,r)$ for large $n$, contradicting
$a_n \in A$. Hence $x \in A$. ($\Leftarrow$) Suppose $A$ contains all such limits;
we show $M \setminus A$ is open. If not, some $x \in M\setminus A$ has every
$B(x,1/n)$ meeting $A$, giving $a_n \in A \cap B(x,1/n)$ with $a_n \to x$; by
hypothesis $x \in A$, contradiction. So $M\setminus A$ is open and $A$ is closed.

(2) ($\Leftarrow$) Suppose $a_n \in A$, $a_n \to x$. Any closed set
$F \supseteq A$ contains all the $a_n$ and, being closed, their limit $x$
(by part 1); since $\bar A$ is such an $F$,
$x \in \bar A$. ($\Rightarrow$) Suppose $x \in \bar A$. We claim every ball
$B(x,1/n)$ meets $A$. If some $B(x,1/n_0)$ missed $A$, then $A \subseteq M
\setminus B(x,1/n_0)$, which is closed (complement of an open ball) and excludes
$x$; this closed set would then contain $\bar A \ni x$ — contradiction. So pick
$a_n \in A \cap B(x,1/n)$; then $d(a_n,x) < 1/n \to 0$, i.e. $a_n \to x$.
$\blacksquare$

### Corollary 3.11 (closure via balls)
Let $A \subseteq M$ and $x \in M$. Then $x \in \bar A$ if and only if for every
$r>0$, the ball $B(x,r)$ contains a point of $A$.

*Proof.* ($\Rightarrow$) If $x \in \bar A$, the proof of Proposition 3.10(2) shows
that each $B(x,1/n)$ meets $A$; hence every $B(x,r)$ does. ($\Leftarrow$) If every
$B(x,r)$ meets $A$, pick $a_n \in A \cap B(x,1/n)$; then $a_n \to x$, so
Proposition 3.10(2) gives $x \in \bar A$. $\blacksquare$

### Definition 3.12 (dense subset)
A subset $D \subseteq X$ of a topological space $(X,\tau)$ is **dense** in $X$
if $\bar D = X$ (equivalently, $X \subseteq \bar D$). In a metric space, by
Corollary 3.11, $D$ is dense in $X$ if and only if every ball $B(x,r)$ contains a
point of $D$.

### Definition 3.13 (subspace topology)
Let $(X,\tau)$ be a topological space and $S \subseteq X$. The **subspace
topology** on $S$ is
$$
\tau_S = \{\, U \cap S : U \in \tau \,\}.
$$
A set $V \subseteq S$ is **open in $S$** (or open *relative to* $S$) if $V \in \tau_S$.

### Lemma 3.14 (equality of topologies)
Two topologies $\tau$ and $\sigma$ on the same set $X$ are equal if and only if
every $\tau$-open set is $\sigma$-open and every $\sigma$-open set is $\tau$-open.

*Proof.* By definition, $\tau = \sigma$ if and only if $\tau \subseteq \sigma$ and
$\sigma \subseteq \tau$, i.e. each open set of either topology is open in the
other. $\blacksquare$

### Proposition 3.15 (subspace topology in a metric space)
Let $(M,d)$ be a metric space and $S \subseteq M$ non-empty. Equip $S$ with the
restricted metric $d|_{S \times S}$ (Proposition 1.10). Then the metric topology
on $(S,d|_{S \times S})$ coincides with the subspace topology inherited from
$(M,d)$.

*Proof.* By Lemma 3.14, it suffices to show that every open set in one topology is
open in the other.

*Subspace-open $\Rightarrow$ metric-open on $S$.* Let $V \subseteq S$ be open in
the subspace topology. Then $V = U \cap S$ for some open $U \subseteq M$. Fix
$x \in V$; pick $r>0$ with $B(x,r) \subseteq U$. The set $B(x,r) \cap S$ is open
in the metric topology on $S$ (it is a metric ball in $S$), and
$x \in B(x,r) \cap S \subseteq U \cap S = V$. So $V$ is a union of sets open in
the metric topology on $S$, hence is metric-open on $S$.

*Metric-open on $S$ $\Rightarrow$ subspace-open.* Let $V \subseteq S$ be open in
the metric topology on $S$. For each $x \in V$ choose $r_x>0$ with
$B(x,r_x) \cap S \subseteq V$ (metric ball in $S$). Each $B(x,r_x)$ is open in
$M$, so $B(x,r_x) \cap S$ is open in the subspace topology; thus
$V = \bigcup_{x \in V} B(x,r_x) \cap S$ is subspace-open. $\blacksquare$

### Definition 3.16 (topological basis)
Let $(X,\tau)$ be a topological space. A family $\mathcal{B} \subseteq \tau$ is a
**basis** (or **base**) for $\tau$ if every open set is a union of members of
$\mathcal{B}$:
$$
U \in \tau \quad\Longrightarrow\quad U = \bigcup_{\substack{B \in \mathcal{B}\\ B \subseteq U}} B.
$$

### Lemma 3.17 (basis criterion)
A family $\mathcal{B} \subseteq \tau$ is a basis if and only if for every open $U$ with $x \in U$, there exists $B \in \mathcal{B}$ with
$x \in B \subseteq U$.

*Proof.* ($\Rightarrow$) If $U$ is open and $x \in U$, write
$U = \bigcup_{B \subseteq U} B$; some $B$ containing $x$ lies in the union.
($\Leftarrow$) If $U$ is open, for each $x \in U$ pick $B_x \in \mathcal{B}$ with
$x \in B_x \subseteq U$. Then $U = \bigcup_{x \in U} B_x$ is a union of basis
elements. $\blacksquare$

### Definition 3.18 (separable, second countable)
A topological space $(X,\tau)$ is **separable** if it has a countable dense
subset (Definition 3.12). It is **second countable** if it has a countable basis
for $\tau$.

### Proposition 3.19 (a dense set gives a countable basis in a metric space)
Let $(M,d)$ be a metric space and $D = \{q_j\}_{j \ge 1} \subseteq M$ a dense subset.
Then
$$
\mathcal{B} = \{\, B(q_j, 1/m) : j,m \ge 1 \,\}
$$
is a countable basis for the metric topology on $M$.

*Proof.* Countability is clear. For Lemma 3.17, fix open $U$ and $x \in U$, and
choose $r>0$ with $B(x,r) \subseteq U$. By the Archimedean property pick $m \ge 1$
with $1/m < r/2$, and then by density pick $q_j \in D$ with $d(x,q_j) < 1/m$. Then
$x \in B(q_j,1/m)$, and for any $y \in B(q_j,1/m)$,
$$
d(y,x) \le d(y,q_j) + d(q_j,x) < \tfrac1m + \tfrac1m = \tfrac2m < r,
$$
so $y \in B(x,r) \subseteq U$. Thus $x \in B(q_j,1/m) \subseteq U$. $\blacksquare$

### Corollary 3.20 (separable metric spaces are second countable)
A separable metric space is second countable.

*Proof.* A dense countable subset yields the countable basis of Proposition 3.19.
$\blacksquare$

### Proposition 3.21 (Lindelöf: second countable spaces)
If $(X,\tau)$ is second countable, then every open cover of $X$ has a countable
subcover.

*Proof.* Let $\mathcal{B}=\{B_n\}_{n \ge 1}$ be a countable basis and
$\{U_\alpha\}_\alpha$ an open cover of $X$. Let
$$
N = \{\, n \ge 1 : B_n \subseteq U_\alpha \text{ for some } \alpha \,\},
$$
and for each $n \in N$ choose one index $\alpha(n)$ with $B_n \subseteq
U_{\alpha(n)}$. The family $\{U_{\alpha(n)}\}_{n \in N}$ is countable; it remains to
check it covers $X$. Given $x \in X$, pick $\alpha$ with $x \in U_\alpha$. Since
$U_\alpha$ is open, Lemma 3.17 supplies some $B_n$ with $x \in B_n \subseteq
U_\alpha$; this $n$ lies in $N$, and $x \in B_n \subseteq U_{\alpha(n)}$. Hence
$\{U_{\alpha(n)}\}_{n \in N}$ is a countable subcover. $\blacksquare$

> **Remark (countable choice).** Selecting one $\alpha(n)$ for each $n \in N$ is an
> instance of **countable choice** (AC$_\omega$), since $N$ is countable. In
> concrete arguments the cover is usually given with a countable index set, and one
> may then take, for each $n \in N$, the least index $\alpha$ with $B_n \subseteq
> U_\alpha$ — no choice axiom needed.

### Example 3.22 (closed balls are closed)

> **Proof-essential.** Cited in the proof of **Theorem 7.8** (the closed unit ball of
> $C[0,1]$ is not compact).

$\bar B(x,r)$ is closed: if
$a_n \in \bar B(x,r)$ and $a_n \to y$, then by continuity of distance
(Example 4.3 below, or directly via the reverse triangle inequality)
$d(x,y) = \lim_n d(x,a_n) \le r$, so $y \in \bar B(x,r)$. By Proposition 3.10(1),
it is closed. $\square$

> **Exercise 5.** In $\mathbb{R}$ with the usual metric, find $A^\circ$, $\bar A$,
> and the set of limit points for $A = (0,1] \cup \{2\}$.
>
> **Exercise 6.** Show that in the discrete metric (Example 1.4), *every* subset is
> both open and closed, and a sequence converges iff it is eventually constant.

---

## 4. Continuity

### Definition 4.1 (continuity)
Let $(M, d_M)$ and $(N, d_N)$ be metric spaces. A map $f : M \to N$ is
**continuous** if the preimage of every open set is open: for every open
$U \subseteq N$, the set $f^{-1}(U)$ is open in $M$.

> **Remark.** This definition never mentions $\delta$, $\varepsilon$, or even the
> metrics — it depends only on which sets are open. It is therefore the definition
> of continuity for maps between arbitrary *topological spaces*; metric spaces are
> a special case. That continuity is ultimately a statement about open sets, not
> numbers, is one of the clarifying gifts of topology.

The $\varepsilon$–$\delta$ and sequential formulations familiar from analysis are
equivalent characterisations specific to the metric setting.

### Proposition 4.2 ($\varepsilon$–$\delta$ and sequential characterisations)
For $f : M \to N$ between metric spaces, the following are equivalent:
1. $f$ is continuous (Definition 4.1);
2. **($\varepsilon$–$\delta$)** for every $x_0 \in M$ and $\varepsilon > 0$ there
   is $\delta > 0$ such that $d_M(x, x_0) < \delta \implies d_N(f(x), f(x_0)) <
   \varepsilon$;
3. **(sequential)** $x_n \to x$ in $M$ implies $f(x_n) \to f(x)$ in $N$.

We say $f$ is **continuous at $x_0$** if condition (2) holds at that specific
point; thus $f$ is continuous iff it is continuous at every point.

*Proof.* **(1 $\Rightarrow$ 2).** Fix $x_0$ and $\varepsilon>0$. The ball
$B(f(x_0),\varepsilon)$ is open in $N$ (Proposition 3.4), so
$f^{-1}(B(f(x_0),\varepsilon))$ is open in $M$ and contains $x_0$; hence it
contains some $B(x_0,\delta)$, which says exactly $d_M(x,x_0)<\delta \Rightarrow
d_N(f(x),f(x_0))<\varepsilon$.

**(2 $\Rightarrow$ 1).** Let $U \subseteq N$ be open and $x \in f^{-1}(U)$, so
$f(x) \in U$; pick $\varepsilon>0$ with $B(f(x),\varepsilon) \subseteq U$.
Condition (2) at $x$ gives $\delta$ with $f(B(x,\delta)) \subseteq
B(f(x),\varepsilon) \subseteq U$, i.e. $B(x,\delta) \subseteq f^{-1}(U)$. So
$f^{-1}(U)$ is open.

**(2 $\Rightarrow$ 3).** Let $x_n \to x$ and $\varepsilon>0$. Choose $\delta$ from
(2) at $x$; since $x_n \to x$, eventually $d_M(x_n,x)<\delta$, hence
$d_N(f(x_n),f(x))<\varepsilon$. So $f(x_n)\to f(x)$.

**(3 $\Rightarrow$ 2).** Contrapositive: suppose (2) fails at some $x$. Then some
$\varepsilon>0$ resists every $\delta$; taking $\delta = 1/n$ gives points $x_n$
with $d_M(x_n,x)<1/n$ but $d_N(f(x_n),f(x)) \ge \varepsilon$. Then $x_n \to x$
while $f(x_n) \not\to f(x)$, contradicting (3). $\blacksquare$

### Example 4.3 (distance is continuous)

> **Proof-essential.** Cited in **Example 3.22** (closed balls are closed), which
> supports **Theorem 7.8**.

For fixed $a$, the map $x \mapsto d(a,x)$ from $M$ to $\mathbb{R}$ is continuous:
by the reverse triangle inequality (Proposition 1.10), $|d(a,x) - d(a,x')| \le
d(x,x')$, so $x_n \to x$ gives $d(a,x_n) \to d(a,x)$. (This justified the limit
step in Example 3.22.) $\square$

### Example 4.4 (evaluation: continuous in $d_\infty$, discontinuous in $d_1$)

> Cited in the solution of **Exercise 10** and in Chapter 5 (§5), where the
> discontinuity is traced to its source; the seed of Chapter 8 (RKHS).

Fix $t_0 \in [a,b]$ and consider the **evaluation functional**
$\operatorname{ev}_{t_0} : C[a,b] \to \mathbb{R}$, $\operatorname{ev}_{t_0}(f) =
f(t_0)$.
- On $(C[a,b], d_\infty)$ it is continuous. We verify the $\varepsilon$–$\delta$
  condition of Proposition 4.2(2) at an arbitrary $f \in C[a,b]$: for every
  $\varepsilon>0$, take $\delta = \varepsilon$. If $d_\infty(g,f) < \delta$, then
  $|\operatorname{ev}_{t_0}(g) - \operatorname{ev}_{t_0}(f)|
  = |g(t_0) - f(t_0)| \le \sup_t |g(t)-f(t)| = d_\infty(g,f) < \varepsilon$.
  In fact $\operatorname{ev}_{t_0}$ is **Lipschitz** with constant $1$, since the
  same inequality holds with $\varepsilon$ replaced by $d_\infty(g,f)$.
- On $(C[a,b], d_1)$ it is **discontinuous**. Using the moving spikes of
  Theorem 2.6 (with $t_0 = 0$): here $f_n \to 0$ means $d_1(f_n,0) \to 0$
  (Theorem 2.6 computes $\int|f_n| = 1/(2n) \to 0$), so the limit **in this
  space** is the continuous zero function. Pointwise the spikes suggest a step
  "$1$ at $t=0$, $0$ elsewhere," but that function is not in $C[a,b]$, and in
  $d_1$ it is indistinguishable from $0$ anyway (they differ only on a set of
  measure zero). Yet $\operatorname{ev}_0(f_n) = f_n(0) = 1 \not\to 0 =
  \operatorname{ev}_0(0)$: $d_1$ declares $f_n$ close to $0$, but evaluation at
  $t=0$ does not. By Proposition 4.2(3), $\operatorname{ev}_0$ is not continuous
  on $(C[a,b], d_1)$.

$\square$

> **Reading (a preview of the whole subject).** "Read off the value at a point"
> sounds like the most innocent operation imaginable, yet on $(C[a,b],d_1)$ it is
> discontinuous: two functions can be close in $d_1$ yet have wildly different
> values at $t_0$. This is impossible in $\mathbb{R}^n$, where every linear map is
> continuous, and it is our first real taste of infinite-dimensional life
> (developed systematically in Chapter 6). The desire for spaces in which
> evaluation *is* continuous singles out the **reproducing kernel Hilbert spaces**
> of Chapter 8.

### Definition 4.5 (isometry, homeomorphism, equivalent metrics)
A bijection $f : M \to N$ is:
- an **isometry** if $d_N(f(x),f(y)) = d_M(x,y)$ for all $x,y$ (it preserves
  distance exactly);
- a **homeomorphism** if $f$ and $f^{-1}$ are both continuous (it preserves the
  topology — open sets, convergence, continuity — but not necessarily distances).

Two metrics $d, d'$ on the *same* set $M$ are **topologically equivalent** if the
identity map $(M,d) \to (M,d')$ is a homeomorphism, i.e. they have the same open
sets (equivalently, the same convergent sequences).

### Example 4.6 (equivalent metrics need not be equal)
On any metric space, $d'(x,y) = \min(d(x,y), 1)$ is a metric (Exercise 7)
topologically equivalent to $d$: for $\varepsilon<1$, $d$-balls and $d'$-balls of
radius $\varepsilon$ coincide, so the same sequences converge. Yet $d'$ is bounded
and $d$ may not be — *distances differ, topology agrees.* By contrast, Theorem 2.6
shows $d_\infty$ and $d_1$ on $C[0,1]$ are **not** topologically equivalent: they
disagree about which sequences converge. $\square$

### Proposition 4.7 (homeomorphisms preserve open and closed sets)
Let $f : M \to N$ be a homeomorphism. For every $A \subseteq M$: $A$ is closed in
$M$ if and only if $f(A)$ is closed in $N$, and $A$ is open in $M$ if and only if
$f(A)$ is open in $N$.

*Proof.* We first show $f$ maps closed sets to closed sets. Suppose $C \subseteq M$
is closed; we verify $f(C)$ is closed by the sequential criterion (Proposition
3.10(1)). Suppose $(y_n) \subseteq f(C)$ with $y_n \to y$ in $N$, and write
$y_n = f(x_n)$ with $x_n \in C$. Since $f^{-1}$ is continuous, applying it to
$y_n \to y$ gives $x_n = f^{-1}(y_n) \to f^{-1}(y) =: x$ (sequential continuity,
Proposition 4.2). The points $x_n$ lie in the closed set $C$, so its limit
satisfies $x \in C$ (Proposition 3.10(1)); hence $y = f(x) \in f(C)$. By
Proposition 3.10(1), $f(C)$ is closed.

Applying this to the homeomorphism $f^{-1} : N \to M$ shows $f^{-1}$ likewise maps
closed sets to closed sets; so if $f(A)$ is closed then $A = f^{-1}(f(A))$ is
closed (using that $f$ is a bijection, Definition 4.5), which is the converse.
This proves the closed-set equivalence. For open sets, $f$ being a bijection gives
$f(M \setminus A) = N \setminus f(A)$: if $A$ is open then $M \setminus A$ is
closed (Definition 3.3), so $N \setminus f(A)$ is closed by the closed-set case,
i.e. $f(A)$ is open; the converse follows the same way through $f^{-1}$.
$\blacksquare$

### Corollary 4.8 (Lipschitz maps are continuous)
A map $f : M \to N$ between metric spaces is **Lipschitz** if there is a constant
$L \ge 0$ with $d_N(f(x), f(y)) \le L\, d_M(x, y)$ for all $x, y \in M$. Every
Lipschitz map is continuous.

*Proof.* We verify the $\varepsilon$–$\delta$ condition of Proposition 4.2(2) at an
arbitrary $x_0 \in M$. Suppose $\varepsilon > 0$. If $L = 0$ then
$d_N(f(x), f(x_0)) \le 0 < \varepsilon$ for every $x$, so any $\delta > 0$ works.
If $L > 0$, take $\delta = \varepsilon / L$: whenever $d_M(x, x_0) < \delta$,
$$
d_N(f(x), f(x_0)) \le L\, d_M(x, x_0) < L\delta = \varepsilon .
$$
In either case Proposition 4.2(2) holds at $x_0$; as $x_0$ was arbitrary, $f$ is
continuous (Proposition 4.2). $\blacksquare$

> **Exercise 7.** Verify $d' = \min(d,1)$ satisfies (M4). (Hint: consider cases
> according to whether the terms exceed $1$.)
>
> **Exercise 8.** Show that an isometry is automatically a homeomorphism, but a
> homeomorphism need not be an isometry (give an example on $\mathbb{R}$).

---

## 5. Completeness

We now reach the property that decides whether a space is fit for analysis at all.
The trouble is that Definition 2.1 of convergence *names the limit*: to say
$x_n \to x$ we must already possess $x$. But when constructing a function as a
limit of approximations — a Fourier series, a spline fit, an iterative estimate —
we typically do **not** have the limit in advance; we only know the terms are
bunching together. We need an *internal* test for convergence.

### Definition 5.1 (Cauchy sequence)
A sequence $(x_n)$ in $(M,d)$ is **Cauchy** if for every $\varepsilon>0$ there is
$N$ such that $d(x_m, x_n) < \varepsilon$ for all $m,n \ge N$. (The terms become
arbitrarily close *to each other* — no limit is named.)

### Proposition 5.2 (convergent $\Rightarrow$ Cauchy)
Every convergent sequence is Cauchy.

*Proof.* If $x_n \to x$, given $\varepsilon>0$ pick $N$ with $d(x_n,x) <
\varepsilon/2$ for $n \ge N$. Then for $m,n \ge N$, by (M4),
$d(x_m,x_n) \le d(x_m,x) + d(x,x_n) < \varepsilon$. $\blacksquare$

### Lemma 5.3 (Cauchy + convergent subsequence)
If $(x_n)$ is Cauchy in $(M,d)$ and a subsequence $x_{n_k} \to x$, then $x_n \to x$
(to the same limit).

> **Proof-essential.** Cited in the proof of **Theorem 7.6** (compact $\iff$
> sequentially compact) and **Ch. 2, Theorem 4.3** (absolute-convergence criterion
> for completeness).

*Proof.* Given $\varepsilon>0$, pick $N$ with $d(x_m,x_n)<\varepsilon/2$ for
$m,n\ge N$, and pick $k$ with $n_k\ge N$ and $d(x_{n_k},x)<\varepsilon/2$. Then for
$n\ge N$, by (M4), $d(x_n,x)\le d(x_n,x_{n_k})+d(x_{n_k},x)<\varepsilon$.
$\blacksquare$

The converse — that every Cauchy sequence converges — is **not** automatic, and
its truth is precisely the property we want.

### Definition 5.4 (complete metric space)
$(M,d)$ is **complete** if every Cauchy sequence in $M$ converges to a point of
$M$. Symbolically,
$$
(M,d) \text{ is complete}
\;\Longleftrightarrow\;
\forall\,(x_n) \subseteq M:\;
\Big(\forall\,\varepsilon>0\;\exists\,N\;\forall\,m,n\ge N:\; d(x_m,x_n)<\varepsilon\Big)
\Longrightarrow
\Big(\exists\,x\in M:\; d(x_n,x)\to 0\Big).
$$
(The hypothesis is “$(x_n)$ is Cauchy” (Definition 5.1); the conclusion is
“$x_n \to x$ in $M$” (Definition 2.1).)

> **Reading.** A complete space has "no holes": any sequence that *deserves* to
> converge (its terms cluster) actually does, and lands inside the space.
> Incompleteness means a sequence can aim at a target that is missing — the limit
> exists in some larger world but not here.

### Example 5.5 ($\mathbb{Q}$ is incomplete; $\mathbb{R}$ is complete)

> **Proof-essential.** Cited in the proof of **Theorem 5.7** ($(C[a,b], d_\infty)$ is
> complete).

In $\mathbb{Q}$ with $d(x,y)=|x-y|$, the decimal truncations of $\sqrt 2$,
$x_n = 1.41421\ldots$ ($n$ digits), are Cauchy but converge to $\sqrt 2 \notin
\mathbb{Q}$: a hole. That $\mathbb{R}$ *is* complete is the defining property of
the reals from your analysis course (equivalent to the least-upper-bound axiom);
we take it as known. $\square$

### Theorem 5.6 ($\mathbb{R}^n$ is complete)
$(\mathbb{R}^n, d_2)$ is complete.

*Proof.* Let $(x^{(k)})$ be Cauchy in $\mathbb{R}^n$. For each coordinate $i$,
$|x^{(k)}_i - x^{(\ell)}_i| \le d_2(x^{(k)}, x^{(\ell)})$, so $(x^{(k)}_i)_k$ is
Cauchy in $\mathbb{R}$, hence converges to some $x_i$ (completeness of
$\mathbb{R}$). Let $x = (x_1,\dots,x_n)$. By Example 2.3, coordinatewise
convergence is convergence in $d_2$, so $x^{(k)} \to x \in \mathbb{R}^n$.
$\blacksquare$

The pattern of Theorem 5.6 — Cauchy in the space forces Cauchy in a known
complete space, then reassemble the limit and check it lives in the space — is the
template for every completeness proof below.

### Theorem 5.7 ($(C[a,b], d_\infty)$ is complete)
The space of continuous functions with the supremum metric is complete.

*Proof.* By Definition 5.4 we must show: every $d_\infty$-Cauchy sequence
$(f_n)$ in $C[a,b]$ converges in $d_\infty$ to some $f \in C[a,b]$ (Definition
2.1: $d_\infty(f_n,f) \to 0$).

Let $(f_n)$ be $d_\infty$-Cauchy. We build a limit function $f$, prove $f_n \to f$
in $d_\infty$, and verify $f \in C[a,b]$.

**Step 1 (define a candidate limit pointwise).** Fix $t \in [a,b]$. For all
$m,n$, $|f_n(t) - f_m(t)| \le d_\infty(f_n,f_m)$ (as in Example 2.4: one value is
bounded by the sup). Since $(f_n)$ is Cauchy, $(f_n(t))_n$ is Cauchy in
$\mathbb{R}$, hence convergent (completeness of $\mathbb{R}$, Example 5.5). Define
$$
f(t) := \lim_{n\to\infty} f_n(t).
$$
This defines a function $f : [a,b] \to \mathbb{R}$ (not yet known to be
continuous or to be the $d_\infty$-limit).

**Step 2 ($f_n \to f$ in $d_\infty$).** Let $\varepsilon > 0$. Because
$(f_n)$ is Cauchy, choose $N$ with $d_\infty(f_n,f_m) < \varepsilon$ for all
$m,n \ge N$ (Definition 5.1). Fix $n \ge N$ and $t \in [a,b]$. Suppose $\eta>0$.
By the definition of $f(t)$ choose $m \ge N$ large enough that
$|f_m(t) - f(t)| < \eta$. Then, by the triangle inequality in $\mathbb{R}$,
$$
|f_n(t) - f(t)|
\le |f_n(t) - f_m(t)| + |f_m(t) - f(t)|
< \varepsilon + \eta.
$$
Since $\eta$ was arbitrary, $|f_n(t) - f(t)| \le \varepsilon$. Because $t$ was
arbitrary, $\sup_{t \in [a,b]} |f_n(t) - f(t)| \le \varepsilon$, i.e.
$d_\infty(f_n,f) \le \varepsilon$, for all $n \ge N$. Hence $d_\infty(f_n,f) \to
0$ (Definition 2.1), so $f_n \to f$ in $d_\infty$ — uniform convergence, in the
sense of Example 2.4.

**Step 3 ($f \in C[a,b]$).**

*What is to be shown.* By Proposition 4.2(2) (with $M = [a,b]$ carrying $|y-x|$,
$N = \mathbb{R}$ carrying $|s-t|$), $f \in C[a,b]$ exactly when $f$ is continuous
at each $x_0 \in [a,b]$, i.e. when
$$
\forall\, x_0 \in [a,b]\;\forall\,\varepsilon>0\;\exists\,\delta>0:\quad
|y - x_0| < \delta \implies |f(y) - f(x_0)| < \varepsilon.
\tag{$\ast$}
$$
We prove $(\ast)$.

*Deduction.* Fix $x_0 \in [a,b]$ and $\varepsilon > 0$. Since $d_\infty(f_n,f) \to
0$ by Step 2, choose $n$ with $d_\infty(f_n,f) < \varepsilon/3$; then
$|f_n(t) - f(t)| < \varepsilon/3$ for every $t \in [a,b]$. This $f_n$ is
continuous at $x_0$, so by Proposition 4.2(2) there is $\delta > 0$ with
$$
|y - x_0| < \delta \implies |f_n(y) - f_n(x_0)| < \varepsilon/3.
$$
Now suppose $|y - x_0| < \delta$. Inserting $f_n$ and applying the triangle
inequality in $\mathbb{R}$,
$$
|f(y) - f(x_0)|
\le \underbrace{|f(y) - f_n(y)|}_{<\,\varepsilon/3}
 + \underbrace{|f_n(y) - f_n(x_0)|}_{<\,\varepsilon/3}
 + \underbrace{|f_n(x_0) - f(x_0)|}_{<\,\varepsilon/3}
< \varepsilon,
$$
the first and third terms bounded by $d_\infty(f_n,f) < \varepsilon/3$ and the
middle by the choice of $\delta$.

*Conclusion.* The displayed $\delta$ witnesses the implication in $(\ast)$ at
$x_0$ for the given $\varepsilon$. Since $\varepsilon>0$ and $x_0 \in [a,b]$ were
arbitrary, $(\ast)$ holds, so $f$ is continuous on $[a,b]$; that is, $f \in
C[a,b]$, as was to be shown.

**Conclusion.** The Cauchy sequence $(f_n)$ converges in $d_\infty$ to a point
$f \in C[a,b]$. Therefore $(C[a,b], d_\infty)$ is complete (Definition 5.4).
$\blacksquare$

> **Reading.** Step 3 is the crux: the limit *stays continuous*, so it remains in
> $C[a,b]$. The sup-metric and continuity are compatible. The next theorem shows
> the $L^1$-metric and continuity are **not** — and that single incompatibility
> reshapes the whole book.

### The decisive negative result

### Theorem 5.8 ($(C[0,1], d_1)$ is **not** complete)
Recall (Example 1.9) that on $C[0,1]$,
$$
d_1(f,g) = \int_0^1 |f(t) - g(t)|\,dt .
$$
There is a $d_1$-Cauchy sequence of continuous functions on $[0,1]$ with no limit
in $C[0,1]$.

*Proof.* Define continuous "ramps" climbing from $0$ to $1$ ever more steeply
across the midpoint:
$$
f_n(t) = \begin{cases}
0, & 0 \le t \le \tfrac12,\\[2pt]
n\big(t - \tfrac12\big), & \tfrac12 \le t \le \tfrac12 + \tfrac1n,\\[2pt]
1, & \tfrac12 + \tfrac1n \le t \le 1.
\end{cases}
$$
Let $s$ be the step function $s(t) = 0$ on $[0,\tfrac12]$ and $s(t)=1$ on
$(\tfrac12, 1]$ (note $s \notin C[0,1]$, but $s$ is integrable). The functions
$f_n$ and $s$ agree except on $[\tfrac12, \tfrac12 + \tfrac1n]$, where both lie in
$[0,1]$, so
$$
\int_0^1 |f_n - s|\,dt \le \int_{1/2}^{1/2 + 1/n} 1 \,dt = \frac1n.
$$
*Cauchy:* $d_1(f_n,f_m) \le \int|f_n - s| + \int|s - f_m| \le \tfrac1n + \tfrac1m
\to 0$. So $(f_n)$ is $d_1$-Cauchy. *No continuous limit:* suppose $g \in C[0,1]$
with $d_1(f_n, g) \to 0$. Then
$\int_0^1 |g - s| \le \int|g - f_n| + \int|f_n - s| \to 0$, so $\int_0^1 |g - s| =
0$. On $[0,\tfrac12)$ this forces $\int_0^{1/2}|g| = 0$ with $g$ continuous, hence
$g \equiv 0$ there (by the Example 1.9 argument), and by continuity $g(\tfrac12) =
0$. On $(\tfrac12, 1]$ likewise $g \equiv 1$, and by continuity $g(\tfrac12) = 1$.
Thus $g(\tfrac12) = 0$ and $g(\tfrac12) = 1$ — impossible. So no such $g$ exists.
$\blacksquare$

> **Reading (for the theorist — completeness is a property of the *metric*).**
> The *same set* $C[0,1]$ is complete under $d_\infty$ (Theorem 5.7) and
> incomplete under $d_1$ (Theorem 5.8). Completeness is not a property of a set of
> functions; it is a property of the set *together with its metric*. The
> Cauchy ramps "want" to converge to the step function $s$, but $s$ is the wrong
> kind of object for $C[0,1]$: it is discontinuous. The space is too small for its
> own Cauchy sequences.
>
> **In practice.** This is exactly why the integral-based ($L^2$, $L^1$) function
> spaces that dominate FDA cannot be built from continuous functions alone. To get
> a *complete* space under an integral metric we must (a) enlarge the class of
> functions beyond continuous ones, and (b) upgrade the integral so that limits
> behave — these are the **Lebesgue measurable functions** and the **Lebesgue
> integral** of Chapter 5. The single theorem you have just read is the reason
> measure theory enters this book at all.

> **Exercise 9.** Show $(0,1]$ with the usual metric is incomplete by exhibiting a
> Cauchy sequence with no limit in $(0,1]$. Then show $[0,1]$ *is* complete (use
> that it is closed in the complete space $\mathbb{R}$ — see Proposition 5.9).
>
> **Exercise 10.** Where does the proof of Theorem 5.7 break down if we try to run
> it for $d_1$ in place of $d_\infty$? (Pin the failure to a specific step.)

### Proposition 5.9 (completeness passes to closed subspaces)
Let $(M,d)$ be complete and $S \subseteq M$. Then $(S, d)$ is complete if and only
if $S$ is closed in $M$.

*Proof.* ($\Leftarrow$) Let $S$ be closed and $(x_n)$ Cauchy in $S$. It is Cauchy
in the complete space $M$, so $x_n \to x \in M$; closedness of $S$ and
Proposition 3.10(1) give $x \in S$. ($\Rightarrow$) Let $S$ be complete and
$x \in \bar S$; by Proposition 3.10(2) there are $x_n \in S$ with $x_n \to x$. A
convergent sequence is Cauchy (Proposition 5.2), so by completeness of $S$ it
converges *in $S$*, and by uniqueness of limits (Proposition 2.2) its limit is
$x$; hence $x \in S$. So $\bar S \subseteq S$, i.e. $S$ is closed. $\blacksquare$

---

## 6. Completion: filling the holes

Theorem 5.8 leaves a constructive question: given an incomplete space, can we
always *add* the missing limits to obtain a complete one — without disturbing the
points we already have? Yes, and the construction is the abstract version of
building $\mathbb{R}$ from $\mathbb{Q}$.

### Theorem 6.1 (existence and uniqueness of the completion)

> **⏭️ Proof skippable (statement is load-bearing — keep it).** Later chapters cite
> only the *statement and uniqueness* of the completion (Ch2 §6; Ch5 Cor 7.2, where
> $L^p$ is identified as *the* completion of $C[a,b]$), and $L^p$ is built
> concretely in Ch5 regardless. You may skip the abstract construction proof below,
> but do **not** cut the statement.

For every metric space $(M,d)$ there is a complete metric space
$(\widehat M, \widehat d)$ and an isometry $\iota : M \to \widehat M$ whose image
$\iota(M)$ is **dense** in $\widehat M$ (Definition 3.12).
Moreover, if $(\widehat M', \widehat d')$ is another complete metric space with an
isometry $\iota' : M \to \widehat M'$ and dense image, then there is a **unique
isometry** $\xi : \widehat M \to \widehat M'$ making the diagram commute:
$$
\begin{CD}
M @>\iota>> \widehat M \\
@V{\iota'}VV @VV{\xi}V \\
\widehat M' @= \widehat M'
\end{CD}
\qquad\text{i.e.}\quad \xi \circ \iota = \iota'.
$$
We call $\widehat M$ the **completion** of $M$.

*Proof (sketch — the idea matters more than the bookkeeping).* Call two Cauchy
sequences $(x_n), (y_n)$ in $M$ *equivalent* if $d(x_n,y_n) \to 0$; this is an
equivalence relation (uses (M4)). Let $\widehat M$ be the set of equivalence
classes, and define
$$
\widehat d\big([(x_n)], [(y_n)]\big) = \lim_{n} d(x_n, y_n),
$$
the limit existing because $\big(d(x_n,y_n)\big)$ is Cauchy in $\mathbb{R}$ (by the
reverse triangle inequality) and independent of representatives. One checks
$\widehat d$ is a metric, that $\iota(x) = [(x,x,x,\dots)]$ (constant sequences) is
an isometry, that $\iota(M)$ is dense in $\widehat M$ (Definition 3.12; a class
$[(x_n)]$ is the limit of the constants $\iota(x_n)$), and that $\widehat M$ is complete (a Cauchy sequence of
classes is approximated by constants, which assemble into a representing Cauchy
sequence).

*Uniqueness (categorical view).* Any two completions $(\widehat M,\iota)$ and
$(\widehat M',\iota')$ as above are isometric via a map $\xi$ commuting with the
embeddings of $M$. On the dense subset $\iota(M) \subset \widehat M$, define
$\xi(\iota(x)) := \iota'(x)$; this is a well-defined isometry. A uniformly
continuous map on a dense subset of a complete space extends uniquely to the whole
space, giving $\xi : \widehat M \to \widehat M'$; the extension is still an
isometry, and any other $\xi'$ with $\xi' \circ \iota = \iota'$ must agree with
$\xi$ on $\iota(M)$, hence everywhere. So the completion is **unique up to a
unique** commuting isometry — the usual universal-property formulation: $\widehat
M$ is the "smallest" complete metric space receiving $M$ isometrically, and any
other complete extension of $M$ factors through it. $\blacksquare$

> **Reading (where $L^2$ comes from).** This is the official birth certificate of
> the spaces we will use. The completion of $C[a,b]$ under the $d_1$-metric is the
> Lebesgue space $L^1[a,b]$; under the analogous quadratic metric
> $d_2(f,g) = \big(\int_a^b |f-g|^2\big)^{1/2}$ it is **$L^2[a,b]$**, the central
> Hilbert space of this book (Chapters 3, 5). The "missing limits" we adjoin are
> the (equivalence classes of) Lebesgue-integrable functions. So $L^2$ is not an
> arbitrary definition handed down from on high; it is *forced* — it is the
> smallest complete space containing the continuous functions under the quadratic
> integral metric. (The precise properties we assume of $L^2[a,b]$ before its
> Chapter 5 construction are collected in Assumption 3.3 of Chapter 3.)

---

## 7. Compactness

The last great property. In $\mathbb{R}^n$, "closed and bounded" was the magic
phrase guaranteeing that sequences cluster and continuous functions attain their
extremes — the engine behind existence of solutions, estimators, and optima. We
isolate the property responsible, see that it survives to function spaces in
spirit, but discover it is *much rarer* there. This rarity is the third pillar of
the chapter and a recurring theme of the book.

### Definition 7.1 (open cover, compactness)
An **open cover** of $K \subseteq M$ is a family $\{U_i\}_{i\in I}$ of open sets
with $K \subseteq \bigcup_{i} U_i$. A **subcover** is a subfamily that still
covers $K$. The set $K$ is **compact** if every open cover of $K$ has a *finite*
subcover.

### Definition 7.2 (sequential compactness)
$K \subseteq M$ is **sequentially compact** if every sequence in $K$ has a
subsequence converging to a point of $K$.

These two formulations of "no room to escape" coincide for metric spaces — a
theorem we will use freely in both directions.

### Lemma 7.3 (subsequence vs. balls)
Let $(x_n)$ be a sequence in a metric space $(M,d)$ and $y \in M$. No subsequence
of $(x_n)$ converges to $y$ if and only if there exists $r>0$ such that $B(y,r)$
contains $x_n$ for only finitely many $n$.

*Proof.* ($\Rightarrow$) Suppose, for contradiction, that no such $r$ exists: for
every $k \ge 1$, the ball $B(y,1/k)$ contains $x_n$ for infinitely many $n$.
Choose $n_1$ with $d(x_{n_1},y)<1$. Having chosen $n_{k-1}$, the ball
$B(y,1/k)$ still contains infinitely many indices $n$ (only finitely many $n \le
n_{k-1}$ are excluded), so pick $n_k > n_{k-1}$ with $d(x_{n_k},y)<1/k$.
Inductively $(n_k)$ is strictly increasing and $d(x_{n_k},y)<1/k \to 0$, so
$x_{n_k} \to y$ — a subsequence converging to $y$, contradicting the hypothesis.
($\Leftarrow$) If $B(y,r)$ contains $x_n$ for only finitely many $n$, then every
tail of $(x_n)$ eventually lies outside $B(y,r)$, so no subsequence can converge
to $y$. $\blacksquare$

### Definition 7.4 (bounded set, diameter)
A subset $A \subseteq M$ is **bounded** if it is contained in some open ball:
$A \subseteq B(x_0, R)$ for some $x_0 \in M$ and $R>0$. Its **diameter** is
$$
\operatorname{diam} A = \sup_{x,y \in A} d(x,y) \in [0,\infty].
$$
For non-empty $A$, boundedness is equivalent to $\operatorname{diam} A < \infty$:
if $A \subseteq B(x_0,R)$ then $\operatorname{diam} A \le 2R$ by (M4), and
conversely $A \subseteq B(a,\operatorname{diam} A + 1)$ for any $a \in A$.

### Definition 7.5 (totally bounded)
A subset $K$ of a metric space is **totally bounded** if for every $\varepsilon>0$
there are finitely many points $x_1,\dots,x_n \in K$ with
$K \subseteq \bigcup_{i=1}^n B(x_i,\varepsilon)$. (Such a finite family is an
**$\varepsilon$-net** for $K$.)

### Theorem 7.6 (compact $\iff$ sequentially compact, in metric spaces)
For a subset $K$ of a metric space, compactness and sequential compactness are
equivalent.

*Proof.*

**($\Rightarrow$) Compact $\Rightarrow$ sequentially compact.** Let $K$ be compact
and $(x_n) \subseteq K$. Suppose, for contradiction, that $(x_n)$ has no
subsequence converging to a point of $K$. Then for each $y \in K$ Lemma 7.3
provides $r_y>0$ with $d(x_n,y)<r_y$ for only finitely many $n$. The balls
$\{B(y,r_y):y\in K\}$ cover $K$, so compactness gives a finite subcover
$B(y_1,r_{y_1}),\dots,B(y_k,r_{y_k})$. These together contain $x_n$ for only
finitely many indices $n$ — impossible, since every $x_n$ lies in $K$ and the
sequence is infinite. Hence a convergent subsequence exists.

**($\Leftarrow$) Sequentially compact $\Rightarrow$ compact.** Let $K$ be
sequentially compact. We show $K$ is totally bounded and complete (as a subspace
of $M$), then that these force every open cover to have a finite subcover.

*Step 1 (total boundedness).* We must show that for every $\varepsilon>0$ there is
a finite $\varepsilon$-net for $K$. We argue by contradiction: assume there exists $\varepsilon>0$ where no finite family $\{x_1,\dots,x_n\}\subseteq K$ covers
$K$ by $\varepsilon$-balls.

*Building an $\varepsilon$-separated sequence.* We may assume $K\neq\varnothing$:
if $K=\varnothing$, total boundedness, sequential compactness, and compactness all
hold vacuously, so the theorem is automatic. Pick $x_1\in K$ arbitrarily.
Having chosen $x_1,\dots,x_{n-1}$, the finite set $\{x_1,\dots,x_{n-1}\}$ cannot
be an $\varepsilon$-net (it is finite, and we assumed no finite $\varepsilon$-net
exists), so some $y\in K$ lies outside $\bigcup_{m=1}^{n-1}B(x_m,\varepsilon)$.
Choose $x_n:=y$. Then $d(x_n,x_m)\ge\varepsilon$ for all $m<n$. Repeating this
gives a sequence $(x_n)\subseteq K$ in which any two distinct terms are at least
$\varepsilon$ apart.

*No subsequence can converge.* Let $(x_{n_k})$ be any subsequence. Its terms are
distinct and pairwise at distance $\ge\varepsilon$, so $(x_{n_k})$ is not Cauchy;
since every convergent sequence is Cauchy (Proposition 5.2), it does not converge.
Thus $(x_n)$ has no convergent subsequence, contradicting sequential compactness.
Therefore a finite $\varepsilon$-net exists, and $K$ is totally bounded.

*Step 2 (completeness).* Let $(x_n)$ be Cauchy in $K$. Sequential compactness
gives a subsequence $x_{n_k} \to x \in K$. By Lemma 5.3, $x_n \to x \in K$, so $K$ is complete.

*Step 3 (a countable subcover).* By total boundedness (Step 1), for each $k\ge1$ pick a
finite $(1/k)$-net $\mathcal{N}_k\subseteq K$ and set
$D:=\bigcup_{k\ge1}\mathcal{N}_k$. Then $D$ is countable (a countable union of
finite sets). To see $D$ is dense in $K$ (Definition 3.12), fix $x\in K$
and $r>0$. Choose $k>1/r$ and $q\in\mathcal{N}_k$ with $x\in B(q,1/k)$; then
$q\in D$ and $d(x,q)<1/k<r$, so $B(x,r)\cap D\neq\varnothing$. By Corollary 3.11,
$x\in\bar D$. So $K$ is separable (Definition 3.18).

Equip $K$ with the subspace topology from $(M,d)$ (Definition 3.13); by
Proposition 3.15 this agrees with the metric topology on $(K,d|_{K\times K})$.
Enumerate $D=\{q_j\}_{j\ge1}$. Proposition 3.19 applied to $(K,d|_{K\times K})$
with dense subset $D$ gives a countable basis
$\mathcal{B}=\{B(q_j,1/m): j,m\ge1\}$ for the topology on $K$; thus $K$ is second
countable. Now let $\{U_\alpha\}$ be an open cover of $K$ in $M$ (Definition 7.1).
Then $\{U_\alpha \cap K\}$ is an open cover of $K$ in the subspace topology, since
each $U_\alpha \cap K$ is open in $K$ and $\bigcup_\alpha (U_\alpha \cap K)
= (\bigcup_\alpha U_\alpha) \cap K = K$. By Proposition 3.21 (Lindelöf), there is a
countable subfamily $\{U_{\alpha_n} \cap K\}_{n\ge1}$ still covering $K$. Then
$\{U_{\alpha_n}\}_{n\ge1}$ is a **countable** subcover of the original cover
(renaming $U_{\alpha_n}=:U_n$).

*Step 4 (finite subcover).* Suppose $\{U_n\}_{n\ge1}$ covers $K$ but no finite
subfamily does. Then for each $n$ the set $K\setminus(U_1\cup\cdots\cup U_n)$ is
nonempty; pick $x_n$ there. Sequential compactness gives $x_{n_k}\to x\in K$.
Choose $m$ with $x\in U_m$. Since $U_m$ is open, $B(x,r)\subseteq U_m$ for some
$r>0$. For large $k$, $x_{n_k}\in B(x,r)\subseteq U_m$. But $n_k\ge m$ forces
$x_{n_k}\notin U_m$, contradiction. Hence $U_1,\dots,U_N$ cover $K$ for some
$N$, and $K$ is compact. $\blacksquare$

> **Reading.** The forward direction uses open covers; the converse uses
> sequences until the last step, where total boundedness yields a countable dense
> set, hence a countable basis (Proposition 3.19) and a countable subcover via
> Lindelöf (Proposition 3.21), reducing the problem to a diagonal sequence
> argument. We will use the equivalence as a black box later; the sequential
> formulation is the one that survives in infinite dimensions.

### Theorem 7.7 (Bolzano–Weierstrass / Heine–Borel in $\mathbb{R}^n$)
A subset of $\mathbb{R}^n$ is compact if and only if it is closed and bounded.

*Proof.* ($\Rightarrow$) A compact set is sequentially compact (Theorem 7.6),
hence bounded (else a sequence with $d(x_n, x_0) \to \infty$ has no convergent
subsequence) and closed (a limit of points of $K$ is the limit of a convergent
subsequence, which lies in $K$). ($\Leftarrow$) This is the Bolzano–Weierstrass
theorem from analysis: a bounded sequence in $\mathbb{R}^n$ has a convergent
subsequence (bisect a box containing the sequence repeatedly; one half always
holds infinitely many terms), and if $K$ is closed the limit lies in $K$. So $K$
is sequentially compact, hence compact. $\blacksquare$

Now the surprise the Prologue promised. In infinite dimensions, "closed and
bounded" is **no longer enough** for compactness.

### Theorem 7.8 (the closed unit ball of $C[0,1]$ is not compact)
In $(C[0,1], d_\infty)$, the closed ball $\bar B(0,1) = \{f : d_\infty(f,0) \le 1\}$
is closed and bounded but **not** compact.

*Proof.* Closed (Example 3.22) and bounded (by definition, diameter $\le 2$). For
non-compactness we exhibit a sequence in $\bar B(0,1)$ with no convergent
subsequence. Let $g_n$ be the tent of height $1$ supported on
$[\tfrac{1}{n+1}, \tfrac1n]$:
$$
g_n(t) = \max\!\Big(0,\; 1 - 2(n+1)n\,\big|\,t - c_n\,\big|\Big),
\qquad c_n = \tfrac12\big(\tfrac{1}{n+1} + \tfrac1n\big),
$$
a continuous bump peaking at $1$ at the midpoint $c_n$ of its interval and $0$
outside it. Distinct supports $[\tfrac{1}{n+1},\tfrac1n]$ overlap at most in a
shared endpoint, where both bumps vanish; so for
$n \ne m$ the peak of $g_n$ sits where $g_m = 0$ (and vice versa), giving
$$
d_\infty(g_n, g_m) = \sup_t |g_n(t) - g_m(t)| = 1.
$$
Every $g_n \in \bar B(0,1)$. But any subsequence has all pairwise distances equal
to $1$, so it is not Cauchy, hence (Proposition 5.2) not convergent. Thus no
convergent subsequence exists, and $\bar B(0,1)$ fails sequential compactness;
by Theorem 7.6 it is not compact. $\blacksquare$

> **Reading (for the theorist — why infinite dimension is different).** The
> bumps $g_n$ march off to "different directions" forever without piling up: there
> is endless room to spread out. This is impossible in $\mathbb{R}^n$, where only
> finitely many directions exist and a bounded sequence must crowd together. In
> fact this failure is *characteristic*: a normed space has compact closed unit
> ball **if and only if** it is finite-dimensional (Riesz's lemma, Chapter 2). The
> moral for the rest of the book: in infinite dimensions, boundedness no longer
> buys you a convergent subsequence, so the existence of optima — a best
> approximation, a maximum-likelihood fit, a mean shape — is a theorem to be
> proved, not a reflex. The two repairs we will use are **convexity + completeness**
> (the projection theorem, Chapter 3) and **compact operators** (Chapter 7).

What property *does* characterize compact sets of functions? Boundedness must be
supplemented by a uniform control on oscillation.

### Theorem 7.9 (Arzelà–Ascoli)

> **Skippable (fast-track to FDA/EFDA).** Not cited in any later proof, and its
> proof is already omitted here. The compactness fact the rest of the book uses is
> the *failure* of compactness in infinite dimensions (Thm 7.8), not this positive
> criterion. Keep Thm 7.6–7.8: they feed Heine–Borel (Thm 7.7) and Riesz's lemma,
> which are cited in Ch2 and Ch7.

A subset $K \subseteq (C[a,b], d_\infty)$ has compact closure if and only if it is
**(i) bounded** ($\sup_{f\in K} d_\infty(f,0) < \infty$) and **(ii)
equicontinuous**: for every $\varepsilon>0$ there is $\delta>0$ such that
$|s - t| < \delta \implies |f(s) - f(t)| < \varepsilon$ for *all* $f \in K$
simultaneously.

*Proof.* Omitted (a diagonal-subsequence argument; see any analysis text). We
state it because it is *the* compactness criterion in function spaces and we will
invoke its spirit later. The bumps $g_n$ of Theorem 7.8 violate (ii): near their
peaks they oscillate by $1$ over intervals shrinking to $0$, so no single $\delta$
works for all $n$ — which is exactly why they failed to cluster. $\blacksquare$

> **Reading.** Compactness in $C[a,b]$ = bounded **plus** "uniformly wiggle-free."
> Equicontinuity is the missing ingredient, and it is precisely the kind of
> smoothness control that regularization and smoothing impose on estimated curves
> in Chapter 11 — one reason those methods restore the good behavior that raw
> infinite-dimensional spaces lack.

Finally, the payoff that makes compactness worth all this: continuous functions on
compact sets attain their extremes. This is the existence guarantee behind every
optimization in Parts II and III.

### Theorem 7.10 (continuous image of a compact set; extreme value theorem)
Let $K \subseteq M$ be compact and $f : K \to N$ continuous. Then $f(K)$ is
compact. In particular, if $N = \mathbb{R}$, then $f$ is bounded on $K$ and
**attains** its supremum and infimum.

*Proof.* Let $\{V_\alpha\}$ be an open cover of $f(K)$ in $N$. By continuity of
$f : K \to N$ (Definition 4.1, with $K$ carrying the subspace topology from
Proposition 3.15), each $f^{-1}(V_\alpha)$ is open in $K$. If $x \in K$, then
$f(x) \in f(K) \subseteq \bigcup_\alpha V_\alpha$, so $x \in \bigcup_\alpha
f^{-1}(V_\alpha)$; thus $\{f^{-1}(V_\alpha)\}$ is an open cover of $K$. Since
$K$ is compact (Definition 7.1), finitely many suffice:
$K \subseteq f^{-1}(V_{\alpha_1}) \cup \cdots \cup f^{-1}(V_{\alpha_k})$. Applying
$f$ gives $f(K) \subseteq V_{\alpha_1} \cup \cdots \cup V_{\alpha_k}$, so $f(K)$ is
compact.

For $N = \mathbb{R}$: $f(K)$ is a compact subset of $\mathbb{R}$, hence closed and
bounded (Theorem 7.7). Being non-empty and bounded above, $f(K)$ has a finite
supremum $S = \sup f(K)$; every interval $(S-\varepsilon, S+\varepsilon)$ contains
a point of $f(K)$ — otherwise $S-\varepsilon$ would be a smaller upper bound — so
$S \in \overline{f(K)}$ by the Corollary 3.11. As $f(K)$ is closed,
$\overline{f(K)} = f(K)$, whence $S = f(x^\star)$ for some $x^\star \in K$.
Likewise for the infimum. $\blacksquare$

> **Reading (this is why we cared).** Theorem 7.10 (with $K = [a,b]$) is the source
> of the "$\max$/$\sup$ is attained" facts we used freely in Examples 1.8 and 4.4.
> More importantly, it is the prototype of every *existence-of-optimizer* argument
> to come: to know a best alignment, a Karcher mean, or a least-squares fit
> *exists*, we will find a compact set on which a continuous objective lives and
> invoke this theorem. Theorem 7.8 is the warning that in infinite dimensions we
> cannot get that compact set for free.

> **Exercise 11 (\*necessary).** Prove that a compact subset of any metric space is closed and
> bounded (the easy half of Heine–Borel, valid in general).
>
> **Exercise 12.** Use Theorem 7.10 to prove that a continuous function
> $f : [a,b] \to \mathbb{R}$ is uniformly continuous. (Hint: if not, produce
> $x_n, y_n$ with $|x_n - y_n| \to 0$ but $|f(x_n)-f(y_n)| \ge \varepsilon$, then
> extract a convergent subsequence of $(x_n)$.)

### Proposition 7.11 (isometries preserve boundedness)
Let $f : M \to N$ be an isometry. Then $f$ maps bounded sets to bounded sets, and
so does its inverse $f^{-1}$.

*Proof.* Suppose $A \subseteq M$ is bounded, say $A \subseteq B(x_0, R)$ for some
$x_0 \in M$ and $R > 0$ (Definition 7.4). For each $x \in A$, distance
preservation gives $d_N(f(x), f(x_0)) = d_M(x, x_0) < R$ (Definition 4.5), so
$f(A) \subseteq B(f(x_0), R)$; hence $f(A)$ is bounded. Being a bijection that
preserves distance, $f$ has inverse $f^{-1} : N \to M$ which is again an isometry,
so the same argument shows $f^{-1}$ maps bounded sets to bounded sets.
$\blacksquare$

---

## 8. The complex scalars

Everything so far concerned arbitrary metric spaces, so nothing in this chapter
needs revisiting; but our concrete examples — $\mathbb{R}^n$, $C[a,b]$ — were
built over the *real* numbers. From Chapter 2 onward every space carries a field
of **scalars** $\mathbb{F}$, which is either $\mathbb{R}$ or $\mathbb{C}$, and
the complex case is not a luxury: the Fourier basis of Chapter 4 and the
spectral theory of Chapter 7 live naturally over $\mathbb{C}$. This section
records, with proofs, **every fact about $\mathbb{C}$ that the remainder of the
book uses**. The four propositions below are necessary — each is cited later —
and they are sufficient: no later argument will need anything more about complex
numbers. A reader who prefers to work over $\mathbb{R}$ may read
$\overline{z} = z$ throughout the book, and every statement collapses to a
known real one.

Recall the notation: a complex number is $z = a + bi$ with $a, b \in \mathbb{R}$;
its **real and imaginary parts** are $\mathrm{Re}\,z = a$ and
$\mathrm{Im}\,z = b$, its **conjugate** is $\overline{z} = a - bi$, and its
**modulus** is $|z| = \sqrt{a^2 + b^2}$. For real $z$ the modulus is the
absolute value, so the notation $|\cdot|$ is unambiguous over $\mathbb{F}$.

### Proposition 8.1 (arithmetic of conjugate and modulus)
For all $z, w \in \mathbb{C}$:

1. **(Conjugation respects the operations.)** $\overline{z + w} = \overline{z} +
   \overline{w}$, $\overline{zw} = \overline{z}\,\overline{w}$,
   $\overline{\overline{z}} = z$, and $\mathrm{Re}\,z = \tfrac12(z +
   \overline{z})$, $\mathrm{Im}\,z = \tfrac1{2i}(z - \overline{z})$.
2. **(Modulus via conjugate; multiplicativity.)** $z\overline{z} = |z|^2$,
   $|\overline{z}| = |z|$, and $|zw| = |z|\,|w|$.
3. **(Component bounds.)** $|\mathrm{Re}\,z| \le |z|$ and $|\mathrm{Im}\,z| \le
   |z|$; in particular $\mathrm{Re}\,z \le |z|$.
4. **(Triangle inequality.)** $|z + w| \le |z| + |w|$; iterating,
   $\big|\sum_{i=1}^k z_i\big| \le \sum_{i=1}^k |z_i|$; and the reverse form
   $\big|\,|z| - |w|\,\big| \le |z - w|$.

*Proof.* We must verify (1)–(4) for arbitrary $z = a + bi$ and $w = c + di$
with $a, b, c, d \in \mathbb{R}$.

(1) $\overline{z+w} = (a+c) - (b+d)i = \overline{z} + \overline{w}$. Since
$zw = (ac - bd) + (ad + bc)i$, both $\overline{zw}$ and
$\overline{z}\,\overline{w} = (a - bi)(c - di)$ equal $(ac - bd) - (ad + bc)i$.
Next, $\overline{\overline{z}} = a + bi = z$; and $\tfrac12(z + \overline{z}) =
a = \mathrm{Re}\,z$, $\tfrac1{2i}(z - \overline{z}) = \tfrac{2bi}{2i} = b =
\mathrm{Im}\,z$.

(2) $z\overline{z} = (a+bi)(a-bi) = a^2 + b^2 = |z|^2$, and $|\overline{z}| =
\sqrt{a^2 + (-b)^2} = |z|$. For multiplicativity: by (1) and the identity just
proved, $|zw|^2 = zw\,\overline{zw} = (z\overline{z})(w\overline{w}) =
|z|^2|w|^2$; taking square roots of non-negative reals gives $|zw| = |z||w|$.

(3) $|\mathrm{Re}\,z| = \sqrt{a^2} \le \sqrt{a^2 + b^2} = |z|$, and likewise for
$\mathrm{Im}\,z$; finally $\mathrm{Re}\,z \le |\mathrm{Re}\,z| \le |z|$.

(4) By (1) and (2),
$$
|z+w|^2 = (z+w)(\overline{z} + \overline{w})
= z\overline{z} + z\overline{w} + w\overline{z} + w\overline{w}
= |z|^2 + 2\,\mathrm{Re}(z\overline{w}) + |w|^2 ,
$$
since $w\overline{z} = \overline{z\overline{w}}$ by (1), and $u + \overline{u}
= 2\,\mathrm{Re}\,u$ by (1). By (3) and (2), $\mathrm{Re}(z\overline{w}) \le
|z\overline{w}| = |z||w|$, so $|z+w|^2 \le (|z| + |w|)^2$; take square roots.
The iterate follows by induction on $k$. For the reverse form, $|z| =
|(z-w) + w| \le |z-w| + |w|$ gives $|z| - |w| \le |z-w|$; exchanging $z$ and $w$
gives the other bound, exactly as in Proposition 1.10(2). $\blacksquare$

### Proposition 8.2 ($\mathbb{C}$ is $\mathbb{R}^2$ as a metric space; completeness and Heine–Borel)
On $\mathbb{F}^n$ define $d_2(z,w) = \big(\sum_{j=1}^n |z_j - w_j|^2\big)^{1/2}$
(for $\mathbb{F} = \mathbb{R}$ this is Example 1.5). The map $\iota(z) =
(\mathrm{Re}\,z,\ \mathrm{Im}\,z)$ is a bijection of $\mathbb{C}$ onto
$\mathbb{R}^2$ with
$$
|z - w| = d_2\big(\iota(z), \iota(w)\big) \qquad (z, w \in \mathbb{C}),
$$
so $d_2$ is a metric on $\mathbb{C}$ and $\iota$ is an isometry (Definition
4.5); applying $\iota$ in each coordinate makes $(\mathbb{C}^n, d_2)$ isometric
to $(\mathbb{R}^{2n}, d_2)$ (Exercise 13). Consequently:

1. a sequence converges in $\mathbb{C}$ iff its real and imaginary parts
   converge in $\mathbb{R}$;
2. $\mathbb{C}$ is complete; more generally $(\mathbb{F}^n, d_2)$ is complete;
3. **(Heine–Borel over $\mathbb{F}$.)** A subset of $(\mathbb{F}^n, d_2)$ is
   compact iff it is closed and bounded.

*Proof.* $\iota$ is a bijection, with inverse $(a,b) \mapsto a + bi$. Suppose
$z = a + bi$ and $w = c + di$. Then, by the definition of the modulus,
$$
|z - w|^2 = (a-c)^2 + (b-d)^2 = d_2\big(\iota(z), \iota(w)\big)^2 .
$$
This identity transports the metric axioms, which $d_2$ satisfies on
$\mathbb{R}^2$ (Example 1.5), back to $\mathbb{C}$; and it says precisely that
the bijection $\iota$ preserves distances, i.e. is an isometry (Definition 4.5).
The same computation in each coordinate handles $\mathbb{C}^n$ (Exercise 13).
By Exercise 8, these isometries and their inverses are homeomorphisms.

(1) By Exercise 8, $z_n \to z$ in $\mathbb{C}$ iff $\iota(z_n) \to \iota(z)$ in
$\mathbb{R}^2$, which by Example 2.3 holds iff both coordinates converge — that
is, iff $\mathrm{Re}\,z_n \to \mathrm{Re}\,z$ and $\mathrm{Im}\,z_n \to
\mathrm{Im}\,z$.

(2) We must show every Cauchy sequence in $(\mathbb{F}^n, d_2)$ converges. For
$\mathbb{F} = \mathbb{R}$ this is Theorem 5.6. Suppose $(z^{(k)})$ is Cauchy in
$(\mathbb{C}^n, d_2)$. Its image under the isometry above is Cauchy in
$\mathbb{R}^{2n}$ (the distances are equal, Definition 5.1), hence converges to
some $x \in \mathbb{R}^{2n}$ (Theorem 5.6); applying the inverse isometry,
$z^{(k)}$ converges to the point corresponding to $x$ (Exercise 8). The case
$n = 1$ is the completeness of $\mathbb{C}$.

(3) For $\mathbb{F} = \mathbb{R}$ this is Theorem 7.7. Over $\mathbb{C}$: the
isometry $\iota$ and its inverse preserve closed sets (they are homeomorphisms —
Proposition 4.7), bounded sets (Proposition 7.8), and compact sets (continuous
images of compact sets are compact, Theorem 7.10). Hence $A \subseteq
\mathbb{C}^n$ is compact iff $\iota(A) \subseteq \mathbb{R}^{2n}$ is compact,
and is closed and bounded iff $\iota(A)$ is; Theorem 7.7 in $\mathbb{R}^{2n}$
completes the equivalence. $\blacksquare$

> **Reading.** This is why the complex case costs nothing new: *metrically*,
> $\mathbb{C}$ **is** the Euclidean plane, and every theorem of this chapter
> applies to it as such. What the plane does not have is the multiplication and
> conjugation — the algebra that Proposition 8.1 supplied.

### Proposition 8.3 (spaces of $\mathbb{F}$-valued continuous functions)
Let $C([a,b], \mathbb{F})$ denote the set of continuous functions $f : [a,b]
\to \mathbb{F}$ (Definition 4.1, with $\mathbb{F}$ carrying the metric of
Proposition 8.2; for $\mathbb{F} = \mathbb{R}$ this is the $C[a,b]$ of Example
1.8). Then:

1. if $f \in C([a,b], \mathbb{F})$, then $|f| : [a,b] \to \mathbb{R}$ is
   continuous, and $\sup_{t}|f(t)|$ is finite and attained;
2. $d_\infty(f,g) = \max_{t}|f(t) - g(t)|$ is a metric on $C([a,b],
   \mathbb{F})$, and $\big(C([a,b], \mathbb{F}),\ d_\infty\big)$ is
   **complete**;
3. $d_1(f,g) = \int_a^b |f - g|$ is a metric on $C([a,b], \mathbb{F})$.

*Proof.* (1) We verify the sequential criterion (Proposition 4.2(3)) for $|f|$.
Suppose $t_n \to t$ in $[a,b]$. Then $f(t_n) \to f(t)$ (Proposition 4.2(3) for
$f$), and by the reverse form of the triangle inequality (Proposition 8.1(4)),
$\big|\,|f(t_n)| - |f(t)|\,\big| \le |f(t_n) - f(t)| \to 0$; so $|f|(t_n) \to
|f|(t)$, and $|f|$ is continuous. The interval $[a,b]$ is closed and bounded in
$\mathbb{R}$, hence compact (Theorem 7.7), so the continuous real-valued $|f|$
attains its supremum (Theorem 7.10).

(2) The difference of two continuous $\mathbb{F}$-valued functions is
continuous: $|(f-g)(t_n) - (f-g)(t)| \le |f(t_n) - f(t)| + |g(t_n) - g(t)| \to
0$ by Proposition 8.1(4) and Proposition 4.2(3). So by (1) the maximum defining
$d_\infty(f,g)$ is finite and attained. The metric axioms follow exactly as in
Example 1.8, with the pointwise triangle inequality now Proposition 8.1(4):
for each $t$, $|f(t) - h(t)| \le |f(t) - g(t)| + |g(t) - h(t)| \le d_\infty(f,g)
+ d_\infty(g,h)$, and taking the supremum over $t$ gives (M4); (M1)–(M3) are
immediate ((M2) because $|z| = 0$ forces $z = 0$).

For completeness we must show every $d_\infty$-Cauchy sequence converges in the
space (Definition 5.4). The proof of Theorem 5.7 applies with exactly two
substitutions. In Step 1, the pointwise values $(f_n(t))_n$ are Cauchy in
$\mathbb{F}$ by the same estimate, and converge because $\mathbb{F}$ is
complete — Proposition 8.2(2) in place of Example 5.5. In Steps 2 and 3, every
appeal to the triangle inequality in $\mathbb{R}$ becomes Proposition 8.1(4).
No other property of the codomain enters that proof, so the Cauchy sequence
converges in $d_\infty$ to a limit in $C([a,b], \mathbb{F})$.

(3) By (1) applied to $f - g$ (continuous, as shown in (2)), the integrand
$|f - g|$ is a continuous real-valued function, hence Riemann integrable, and
$d_1$ is well defined. The axioms follow as in Example 1.9: (M4) by
integrating the pointwise inequality of Proposition 8.1(4); (M2) because
$\int_a^b |f-g| = 0$ with $|f-g|$ continuous and non-negative forces $|f-g|
\equiv 0$ (the Example 1.9 argument), i.e. $f = g$. $\blacksquare$

### Proposition 8.4 (the complex exponential)
For an $\mathbb{F}$-valued function of a real variable we take derivative and
integral **componentwise**: if $f = u + iv$ with $u, v : [a,b] \to \mathbb{R}$,
then $f' := u' + iv'$ (when $u, v$ are differentiable) and $\int_a^b f :=
\int_a^b u + i\int_a^b v$ (when $u, v$ are Riemann integrable). With these
conventions the fundamental theorem of calculus holds for $\mathbb{F}$-valued
functions — if $F' = f$ on $[a,b]$ with $f$ continuous, then $\int_a^b f =
F(b) - F(a)$ — by applying the real fundamental theorem to each component.
Define, for $t \in \mathbb{R}$,
$$
e^{it} := \cos t + i\sin t .
$$
Then for all $s, t, \omega \in \mathbb{R}$ and $n \in \mathbb{Z}$:

1. $|e^{it}| = 1$, $\overline{e^{it}} = e^{-it}$, and $(e^{it})^{-1} = e^{-it}$;
2. $e^{i(s+t)} = e^{is}e^{it}$, and $(e^{it})^n = e^{int}$;
3. $\frac{d}{dt}e^{i\omega t} = i\omega\, e^{i\omega t}$; hence for $\omega \ne
   0$, the function $t \mapsto e^{i\omega t}/(i\omega)$ is an antiderivative of
   $e^{i\omega t}$;
4. $e^{it} = 1$ if and only if $t \in 2\pi\mathbb{Z}$; in particular
   $e^{2\pi i k} = 1$ for all $k \in \mathbb{Z}$, and $t \mapsto e^{2\pi i n t}$
   is $1$-periodic.

*Proof.* (1) $|e^{it}|^2 = \cos^2 t + \sin^2 t = 1$ by the Pythagorean
identity. $\overline{e^{it}} = \cos t - i\sin t = \cos(-t) + i\sin(-t) =
e^{-it}$, since cosine is even and sine is odd. By Proposition 8.1(2),
$e^{it}\,\overline{e^{it}} = |e^{it}|^2 = 1$, so $e^{-it} = \overline{e^{it}}$
is the multiplicative inverse of $e^{it}$.

(2) By the angle-addition formulas,
$$
e^{is}e^{it} = (\cos s\cos t - \sin s\sin t) + i(\sin s\cos t + \cos s\sin t)
= \cos(s+t) + i\sin(s+t) = e^{i(s+t)} .
$$
For $n \ge 0$, $(e^{it})^n = e^{int}$ follows by induction (the case $n = 0$
reads $1 = 1$); for $n < 0$, combine the positive case with the inverse formula
of (1).

(3) Componentwise, $\frac{d}{dt}\cos\omega t = -\omega\sin\omega t$ and
$\frac{d}{dt}\sin\omega t = \omega\cos\omega t$, so
$$
\frac{d}{dt}e^{i\omega t} = -\omega\sin\omega t + i\,\omega\cos\omega t
= i\omega\,(\cos\omega t + i\sin\omega t) = i\omega\, e^{i\omega t},
$$
using $i \cdot i = -1$. Dividing by the non-zero constant $i\omega$ gives the
antiderivative claim.

(4) $e^{it} = 1$ means $\cos t = 1$ and $\sin t = 0$; from real analysis,
$\cos t = 1$ exactly when $t \in 2\pi\mathbb{Z}$, and then $\sin t = 0$
automatically. Periodicity: $e^{2\pi i n(t+1)} = e^{2\pi i n t}\,e^{2\pi i n} =
e^{2\pi i n t}$ by (2) and $e^{2\pi i n} = 1$. $\blacksquare$

> **Reading (this section is the book's entire complex toolkit).** Propositions
> 8.1–8.4 are *all* the book ever uses about $\mathbb{C}$: later chapters cite
> them and nothing else. Each earns its keep: 8.1 powers the norm axioms and
> the Hölder–Minkowski inequalities of Chapter 2 and the inner-product algebra
> of Chapter 3; 8.2 — the completeness of $\mathbb{F}$ and Heine–Borel — is
> what the finite-dimensional theory of Chapter 2 (equivalence of norms,
> Riesz's theorem) stands on; 8.3 makes $C([a,b], \mathbb{F})$ a complete
> metric space, hence (Chapter 2) a Banach space; and 8.4 is exactly what the
> Fourier basis $e^{2\pi i n t}$ of Chapter 4 requires. Nothing here involves
> complex *analysis* proper — no holomorphy, no contour integrals: for this
> book, $\mathbb{C}$ is just $\mathbb{R}^2$ with a multiplication.

> **Exercise 13 (\*necessary).** Write out the coordinatewise computation
> behind Proposition 8.2: under $(z_1,\dots,z_n) \mapsto (\mathrm{Re}\,z_1,\
> \mathrm{Im}\,z_1,\ \dots,\ \mathrm{Re}\,z_n,\ \mathrm{Im}\,z_n)$, the quantity
> $\big(\sum_{j=1}^n |z_j - w_j|^2\big)^{1/2}$ on $\mathbb{C}^n$ equals the
> Euclidean distance $d_2$ on $\mathbb{R}^{2n}$, and the map is a bijection.
>
> **Exercise 14 (the integral triangle inequality over $\mathbb{C}$).** For
> continuous $f : [a,b] \to \mathbb{C}$, prove $\big|\int_a^b f\big| \le
> \int_a^b |f|$. (Hint: the case $\int f = 0$ is trivial; otherwise set $c =
> \overline{\int f}\,/\,\big|\int f\big|$, check $|c| = 1$ and $c\int f =
> \big|\int f\big|$, and use the $\mathbb{C}$-linearity of the componentwise
> integral together with Proposition 8.1(3).)

---

## 9. What we built, and the bridge to Chapter 2

From a single function $d$ obeying four axioms we obtained the entire vocabulary
of nearness:

- **convergence** and the uniqueness of limits (§2);
- **open/closed sets** and the **topology** a metric induces, with the
  topological view of continuity as "preimages of open sets are open" (§3–4);
- **completeness** — the no-holes property that lets limits of approximations live
  inside the space — and the pivotal discovery that $C[a,b]$ is complete under
  $d_\infty$ but **not** under $d_1$, which forces the Lebesgue spaces upon us
  (§5), reachable abstractly by **completion** (§6);
- **compactness**, its equivalence with sequential compactness, the Heine–Borel
  theorem, the **failure** of "closed + bounded $\Rightarrow$ compact" in infinite
  dimensions, its repair by Arzelà–Ascoli, and the extreme value theorem that
  underwrites existence of optima (§7);
- the **complex scalar toolkit** (§8): metrically $\mathbb{C}$ is $\mathbb{R}^2$,
  so all of the above applies to it verbatim; the modulus arithmetic,
  completeness and Heine–Borel for $\mathbb{F}^n$, the spaces
  $C([a,b],\mathbb{F})$, and the complex exponential — everything the rest of
  the book uses about $\mathbb{C}$.

Two of these — Theorems 5.8 and 7.5 — are not technicalities but signposts: they
mark exactly where infinite-dimensional function spaces depart from $\mathbb{R}^n$,
and they name the two repairs (Lebesgue completion; compact operators) that the
rest of Part I will build.

**What is still missing.** Throughout, we measured distance but never used the
fact that functions can be *added and scaled*. Yet the very first demand of
statistics (Prologue §2) was the sample mean $\frac1n\sum f_i$ — pure linear
algebra. The next chapter fuses the two: it puts a *length* $\|\cdot\|$ on a
vector space so that distance $d(x,y) = \|x-y\|$ is **compatible with the linear
structure**. Complete normed spaces are **Banach spaces**, and they are the arena
in which adding data, scaling data, and taking limits of data all coexist. After
that, Chapter 3 adds the inner product — angle and orthogonality — and the
geometry of $\mathbb{R}^n$ will be ours again, now for functions.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** For the discrete metric: (M1) values are $0$ or $1$, both
$\ge 0$. (M2) $d(x,y)=0$ holds exactly when $x=y$ by definition. (M3)
$x=y \iff y=x$, so the two-valued rule is symmetric. (M4) was checked in
Example 1.4. $\blacksquare$

**Exercise 2.** For $d_\infty$: $\max_i|x_i-z_i| \le \max_i(|x_i-y_i|+|y_i-z_i|)
\le \max_i|x_i-y_i| + \max_i|y_i-z_i|$, using $|a+b|\le|a|+|b|$ coordinatewise and
$\max(a_i+b_i)\le\max a_i+\max b_i$. For $d_1$: sum the scalar inequalities
$|x_i-z_i|\le|x_i-y_i|+|y_i-z_i|$ over $i$. The other axioms are immediate.
$\blacksquare$

**Exercise 3.** $\rho$ is **not** a metric: (M2) fails. Take $f$ with
$\int_a^b f = 0$ but $f \not\equiv 0$ (e.g. on $[0,1]$, $f(t) = t - \tfrac12$).
Then $\rho(f, 0) = |\int_a^b f| = 0$ although $f \ne 0$. (It does satisfy (M1),
(M3), (M4) — it is a *pseudometric*.) $\blacksquare$

**Exercise 4.** The implication $d_\infty \to d_1$ **is** automatic: $\int_0^1
|f_n - f|\,dt \le \int_0^1 d_\infty(f_n,f)\,dt = d_\infty(f_n,f) \to 0$. The
reverse fails by Theorem 2.6. Hence on $C[0,1]$, $d_\infty$-convergence implies
$d_1$-convergence but not conversely: $d_\infty$ is strictly stronger.
$\blacksquare$

**Exercise 5.** For $A = (0,1] \cup \{2\}$ in $\mathbb{R}$: interior $A^\circ =
(0,1)$ (the isolated point $2$ and the endpoint $1$ have no surrounding interval in
$A$); closure $\bar A = [0,1] \cup \{2\}$ (adjoin the missing limit $0$); limit
points $= [0,1]$ (every point of $[0,1]$ is approached by points of $(0,1]$; the
point $2$ is isolated, hence not a limit point). $\blacksquare$

**Exercise 6.** In the discrete metric, $B(x,r) = \{x\}$ for $r \le 1$ and
$B(x,r) = M$ for $r>1$. Singletons are open (take $r = \tfrac12$), so every set is
a union of singletons, hence open; complements are then open too, so every set is
also closed ("clopen"). If $x_n \to x$ then eventually $d(x_n,x) < 1$, forcing
$d(x_n,x)=0$, i.e. $x_n = x$: convergence means eventual constancy. $\blacksquare$

**Exercise 7.** Let $d' = \min(d,1)$. (M1)–(M3) are inherited. (M4): we must show
$d'(x,z) \le d'(x,y) + d'(y,z)$. If either right-hand term equals $1$, the right
side is $\ge 1 \ge d'(x,z)$. Otherwise $d'(x,y) = d(x,y)$ and $d'(y,z) = d(y,z)$,
and $d'(x,z) \le d(x,z) \le d(x,y) + d(y,z) = d'(x,y) + d'(y,z)$. $\blacksquare$

**Exercise 8.** If $f$ is an isometry then $d_N(f(x_n),f(x)) = d_M(x_n,x)$, so
$x_n \to x \iff f(x_n) \to f(x)$; the same applies to $f^{-1}$, so both are
continuous and $f$ is a homeomorphism. Conversely $f : \mathbb{R} \to \mathbb{R}$,
$f(x) = 2x$, is a homeomorphism but not an isometry ($d(f(0),f(1)) = 2 \ne 1$).
$\blacksquare$

**Exercise 9.** In $(0,1]$, the sequence $x_n = 1/n$ is Cauchy (it converges to
$0$ in $\mathbb{R}$, hence is Cauchy) but its only candidate limit $0$ lies outside
$(0,1]$; by uniqueness of limits it has no limit in $(0,1]$. So $(0,1]$ is
incomplete. For $[0,1]$: it is closed in the complete space $\mathbb{R}$, so by
Proposition 5.9 it is complete. $\blacksquare$

**Exercise 10.** Step 1 (pointwise limit) still produces a function $f$, but
Step 2 breaks: $d_1$-Cauchyness, $\int|f_n - f_m| < \varepsilon$, does *not* give
pointwise control $|f_n(t)-f_m(t)| \le d_1(f_n,f_m)$ — there is no inequality
bounding a value by an integral. (Concretely, the ramps of Theorem 5.8 are
$d_1$-Cauchy but their pointwise limit is the discontinuous step $s$, so even when
a pointwise limit exists it can leave $C[0,1]$.) The failure is precisely the
absence of a "$\,\text{value} \le \text{integral}\,$" bound, i.e. evaluation is
$d_1$-discontinuous (Example 4.4). $\blacksquare$

**Exercise 11.** Let $K$ be compact. *Bounded:* fix $x_0$; the balls
$\{B(x_0,n)\}_{n\ge1}$ cover $K$, so finitely many do, hence $K \subseteq
B(x_0, N)$ for some $N$. *Closed:* let $x_n \in K$, $x_n \to x$. By sequential
compactness a subsequence converges to a point of $K$; by uniqueness of limits
that point is $x$, so $x \in K$. By Proposition 3.10(1), $K$ is closed.
$\blacksquare$

**Exercise 12.** Suppose $f:[a,b]\to\mathbb{R}$ continuous but not uniformly
continuous. Then for some $\varepsilon>0$ and every $n$ there are $x_n,y_n$ with
$|x_n - y_n| < 1/n$ yet $|f(x_n)-f(y_n)| \ge \varepsilon$. By Bolzano–Weierstrass
(Theorem 7.7) pass to $x_{n_k} \to c \in [a,b]$; then $y_{n_k} \to c$ too (since
$|x_{n_k}-y_{n_k}| \to 0$). Continuity gives $f(x_{n_k}) \to f(c)$ and
$f(y_{n_k}) \to f(c)$, so $|f(x_{n_k}) - f(y_{n_k})| \to 0$, contradicting
$\ge \varepsilon$. Hence $f$ is uniformly continuous. $\blacksquare$

**Exercise 13.** The map is a bijection, with inverse $(a_1, b_1, \dots, a_n,
b_n) \mapsto (a_1 + b_1 i, \dots, a_n + b_n i)$. Writing $z_j = a_j + b_j i$ and
$w_j = c_j + d_j i$, the definition of the modulus gives $|z_j - w_j|^2 =
(a_j - c_j)^2 + (b_j - d_j)^2$, so
$$
\sum_{j=1}^n |z_j - w_j|^2
= \sum_{j=1}^n \big[(a_j - c_j)^2 + (b_j - d_j)^2\big] ,
$$
which is the sum of the $2n$ squared coordinate differences of the image points
in $\mathbb{R}^{2n}$ — the square of their $d_2$-distance (Example 1.5). Taking
square roots gives the isometry identity. $\blacksquare$

**Exercise 14.** First, the componentwise integral is $\mathbb{C}$-linear: for
$\alpha = p + qi$ and $f = u + iv$, $\alpha f = (pu - qv) + i(qu + pv)$, so
$\int \alpha f = p\int u - q\int v + i\big(q\int u + p\int v\big) = (p + qi)
\big(\int u + i\int v\big) = \alpha \int f$, by linearity of the real integral.
If $\int f = 0$ the claim is trivial. Otherwise set $c = \overline{\int f}\,/\,
\big|\int f\big|$; then $|c| = 1$ and $c\int f = \big|\int f\big|^2 / \big|\int
f\big| = \big|\int f\big|$ by Proposition 8.1(2). The functions $cf$ and
$\mathrm{Re}(cf)$ are continuous ($|cf(t) - cf(s)| = |f(t) - f(s)|$ and
$|\mathrm{Re}(cf(t)) - \mathrm{Re}(cf(s))| \le |cf(t) - cf(s)|$, by Proposition
8.1(2),(3)), hence integrable. Therefore
$$
\Big|\int f\Big| = c\int f = \int cf = \int \mathrm{Re}(cf)
\le \int |cf| = \int |f| ,
$$
using in turn: $\mathbb{C}$-linearity; that $\int cf = \big|\int f\big|$ is
*real*, so it equals its real part, which is $\int \mathrm{Re}(cf)$ by the
componentwise definition; the pointwise bound $\mathrm{Re}(cf(t)) \le |cf(t)|$
(Proposition 8.1(3)) with monotonicity of the real integral; and $|cf| =
|c||f| = |f|$ (Proposition 8.1(2)). $\blacksquare$

---

← [Prologue](00_prologue.md) · [README](README.md) · → [Chapter 2: Normed & Banach spaces](02_normed_banach.md)


\newpage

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


\newpage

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


\newpage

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


\newpage

# Chapter 5 — The Lebesgue Spaces $L^p$

*Four times already we have leaned on facts about $L^2$ that we never proved:
that it is **complete**, that it is the **completion of $C[a,b]$**, that
continuous functions are **dense** in it, and that it is **separable**. Each of
these failed for the continuous functions under an integral norm (Chapter 1), and
each is indispensable — completeness for Riesz–Fischer, density and separability
for the Fourier and Legendre bases (Chapter 4). This chapter pays the debt. The
price is a better integral: the **Lebesgue integral**, the only one under which
limits and integrals cooperate and the function spaces come out complete. We
develop exactly as much measure theory as we need, with the deep classical results
explicitly cited, and prove in full the theorems that belong to this book.*

**Prerequisites.** [Chapter 1](01_metric_spaces.md) (completeness, completion),
[Chapter 2](02_normed_banach.md) (norms, the absolute-convergence criterion
Theorem 4.3, Young/Hölder/Minkowski for sums), [Chapter 3](03_hilbert_spaces.md)
(inner product), [Chapter 4](04_orthonormal_fourier.md) (what we are about to
justify). From a real-analysis course we *cite*, with precise statements, the
construction of Lebesgue measure, the Monotone Convergence Theorem,
Fubini–Tonelli, the Lebesgue fundamental theorem of calculus, and (in §7) the
Weierstrass approximation theorem.

> **The spine of the chapter.** Three convergence theorems — **Monotone
> Convergence**, **Fatou**, **Dominated Convergence** (§4) — are the entire reason
> the Lebesgue integral exists, and they power the one theorem this chapter is
> built to prove: the **Riesz–Fischer theorem** (Theorem 6.1), that $L^p$ is
> complete. From completeness ($p=2$) plus **density of $C[a,b]$** and
> **separability** (§7) we recover, rigorously, the $L^2$ that Chapters 3–4 used on
> credit.

---

## 0. Orientation

The Riemann integral partitions the **domain**: chop $[a,b]$ into thin vertical
strips and sum heights times widths. This is fragile under limits — wiggle a
function on a complicated set and the strips no longer control it. The Lebesgue
integral partitions the **range**: for each height level $y$, measure *how much of
the domain* has $f$ near $y$, and sum $y$ times that amount. To make "how much of
the domain" precise for complicated sets, we need a notion of the **size** (measure)
of a set. That single idea — measure — buys robust limit theorems, and those buy
completeness.

We proceed: the failure of Riemann (§1) $\to$ measure and null sets (§2) $\to$ the
Lebesgue integral (§3) $\to$ the convergence theorems (§4) $\to$ the spaces $L^p$
and the a.e. identification (§5) $\to$ completeness (§6) $\to$ density and
separability (§7). Throughout, "$[a,b]$" may be replaced by any interval, bounded
or not, and most statements hold on $\mathbb{R}$.

**The imports, once and for all.** This chapter cites, without proof, exactly six
blocks of classical material: the measure facts of **Facts 2.2** and **Facts 2.7**,
the measurability closure properties recorded in **Definition 3.1**, the integral
basics of **Facts 3.3**, the **Monotone Convergence Theorem** (Theorem 4.1),
**Fubini–Tonelli** (Facts 4.5) and the **Lebesgue fundamental theorem of
calculus** (Facts 4.7), plus the **Weierstrass approximation theorem** in §7.
These are the only facts used anywhere in this book that this book does not
prove from its own earlier results. Everything else below — Fatou, Dominated
Convergence, Hölder–Minkowski, Riesz–Fischer, density, separability — is proved
in full from these imports.

---

## 1. Where the Riemann integral fails

### Example 1.1 (a pointwise limit that Riemann cannot integrate)
Enumerate the rationals in $[0,1]$ as $q_1, q_2, \dots$ and let
$$
f_n = \mathbf 1_{\{q_1,\dots,q_n\}}, \qquad
f = \mathbf 1_{\mathbb{Q}\cap[0,1]} \ (\text{the Dirichlet function}).
$$
Each $f_n$ is $0$ except at finitely many points, so it is Riemann-integrable with
$\int_0^1 f_n = 0$. The $f_n$ increase pointwise to $f$. But $f$ is **not**
Riemann-integrable: on every subinterval its sup is $1$ and its inf is $0$, so the
upper Riemann sums are $1$ and the lower are $0$ for every partition. Thus a
monotone pointwise limit of Riemann-integrable functions escapes the Riemann
theory entirely, and "$\lim_n \int f_n = \int \lim_n f_n$" cannot even be
stated. $\square$

> **Reading (the diagnosis).** The trouble is that $\mathbb{Q}\cap[0,1]$ is a
> genuinely complicated set on which $f$ concentrates — yet it is *small*
> (countable). A good integral should see that $f = 0$ "except on a negligible
> set," and assign $\int_0^1 f = 0$. To say "negligible" we must measure sets; to
> get $\lim\int = \int\lim$ we need the convergence theorems of §4. Both are out of
> Riemann's reach and both are central to function spaces, where every object is
> defined as a limit.

---

## 2. Measure and null sets

We summarize the construction; full proofs belong to a real-analysis course and we
cite them. What matters for us is the *interface*: which sets have a size, how the
size behaves under countable operations, and what "negligible" means.

### Definition 2.1 (Lebesgue outer measure)
For $A \subseteq \mathbb{R}$, the **outer measure** is
$$
m^*(A) = \inf\Big\{ \sum_{k=1}^\infty (b_k - a_k) :
A \subseteq \bigcup_{k=1}^\infty (a_k, b_k)\Big\},
$$
the infimum of total lengths of open-interval covers.

### Facts 2.2 (cited: properties of outer measure)
$m^*$ is **monotone** ($A\subseteq B \Rightarrow m^*(A)\le m^*(B)$) and
**countably subadditive** ($m^*(\bigcup_k A_k) \le \sum_k m^*(A_k)$), and
$m^*([a,b]) = b-a$. *(Cited; we use these as a black box.)*

### Definition 2.3 ($\sigma$-algebra)
Let $X$ be a set. A family $\mathcal A$ of subsets of $X$ is a **$\sigma$-algebra**
on $X$ if
1. $\emptyset \in \mathcal A$ and $X \in \mathcal A$;
2. $A \in \mathcal A$ implies $A^c := X\setminus A \in \mathcal A$ (closed under
   complements);
3. $A_k \in \mathcal A$ for all $k\ge1$ implies $\bigcup_{k=1}^\infty A_k \in
   \mathcal A$ (closed under countable unions).

(Closed under complements and countable unions implies closed under countable
intersections as well, via De Morgan.) A set function $\mu : \mathcal A \to
[0,\infty]$ is **countably additive** if, whenever $E_k \in \mathcal A$ are
pairwise disjoint,
$$
\mu\Big(\bigcup_{k=1}^\infty E_k\Big) = \sum_{k=1}^\infty \mu(E_k).
$$

### Definition 2.4 (symmetric difference)
For sets $E, V$, the **symmetric difference** is
$$
E \triangle V \;:=\; (E\setminus V) \cup (V\setminus E)
\;=\; (E\cup V)\setminus (E\cap V),
$$
the set of points that lie in exactly one of $E$ or $V$ — i.e. where the two
sets disagree. Equivalently, $\mathbf 1_{E\triangle V} = |\mathbf 1_E -
\mathbf 1_V|$.

### Definition 2.5 (Lebesgue measurable set; Carathéodory)
A set $E \subseteq \mathbb{R}$ is **(Lebesgue) measurable** if it splits every
test set additively under outer measure: for every $A \subseteq \mathbb{R}$,
$$
m^*(A) = m^*(A \cap E) + m^*(A \cap E^c).
$$
(Countably subadditive outer measure always gives $\le$; the content of the
criterion is the reverse inequality — the two pieces cut by $E$ and its
complement do not overlap in outer measure.)

### Definition 2.6 (regularity)
Let $\mathcal A$ be a $\sigma$-algebra of subsets of an interval $[a,b]$, and let
$\mu : \mathcal A \to [0,\infty]$ be countably additive. We say $\mu$ is
**regular** if for every $E \in \mathcal A$ and every $\varepsilon > 0$ there is
a finite union of intervals $V$ with
$$
\mu(E \,\triangle\, V) < \varepsilon.
$$
In words: every measurable set can be approximated, in measure of disagreement,
by a finite union of intervals.

### Facts 2.7 (cited: the measurable sets and Lebesgue measure)
The Carathéodory-measurable sets form a $\sigma$-algebra $\mathcal M$ on
$\mathbb{R}$ containing all intervals — hence all open and closed sets. The
restriction $m := m^*|_{\mathcal M}$ is countably additive; we write $m(E)$ for
the **(Lebesgue) measure** ("length/area/size") of $E$. Moreover $m$, restricted
to the measurable subsets of any compact interval $[a,b]$, is regular in the
sense of Definition 2.6. *(These are the foundational theorems of Lebesgue
measure; we use them as a black box.)*

### Definition 2.8 (null set; almost everywhere)
A set $N$ is a **null set** (or has **measure zero**) if $m^*(N) = 0$. Let
$P(x)$ be a statement about points $x \in X \subseteq \mathbb{R}$. We say $P$
holds **almost everywhere (a.e.)** on $X$ if there is a null set $N$ such that
$P(x)$ is true for every $x \in X\setminus N$. Equivalently (by monotonicity of
$m^*$): the exceptional set $\{x \in X : P(x)\text{ is false}\}$ is itself null.
In particular, "$f = g$ a.e." and "$f_n \to f$ a.e." mean those predicates hold
off a null set.

### Proposition 2.9 (countable sets are null)
Every countable set $N = \{x_1, x_2, \dots\}$ is null; in particular
$\mathbb{Q}\cap[0,1]$ is null.

*Proof.* Given $\varepsilon>0$, cover $x_k$ by an interval of length
$\varepsilon\,2^{-k}$; the total length is $\varepsilon\sum_k 2^{-k} =
\varepsilon$. So $m^*(N) \le \varepsilon$ for every $\varepsilon$, i.e. $m^*(N) =
0$. $\blacksquare$

> **Reading.** Not every null set is countable: the **Cantor set** is uncountable
> yet null (it is covered by $2^n$ intervals of total length $(2/3)^n \to 0$).
> "Null" is the precise meaning of "negligible," and the whole force of the
> Lebesgue theory is that *what happens on a null set does not affect an integral.*
> This will let us declare two functions "the same" when they agree a.e. — the key
> move of §5.

> **Exercise 1 (\*necessary).** Show a countable union of null sets is null. (Hint: combine the
> $\varepsilon 2^{-k}$ trick across sets.) Deduce that "a.e." is preserved under
> countably many simultaneous conditions.

---

## 3. Measurable functions and the Lebesgue integral

### Definition 3.1 (measurable function, simple function)
$f : E \to \mathbb{R}$ (or $\mathbb{C}$, or $[-\infty,\infty]$) on a measurable set
$E$ is **measurable** if $f^{-1}(U)$ is measurable for every open $U$.
Continuous functions are measurable; sums, products, and **pointwise limits** of
measurable functions are measurable (cited — the last because $\{ \sup_n f_n > a\}
= \bigcup_n \{f_n > a\}$ and similarly with $\inf$, $\limsup$). A **simple
function** is a finite combination $\varphi = \sum_{i=1}^N a_i \mathbf 1_{E_i}$ with
$E_i$ measurable of finite measure.

> **Reading (what "measurable function" is really saying).** The general pattern,
> for maps between measurable spaces $(X,\mathcal A)$ and $(Y,\mathcal B)$, is:
> $f$ is measurable iff $f^{-1}(B) \in \mathcal A$ for every $B \in \mathcal B$.
> Here the domain carries the Lebesgue $\sigma$-algebra $\mathcal M$, and the
> codomain $\mathbb{R}$ carries the **Borel** $\sigma$-algebra
> $\mathcal B(\mathbb{R})$ — the $\sigma$-algebra generated by the open sets. So
> checking open preimages (Definition 3.1) is enough: the collection of Borel
> sets whose preimages are Lebesgue measurable is itself a $\sigma$-algebra, and
> if it contains every open set it contains all of $\mathcal B(\mathbb{R})$.
> Equivalent working tests on $\mathbb{R}$ are the ray conditions
> "$\{f > a\}$ measurable for every $a$" (and likewise with $\ge$, $<$, $\le$) —
> these are what Exercise 2 and the limit theorems actually use. We do *not*
> ask that preimages of arbitrary Lebesgue sets in the range be measurable
> ("Lebesgue-to-Lebesgue"): that is strictly stronger, fails for standard
> examples, and breaks the clean composition rule. With Borel on the middle
> space, if $f$ and $g$ are measurable then so is $g\circ f$, because
> $(g\circ f)^{-1}(C) = f^{-1}(g^{-1}(C))$.
>
> This is also why a $\sigma$-algebra appears before the integral. To define
> $\int f$ à la Definition 3.2 one needs measurable sets to build simple
> functions, a measure $m$ on those sets, and a measurable $f$ so that level
> sets land in the $\sigma$-algebra. The $\sigma$-algebra alone is not enough
> (one still needs $m$); a measure space without measurable $f$ is not enough
> either. Continuity is the special case where open preimages are open — hence
> measurable — which is why every continuous function is measurable "for free."

> **Exercise 2.** Show $\mathbf 1_E$ is measurable iff $E$ is, and that $\sup_n
> f_n$ is measurable whenever each $f_n$ is — the fact behind "pointwise limits of
> measurable functions are measurable."

### Definition 3.2 (the Lebesgue integral)
Build the integral in three stages.
1. **Simple:** $\displaystyle \int \varphi = \sum_{i=1}^N a_i\, m(E_i)$ for $\varphi
   = \sum_i a_i\mathbf 1_{E_i} \ge 0$ (well defined, independent of representation).
2. **Nonnegative:** for measurable $f \ge 0$,
   $\displaystyle \int f = \sup\Big\{\int \varphi : 0 \le \varphi \le f,\ \varphi
   \text{ simple}\Big\} \in [0,\infty]$.
3. **General:** write $f = f^+ - f^-$ with $f^\pm = \max(\pm f, 0) \ge 0$
   (so $|f| = f^+ + f^-$ pointwise). Call $f$ **integrable** if
   $\int f^+ + \int f^- < \infty$, and then set
   $\displaystyle \int f = \int f^+ - \int f^-$.
   (Equivalently $\int|f| < \infty$: the identity $|f| = f^+ + f^-$ and
   additivity of the stage-2 integral give $\int|f| = \int f^+ + \int f^-$;
   see Facts 3.3.) For complex $f$, integrate real and imaginary parts.

### Facts 3.3 (cited: basic properties)
For nonnegative measurable $u,v$, the stage-2 integral is **additive**:
$\int(u+v) = \int u + \int v$ (values in $[0,\infty]$). For integrable
(signed/complex) functions the integral is **linear**
($\int(\alpha f + g) = \alpha\int f + \int g$) and **monotone**
($f \le g \Rightarrow \int f \le \int g$), and it **agrees with the
Riemann integral** on every Riemann-integrable function (so all your computed
integrals remain valid). Crucially, $\int|f| = 0$ **iff** $f = 0$ a.e. (a
nonnegative function with zero integral vanishes off a null set).

> **Reading (why "range partitioning" wins).** Stage 2 sups over simple functions
> *under* $f$ — it groups the domain by the *value* of $f$, not by location. That
> is why a function can be wild in location (like Dirichlet) yet integrable: what
> matters is the measure of each level set, and small sets contribute nothing. The
> last fact in 3.3 — "$\int|f|=0 \iff f=0$ a.e." — is the seed of the norm axiom
> (N2) for $L^p$, and the reason $L^p$ must be built from a.e.-equivalence classes
> (§5).

---

## 4. The three convergence theorems

These are the payoff: under Lebesgue's integral, limits pass through the integral
sign under mild hypotheses. We state Monotone Convergence (the foundation), then
*prove* Fatou and Dominated Convergence from it — the chain we will use directly in
§6.

### Theorem 4.1 (Monotone Convergence Theorem, MCT — cited)
If $0 \le f_1 \le f_2 \le \cdots$ are measurable and $f_n \uparrow f$ pointwise
(a.e.), then $\int f_n \uparrow \int f$ (allowing $+\infty$).

*Proof.* Cited — one of the six imports of this chapter (§0). It is the
foundational limit theorem of the Lebesgue integral, proved in any measure-theory
course directly from the supremum definition of $\int$ (Definition 3.2, stage 2);
the two convergence theorems below are deduced from it here in full.
$\blacksquare$

### Theorem 4.2 (Fatou's lemma)
For measurable $f_n \ge 0$, $\displaystyle \int \liminf_n f_n \le \liminf_n \int
f_n$, where $\liminf_n f_n$ is the **pointwise** liminf
$\bigl(x\mapsto\lim_n\inf_{k\ge n}f_k(x)\bigr)$ and the right-hand side is the
ordinary liminf of the sequence of integrals in $[0,\infty]$.

*Proof.* Let $g_n = \inf_{k\ge n} f_k$, which is measurable (Definition 3.1) and
$\ge 0$. For every $k\ge n$ we have $g_n \le f_k$, so monotonicity of the
integral (Facts 3.3) gives $\int g_n \le \inf_{k\ge n}\int f_k$. The sequence
$(g_n)$ is nondecreasing with $g_n \uparrow \liminf_n f_n$ pointwise (the
definition of $\liminf$). By MCT (Theorem 4.1),
$\int \liminf_n f_n = \lim_n \int g_n \le \lim_n \inf_{k\ge n}\int f_k = \liminf_n
\int f_n$. $\blacksquare$

### Theorem 4.3 (Dominated Convergence Theorem, DCT)
Let $f_n$ be measurable with $f_n \to f$ a.e., and suppose there is an integrable
$g$ with $|f_n| \le g$ a.e. for all $n$. Then $f$ is integrable and
$$
\int |f_n - f| \to 0, \qquad\text{hence}\qquad \int f_n \to \int f.
$$

*Proof.* The limit $f$ is measurable (Definition 3.1: a.e. pointwise limits),
and $|f| \le g$ a.e., so $f$ is integrable by monotonicity (Facts 3.3). The
functions $2g - |f_n - f|$ are measurable and $\ge 0$ a.e. (since $|f_n - f| \le
|f_n| + |f| \le 2g$, combining the two a.e. hypotheses via Exercise 1), and
$2g - |f_n - f| \to 2g$ a.e. Apply Fatou (Theorem 4.2) and linearity (Facts 3.3):
$$
\int 2g \le \liminf_n \int (2g - |f_n - f|) = \int 2g - \limsup_n \int |f_n - f|.
$$
As $\int 2g < \infty$, subtract it to get $\limsup_n \int|f_n - f| \le 0$, so
$\int|f_n - f| \to 0$; then $|\int f_n - \int f| \le \int|f_n - f| \to 0$ by
linearity and monotonicity (Facts 3.3). $\blacksquare$

### Example 4.4 (Dirichlet, resolved)
For the Dirichlet function $f = \mathbf 1_{\mathbb{Q}\cap[0,1]}$ of Example 1.1:
it equals $0$ a.e. (Proposition 2.9), so $\int_0^1 f = 0$ by Fact 3.3. The
increasing approximants $f_n$ satisfy $\int f_n = 0 \uparrow 0 = \int f$,
exactly as MCT predicts — the interchange Riemann could not even state. $\square$

> **In practice.** DCT is the theorem a data analyst uses without naming it: it
> licenses differentiating under the integral, swapping limits and expectations,
> and passing sample approximations to their limits. Every "$\lim$ and $\int$
> commute" step in Part II is a DCT (or MCT) in disguise.

> **Exercise 3.** Use DCT to compute $\int_0^1 f$ for the Dirichlet function
> directly from the approximants $f_n$ of Example 1.1 (dominating function $g
> \equiv 1$).

Two more classical theorems of Lebesgue's theory are used repeatedly in later
chapters; as with Facts 2.2 and 2.7, we state them precisely and cite their proofs.

### Facts 4.5 (cited: Fubini–Tonelli)
Let $f$ be measurable on a product of two intervals (or, in Chapter 9, of a
probability space and an interval). If $f \ge 0$ (**Tonelli**) or $\iint |f| <
\infty$ (**Fubini**), then the sections $s \mapsto f(s,t)$, $t \mapsto f(s,t)$
are measurable, the partial integrals ($s \mapsto \int f(s,t)\,dt$, etc.) are
measurable, and the double integral equals the two iterated integrals — in
particular the order of integration may be exchanged. Applied with counting
measure on one factor, the same statements govern the interchange of $\sum$ and
$\int$ (or $\sum$ and $\mathbb{E}$) for nonnegative or absolutely convergent
series of functions.

### Definition 4.6 (absolute continuity)
A function $f : [a,b] \to \mathbb{R}$ (or $\mathbb{C}$) is **absolutely
continuous** if for every $\varepsilon > 0$ there exists $\delta > 0$ such that
$$
\sum_i |f(b_i) - f(a_i)| < \varepsilon
$$
whenever $(a_i, b_i)$ are finitely many pairwise disjoint subintervals of
$[a,b]$ with total length $\sum_i (b_i - a_i) < \delta$.

> **Reading.** Absolute continuity is a quantitative strengthening of uniform
> continuity: small total length of the intervals forces small total oscillation
> of $f$. Every Lipschitz function is absolutely continuous, and every
> absolutely continuous function is continuous (hence uniformly continuous on
> $[a,b]$). This is the regularity class of Part III's warping functions and
> SRVF curves.

### Facts 4.7 (cited: the fundamental theorem for the Lebesgue integral)
Let $h$ be **integrable** on $[a,b]$ in the sense of Definition 3.2
($\int_a^b |h| < \infty$; written $h \in L^1[a,b]$ once that space is defined in
§5). Then the indefinite integral
$$
F(t) := \int_a^t h
$$
is absolutely continuous, and $F' = h$ almost everywhere.
Conversely, if $f : [a,b] \to \mathbb{R}$ is absolutely
continuous, then $f'$ exists a.e., $f'$ is integrable on $[a,b]$, and
$$
f(t) = f(a) + \int_a^t f' \qquad\text{for all } t \in [a,b].
$$
*(Cited; the Lebesgue FTC. We use it as a black box.)*

---

## 5. The spaces $L^p$ and the almost-everywhere identification

### Definition 5.1 (the $L^p$ seminorm)
For $1 \le p < \infty$ and measurable $f$ on $E$, set
$$
\|f\|_p = \Big(\int_E |f|^p\Big)^{1/p}, \qquad
\|f\|_\infty = \operatorname*{ess\,sup}_E |f| := \inf\{ M : |f| \le M \text{ a.e.}\}.
$$
Let $\mathcal L^p(E) = \{ f \text{ measurable} : \|f\|_p < \infty\}$.

By Fact 3.3, $\|f\|_p = 0$ iff $f = 0$ **a.e.** — not iff $f = 0$. So $\|\cdot\|_p$
is only a *seminorm* on $\mathcal L^p$: it fails (N2). The remedy is forced.

### Definition 5.2 (the Lebesgue space $L^p$)
Declare $f \sim g$ iff $f = g$ a.e. This is an equivalence relation (Exercise 1),
and $\|\cdot\|_p$ depends only on the class (Exercise 4). Define
$$
L^p(E) = \mathcal L^p(E)\,/\!\sim ,
$$
the set of a.e.-equivalence classes, with $\|[f]\|_p := \|f\|_p$. Now $\|[f]\|_p =
0 \iff f = 0$ a.e. $\iff [f] = [0]$, so (N2) holds.

> **Reading (the subtlety that underlies everything).** **An element of $L^p$ is
> not a function but an equivalence class of functions agreeing a.e.** We still
> write "$f \in L^p$," but we may freely change $f$ on any null set without
> changing the element. Two consequences run through the rest of the book. (i) The
> Dirichlet function *is the zero element* of $L^2[0,1]$ — pointwise it looks
> nothing like $0$, but it equals $0$ a.e. (ii) **The pointwise value $f(t_0)$ is
> not well defined** on $L^p$: a single point is null, so we may change $f(t_0)$
> at will. This is the deep reason evaluation was discontinuous in Chapter 1
> (Example 4.4 there) and the precise gap that **reproducing kernel Hilbert
> spaces** (Chapter 8) are designed to close — they are exactly the Hilbert spaces
> of *genuine functions* where $f \mapsto f(t_0)$ makes sense and is continuous.

> **Exercise 4 (\*necessary).** Show that if $f = g$ a.e. then $\int|f|^p = \int|g|^p$, so
> $\|\cdot\|_p$ is well defined on $\sim$-classes (the fact used in Definition 5.2).

### Theorem 5.3 (Hölder and Minkowski, final form)
Let $1 < p < \infty$ and $\tfrac1p + \tfrac1q = 1$. For measurable $f,g$ on $E$:
$$
\int_E |fg| \le \|f\|_p\,\|g\|_q \quad(\textbf{Hölder}), \qquad
\|f+g\|_p \le \|f\|_p + \|g\|_p \quad(\textbf{Minkowski}).
$$
Hence $L^p(E)$ is a normed space and $L^2(E)$ is an inner product space with
$\langle f,g\rangle = \int_E f\overline g$.

*Proof.* These are the integral forms of Theorems 2.2 and 2.3 of Chapter 2, with
*identical* proofs once the integral is in hand. **Hölder:** if $\|f\|_p = 0$
then $f = 0$ a.e. (Facts 3.3), so $fg = 0$ a.e. and both sides are $0$
(similarly if $\|g\|_q = 0$); if either norm is $\infty$ and neither is $0$, the
right side is $\infty$ and the inequality holds. Otherwise normalize $a =
|f|/\|f\|_p$, $b = |g|/\|g\|_q$ and integrate Young's pointwise inequality (Lemma
2.1 of Ch. 2) $ab \le \tfrac{a^p}{p} + \tfrac{b^q}{q}$, using monotonicity and
linearity of the integral (Facts 3.3):
$$
\int ab \le \tfrac1p\int a^p + \tfrac1q\int b^q = \tfrac1p + \tfrac1q = 1,
$$
giving $\int|fg| \le \|f\|_p\|g\|_q$. **Minkowski** then follows exactly as in
Chapter 2 — split $\int|f+g|^p \le \int|f||f+g|^{p-1} + \int|g||f+g|^{p-1}$ and
apply Hölder with conjugate $q = p/(p-1)$; the details, including the finiteness
check that licenses the final division, are worked in Exercise 7. For $p = 1$,
Minkowski is the pointwise triangle inequality $|f+g| \le |f|+|g|$ integrated,
and Hölder (with $q = \infty$) is monotonicity applied to $|fg| \le
\|g\|_\infty|f|$ a.e.; for $p = \infty$, $|f+g| \le \|f\|_\infty + \|g\|_\infty$
a.e. gives Minkowski. (The pointwise scalar facts used — $|fg| = |f||g|$ and
$|f+g| \le |f| + |g|$, valid over $\mathbb{C}$ — are Prop. 8.1 of Chapter 1.) For
$L^2$, conjugate symmetry, linearity, and positive definiteness (the last using the
a.e. quotient) make $\langle f,g\rangle = \int f\overline g$ an inner product whose
norm is $\|\cdot\|_2$. $\blacksquare$

### Example 5.4 (a class with no continuous representative)
Work in $L^p[0,1]$ and let $f = \mathbf 1_{[0,1/2]}$. Its norm is computed on any
representative (Exercise 4): $\|f\|_p = \big(\int_0^{1/2} 1\big)^{1/p} =
2^{-1/p}$. We claim the class of $f$ contains **no continuous function** — so the
inclusion $C[0,1] \subseteq L^p[0,1]$ (as classes) is strict. Suppose $g \in
C[0,1]$ with $g = f$ a.e., and suppose $t_0 \in [0, 1/2)$. Every interval
$(t_0 - \delta, t_0 + \delta) \cap [0,1/2)$ has positive measure, while $\{g \ne
f\}$ is null, so each such interval contains points where $g = f = 1$; letting
$\delta \to 0$ and using continuity, $g(t_0) = 1$. The same argument gives $g
\equiv 0$ on $(1/2, 1]$. Then $\lim_{t \uparrow 1/2}g(t) = 1 \ne 0 =
\lim_{t\downarrow 1/2} g(t)$, contradicting continuity at $1/2$. (The step at the
heart of Chapter 1's incompleteness theorem — the limit the ramps wanted — is
thus a genuinely *new* element of $L^p$, not a continuous function in disguise.)
$\square$

> **Exercise 5.** (Integrability of power singularities.) For which $\alpha > 0$ is
> $t^{-\alpha} \in L^p(0,1)$? Show the condition is $\alpha p < 1$. Conclude
> $t^{-1/3} \in L^2(0,1)$ — a genuine $L^2$ function that is unbounded and not
> continuous, hence *not* in $C[0,1]$.
>
> **Exercise 6.** On a set $E$ of **finite** measure, use Hölder to prove $L^r(E)
> \subseteq L^p(E)$ with $\|f\|_p \le m(E)^{1/p - 1/r}\|f\|_r$ for $1\le p < r$.
> (This is the $L^p$ form of Exercise 7 of Ch. 2, which proved $\|f\|_p \le
> \|f\|_r$ for $f \in C[0,1]$.)
>
> **Exercise 7.** Prove the integral Minkowski inequality (Theorem 5.3) in detail
> by mirroring the Chapter 2 argument (split $\int|f+g|^p$ and apply Hölder).

---

## 6. Completeness: the Riesz–Fischer theorem

This is the theorem the whole chapter was built to prove, and it is the original
form of "Riesz–Fischer" (Chapter 4 used a consequence). The proof is a clean
collaboration of the absolute-convergence criterion (Chapter 2) with MCT and DCT.

### Theorem 6.1 (Riesz–Fischer: $L^p$ is complete)
For $1 \le p \le \infty$, $L^p(E)$ is a Banach space. In particular $L^2(E)$ is a
**Hilbert space**.

*Proof* (for $1 \le p < \infty$; $p=\infty$ is Exercise 9). By the
absolute-convergence criterion (Theorem 4.3 of Ch. 2), it suffices to show every
absolutely convergent series in $L^p$ converges in $L^p$. So let $f_k \in L^p$ with
$M := \sum_{k=1}^\infty \|f_k\|_p < \infty$.

*Step 1 (the absolute sum is in $L^p$).* Put $G_n = \sum_{k=1}^n |f_k|$ and $G =
\sum_{k=1}^\infty |f_k| \in [0,\infty]$. By Minkowski, $\|G_n\|_p \le \sum_{k=1}^n
\|f_k\|_p \le M$, i.e. $\int G_n^p \le M^p$. Since $G_n^p \uparrow G^p$ pointwise,
MCT gives $\int G^p = \lim_n \int G_n^p \le M^p < \infty$. Hence $G \in L^p$, and in
particular $G(x) < \infty$ for a.e. $x$.

*Step 2 (define the limit).* Where $G(x) < \infty$, the series $\sum_k f_k(x)$
converges absolutely (absolute convergence in $\mathbb{F}$ implies convergence —
Theorem 4.3 of Ch. 2 applied to $\mathbb{F}$, complete by Prop. 8.2 of Ch. 1);
define $f(x)$ as its sum there and $f(x) = 0$ on the (null) set where $G(x) =
\infty$. Then $f$ is measurable (Definition 3.1: a.e. pointwise limits of the
measurable partial sums) and $|f| \le G$, so $f \in L^p$.

*Step 3 (convergence in $L^p$).* Let $S_n = \sum_{k=1}^n f_k$. Then $S_n \to f$ a.e.
(Step 2), and $|f - S_n|^p \le (|f| + |S_n|)^p \le (2G)^p \in L^1$. By DCT,
$\int |f - S_n|^p \to 0$, i.e. $\|f - S_n\|_p \to 0$. So the series converges in
$L^p$. Therefore $L^p$ is complete. For $p=2$, completeness plus the inner product
of Theorem 5.3 make $L^2$ a Hilbert space. $\blacksquare$

> **Reading (debt paid, part 1).** This is the rigorous foundation Chapters 3–4
> assumed. Completeness of $L^2$ is what made the projection theorem applicable
> (Chapter 3) and what made the abstract Riesz–Fischer convergence of Fourier
> series valid (Chapter 4, Theorem 2.3). Note the proof also yields a free
> corollary used constantly: **$L^p$-convergence implies a.e. convergence along a
> subsequence** (Exercise 8) — the bridge between norm convergence and pointwise
> behavior.

> **Exercise 8 (\*necessary).** Deduce from Step 1 of the proof that if $f_n \to f$ in $L^p$
> ($p<\infty$) then some subsequence converges a.e. (Choose $n_k$ with
> $\|f_{n_k} - f\|_p \le 2^{-k}$.)
>
> **Exercise 9 (\*necessary).** Prove $L^\infty(E)$ is complete, completing Theorem 6.1 for
> $p=\infty$. (Off a null set, a Cauchy sequence in $\|\cdot\|_\infty$ is uniformly
> Cauchy.)

---

## 7. Density and separability: paying the rest of the debt

Two more facts complete the justification of Chapter 4: that continuous functions
are dense in $L^p[a,b]$ (so $L^p$ *is* the completion of $C[a,b]$), and that
$L^2[a,b]$ is separable (so it has a countable orthonormal basis).

### Theorem 7.1 (density of nice functions)
For $1 \le p < \infty$ on a bounded interval $[a,b]$:
1. simple functions are dense in $L^p[a,b]$;
2. step functions (finite combinations of interval indicators) are dense;
3. **continuous functions $C[a,b]$ are dense in $L^p[a,b]$.**

*Proof.* Each part reduces to the one before it; density then follows by chaining
the approximations with the triangle inequality (Minkowski, Theorem 5.3).

*(1) Simple functions are dense.* First suppose $f \in L^p[a,b]$ with $f \ge 0$.
For $n \in \mathbb{N}$ put
$$
\varphi_n := \min\!\Big(\frac{\lfloor 2^n f\rfloor}{2^n},\, n\Big),
\qquad\text{i.e.}\qquad
\varphi_n = \sum_{j=0}^{n2^n - 1} \frac{j}{2^n}\,
\mathbf 1_{\{j/2^n \le f < (j+1)/2^n\}} + n\,\mathbf 1_{\{f \ge n\}} .
$$
Each level set is measurable (Definition 3.1, since $f$ is measurable) and has
finite measure (it sits inside $[a,b]$), so $\varphi_n$ is simple, and $0 \le
\varphi_n \le f$. The $\varphi_n$ increase pointwise to $f$: once $n > f(x)$, the
value $\varphi_n(x) = \lfloor 2^n f(x)\rfloor/2^n$ is within $2^{-n}$ of $f(x)$.
Hence $|f - \varphi_n|^p \le f^p \in L^1$ and $|f - \varphi_n|^p \to 0$
pointwise, so DCT (Theorem 4.3) gives $\|f - \varphi_n\|_p \to 0$. For general
$f$, split $f = (\mathrm{Re}f)^+ - (\mathrm{Re}f)^- + i(\mathrm{Im}f)^+ -
i(\mathrm{Im}f)^-$: each part is nonnegative, measurable, and in $L^p$ (dominated
by $|f|$); approximate each within $\varepsilon/4$ and add, using Minkowski.

*(2) Step functions are dense.* By (1) and the triangle inequality it suffices to
approximate one simple function, hence — splitting it into its finitely many
terms $a_i \mathbf 1_{E_i}$ and approximating each within
$\varepsilon/(N\,|a_i|)$ — to approximate a single indicator $\mathbf 1_E$ with
$E \subseteq [a,b]$ measurable. By regularity of $m$ (Definition 2.6, Facts 2.7),
take a finite
union of intervals $V$ with $m(E \,\triangle\, V) < \varepsilon^p$. Since
$|\mathbf 1_E - \mathbf 1_V| = \mathbf 1_{E \triangle V}$,
$$
\|\mathbf 1_E - \mathbf 1_V\|_p^p = \int \mathbf 1_{E\triangle V}
= m(E \,\triangle\, V) < \varepsilon^p ,
$$
and $\mathbf 1_V$ is a step function.

*(3) Continuous functions are dense.* By (2) and the triangle inequality it
suffices to approximate a single indicator $\mathbf 1_{[c,d]}$ ($[c,d] \subseteq
[a,b]$). Suppose $\delta \in (0, (d-c)/2)$, and let $g_\delta$ be the "trapezoid"
function: $1$ on $[c+\delta, d-\delta]$, $0$ outside $(c,d)$, linear on the two
ramps. Then $g_\delta$ is continuous, $|\mathbf 1_{[c,d]} - g_\delta| \le 1$, and
the difference vanishes outside two intervals of total length $2\delta$; hence
$\|\mathbf 1_{[c,d]} - g_\delta\|_p^p \le 2\delta$, which is $< \varepsilon^p$
for $\delta$ small. $\blacksquare$

### Corollary 7.2 ($L^p[a,b]$ is the completion of $(C[a,b],\|\cdot\|_p)$)
$C[a,b]$ is a dense subspace of the complete space $L^p[a,b]$; hence $L^p[a,b]$ is
**the** completion of $(C[a,b],\|\cdot\|_p)$ (unique by Theorem 6.1 of Ch. 1).

*Proof.* Density is Theorem 7.1(3); completeness is Theorem 6.1; a complete space
containing a given space as a dense subspace is its completion. $\blacksquare$

> **Reading (the loop closes).** Chapter 1 (Theorem 5.8) found that $(C[0,1],
> \|\cdot\|_1)$ is incomplete, with the ramps "wanting" to converge to a step
> function, and Chapter 1 (Theorem 6.1) promised the completion would supply the
> missing limits. Corollary 7.2 names that completion: it is $L^p$, and the missing
> limits are exactly the Lebesgue-integrable functions (mod a.e.). The step
> function the ramps converged to *is* an element of $L^1$. Everything fits.

### Theorem 7.3 (separability of $L^p[a,b]$, $1\le p<\infty$)
$L^p[a,b]$ is separable. In particular $L^2[a,b]$ is a **separable Hilbert space**.

*Proof.* We need to exhibit a countable dense subset of $L^p[a,b]$. Polynomials
are dense in $C[a,b]$ under $\|\cdot\|_\infty$ by the **Weierstrass approximation
theorem** — the last of this chapter's imports (§0); for complex-valued $f$ apply
it to the real and imaginary parts. Hence they are dense in $L^p[a,b]$ under
$\|\cdot\|_p$: chain $\|g\|_p \le (b-a)^{1/p}\|g\|_\infty$ with the
$L^p$-density of $C[a,b]$ (Theorem 7.1(3)) and the triangle inequality.

Now take $D$ = polynomials with coefficients in $\mathbb{Q}$ (over $\mathbb{R}$)
or $\mathbb{Q}+i\mathbb{Q}$ (over $\mathbb{C}$) — a countable union, over the
degree, of countable sets, hence countable. $D$ approximates any polynomial
uniformly: if $P = \sum_{k=0}^n c_k t^k$ and $|c_k - q_k| < \varepsilon /
\big(\,(n{+}1) C^n\big)$ with $C := \max(|a|,|b|,1)$, then $\|P - \sum_k q_k
t^k\|_\infty \le \sum_k |c_k - q_k|\,C^k < \varepsilon$. With $\|\cdot\|_p \le
(b-a)^{1/p}\|\cdot\|_\infty$ and the density of polynomials just proved, $D$ is a
countable dense subset of $L^p[a,b]$. $\blacksquare$

> **Reading (debt paid, part 2).** Theorem 7.3 is the last missing hypothesis of
> Chapter 4. Because $L^2[a,b]$ is a separable Hilbert space, it has a *countable*
> orthonormal basis (Theorem 4.3 of Ch. 4), the structure theorem applies, and
> $L^2[a,b] \cong \ell^2$ genuinely holds. Moreover the density of polynomials and
> trigonometric polynomials — used on credit to prove the Legendre and Fourier
> systems complete (Theorems 5.2, 6.2 of Ch. 4) — is now established. Every promise
> of Chapter 4 is kept.

> **Exercise 10.** Show $L^\infty[0,1]$ is **not** separable. (Hint: the
> uncountable family $\mathbf 1_{[0,a]}$, $a\in(0,1)$, satisfies $\|\mathbf
> 1_{[0,a]} - \mathbf 1_{[0,a']}\|_\infty = 1$ for $a\ne a'$ — uncountably many
> points pairwise at distance $1$ cannot have a countable dense set.)

---

## 8. What we built, and the bridge to Chapter 6

We replaced the Riemann integral, which breaks under limits (§1), with the
**Lebesgue integral**, built on **measure** and **null sets** (§2–§3), whose
**convergence theorems** — MCT, Fatou, DCT (§4) — make limits and integrals
cooperate. From these we obtained:

- the spaces $L^p$ as **a.e.-equivalence classes** (the only way to get (N2)),
  with the lasting lesson that *pointwise values are undefined on $L^p$* (§5);
- **Hölder and Minkowski** in final form, so $L^p$ is normed and $L^2$ is inner
  product (Theorem 5.3);
- the **Riesz–Fischer theorem**: $L^p$ is complete, so $L^2$ is a genuine Hilbert
  space (Theorem 6.1);
- **density of $C[a,b]$** — identifying $L^p$ as its completion (Corollary 7.2) —
  and **separability** (Theorem 7.3), retroactively validating every assumption of
  Chapters 3–4.

The protagonist of functional data analysis, $L^2[a,b]$, now stands on firm
ground: a separable, complete inner product space, isometrically $\ell^2$, in which
projection, Fourier expansion, and Parseval all hold rigorously — and in which a
"function" is an equivalence class, so we measure, project, and average, but do not
read off point values.

**What is still missing.** Part I has built the *spaces*. Statistics, however, acts
on functions through **operators**: the covariance of a random function is an
operator on $L^2$; smoothing is an operator; differentiation is an (unbounded)
operator; and functional PCA is the diagonalization of an operator. Chapter 6
studies **bounded linear operators and functionals** between Hilbert (and Banach)
spaces — continuity $=$ boundedness, the operator norm, the dual space, the
**Riesz representation theorem** (every continuous functional on a Hilbert space is
an inner product with a fixed vector), and **adjoints**. With operators in hand,
Chapter 7 identifies the special class — **compact self-adjoint operators** — that
can be diagonalized, and Chapter 10 turns that diagonalization into functional
principal component analysis.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** Let $N = \bigcup_{j} N_j$ with each $m^*(N_j) = 0$. Given
$\varepsilon$, cover $N_j$ by intervals of total length $< \varepsilon 2^{-j}$;
the union covers $N$ with total length $< \varepsilon\sum_j 2^{-j} = \varepsilon$,
so $m^*(N) = 0$. Equivalence of $\sim$: reflexive/symmetric are clear; transitive
because if $f=g$ off $N_1$ and $g=h$ off $N_2$ then $f=h$ off $N_1\cup N_2$, null
by the above. Countably many a.e. conditions hold off the (null) union of their
exceptional sets. $\blacksquare$

**Exercise 2 (pointwise limits stay measurable).** Show $\mathbf 1_E$ is measurable
iff $E$ is, and that $\sup_n f_n$ is measurable for measurable $f_n$. *Solution:*
$\mathbf 1_E^{-1}((a,\infty))$ is $\varnothing$, $E$, or the whole space according
to $a\ge1$, $0\le a<1$, $a<0$ — all measurable iff $E$ is. For the sup, $\{\sup_n
f_n > a\} = \bigcup_n \{f_n > a\}$, a countable union of measurable sets, hence
measurable; this is the engine behind "pointwise limits of measurable functions are
measurable." $\blacksquare$

**Exercise 3 (Dirichlet via DCT).** With $f_n = \mathbf 1_{\{q_1,\dots,q_n\}} \to
\mathbf 1_{\mathbb Q\cap[0,1]} = f$ pointwise and $0 \le f_n \le 1 = g \in
L^1[0,1]$, DCT gives $\int f = \lim_n \int f_n = \lim_n 0 = 0$. (Equivalently $f=0$
a.e. by Proposition 2.9.) $\blacksquare$

**Exercise 4 (a.e.-equal functions are integrally identical).** *Statement:* if
$f = g$ a.e. then $\int|f|^p = \int|g|^p$. *Solution:* $|f|^p$ and $|g|^p$ are
nonnegative measurable functions equal off a null set $N$; their difference is
supported on $N$, and any function supported on a null set has integral $0$ (its
positive and negative parts are dominated by $\infty\cdot\mathbf 1_N$, integral
$0$). Hence the integrals agree, so $\|\cdot\|_p$ is constant on each
$\sim$-class — the well-definedness needed in Definition 5.2. $\blacksquare$

**Exercise 5.** $\int_0^1 t^{-\alpha p}\,dt$ converges iff $\alpha p < 1$ (then it
equals $\tfrac{1}{1-\alpha p}$; for $\alpha p \ge 1$ it diverges). So $t^{-\alpha}
\in L^p(0,1) \iff \alpha p < 1$. With $\alpha = \tfrac13$, $p=2$: $\alpha p =
\tfrac23 < 1$, so $t^{-1/3}\in L^2(0,1)$, though it is unbounded near $0$ and has
no continuous extension — a bona fide $L^2$ element outside $C[0,1]$.
$\blacksquare$

**Exercise 6.** Apply Hölder with exponents $r/p > 1$ and its conjugate
$(r/p)' = r/(r-p)$ to $|f|^p \cdot 1$:
$\int_E |f|^p \le \big(\int_E |f|^{r}\big)^{p/r}\big(\int_E 1\big)^{1 - p/r} =
\|f\|_r^p\, m(E)^{1-p/r}$. Take $p$-th roots: $\|f\|_p \le m(E)^{1/p - 1/r}
\|f\|_r$, finite since $m(E)<\infty$. Hence $L^r(E)\subseteq L^p(E)$. $\blacksquare$

**Exercise 7.** *(Minkowski, integral form.)* We may assume $\|f\|_p, \|g\|_p <
\infty$ (else the bound is vacuous) and $\|f+g\|_p > 0$ (else it is immediate).
First, $\|f+g\|_p < \infty$: pointwise $|f+g|^p \le (2\max(|f|,|g|))^p \le
2^p(|f|^p + |g|^p)$, and integrate. Now for $p>1$, $q = p/(p-1)$:
$\int|f+g|^p \le \int|f|\,|f+g|^{p-1} + \int|g|\,|f+g|^{p-1}$. Hölder bounds the
first term by $\|f\|_p(\int|f+g|^{(p-1)q})^{1/q} = \|f\|_p\|f+g\|_p^{p/q}$, likewise
the second; so $\|f+g\|_p^p \le (\|f\|_p+\|g\|_p)\|f+g\|_p^{p/q}$, and dividing by
the finite, nonzero $\|f+g\|_p^{p/q}$ (using $p - p/q = 1$) gives Minkowski.
$\blacksquare$

**Exercise 8 (a subsequence converges a.e.).** *Statement:* if $f_n \to f$ in
$L^p$ ($p<\infty$) then some subsequence converges a.e. *Solution:* choose $n_k$
with $\|f_{n_k} - f\|_p \le 2^{-k}$. Then $\sum_k \|f_{n_k} - f\|_p < \infty$, so
by Step 1 of the Riesz–Fischer proof (applied to $f_{n_k} - f$) the function $G =
\sum_k |f_{n_k} - f| \in L^p$, hence $G < \infty$ a.e., forcing $|f_{n_k} - f| \to
0$ a.e. Thus $f_{n_k} \to f$ a.e. (Norm convergence does *not* imply a.e.
convergence of the whole sequence — the "typewriter" sequence of shrinking
indicators is the standard counterexample.) $\blacksquare$

**Exercise 9 ($L^\infty$ complete).** Let $(f_n)$ be Cauchy in $L^\infty$. Off a
null set $N$ (the union of the null sets where the defining inequalities fail for
each pair), $|f_n - f_m| \le \|f_n - f_m\|_\infty$ uniformly, so $(f_n)$ is
uniformly Cauchy on $E\setminus N$ and converges uniformly to some bounded $f$;
then $\|f_n - f\|_\infty \to 0$. Hence $L^\infty$ is complete. $\blacksquare$

**Exercise 10.** The family $\{\mathbf 1_{[0,a]} : a\in(0,1)\}$ is uncountable, and
for $a\ne a'$, $\mathbf 1_{[0,a]}$ and $\mathbf 1_{[0,a']}$ differ by $1$ on an
interval of positive measure, so $\|\mathbf 1_{[0,a]} - \mathbf 1_{[0,a']}\|_\infty
= 1$. Open balls of radius $\tfrac12$ about these points are disjoint and
uncountable in number; any dense set must place a point in each, so no countable
dense set exists. Thus $L^\infty[0,1]$ is not separable. $\blacksquare$

---

← [Chapter 4: Orthonormal bases & Fourier series](04_orthonormal_fourier.md) · [README](README.md) · → [Chapter 6: Operators, functionals & Riesz representation](06_operators_riesz.md)


\newpage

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


\newpage

# Chapter 7 — Compact Operators and the Spectral Theorem

*This is the summit of Part I. In finite dimensions the spectral theorem
diagonalizes every symmetric matrix into an orthonormal basis of eigenvectors with
real eigenvalues — and that single fact is the engine of principal component
analysis. We now build its infinite-dimensional version. The obstacle is real: a
bounded self-adjoint operator on $L^2$ can have **no eigenvalues at all**. The
resolution is to restrict to **compact** operators — the ones that squash the
(non-compact) unit ball back into a compact set — for which everything works
exactly as in finite dimensions. The covariance operator of Part II is compact,
self-adjoint, and positive, so the theorem we prove here is, almost word for word,
functional PCA.*

**Prerequisites.** [Chapter 2](02_normed_banach.md) (Riesz: unit ball compact
$\iff$ finite-dimensional), [Chapter 3](03_hilbert_spaces.md) (orthonormal bases,
projection), [Chapter 6](06_operators_riesz.md) (adjoints, self-adjoint/positive
operators, Hilbert–Schmidt).

> **The spine of the chapter.** **Hilbert–Schmidt $\Rightarrow$ compact**
> (Theorem 1.8) puts the covariance operator in range. The **norm-attainment
> lemma** $\|T\| = \sup_{\|x\|=1}|\langle Tx,x\rangle|$ (Lemma 3.1) plus
> **compactness** force a top eigenvalue $\pm\|T\|$ (Lemma 3.2); iterating gives the
> **spectral theorem** (Theorem 4.1): a complete orthonormal eigenbasis with real
> eigenvalues $\lambda_k \to 0$. Its **variational form** (Theorem 5.1) and
> **optimal truncation** (Theorem 5.2) *are* the defining and computational
> characterizations of PCA.

---

## 0. Orientation

Recall the finite-dimensional spectral theorem. Over $\mathbb{C}$, a self-adjoint
(Hermitian) operator $A$ on $\mathbb{C}^n$ has an orthonormal basis
$e_1,\dots,e_n$ of eigenvectors, $Ae_k = \lambda_k e_k$, with real $\lambda_k$, so
that
$$
Ax = \sum_{k=1}^n \lambda_k \langle x, e_k\rangle e_k .
$$
The same statement holds over $\mathbb{R}$: if $A$ is a real symmetric
$n\times n$ matrix ($A^\top = A$), then $\mathbb{R}^n$ has an orthonormal basis of
eigenvectors with real eigenvalues, and the same expansion holds with the
ordinary Euclidean inner product. Functional data analysis works in this real
setting — covariance operators act on real $L^2$ — so the real theorem is the
one we carry forward; the complex version is recorded for completeness and
because the proofs run the same way.

Principal component analysis is this theorem applied to a covariance matrix: the
$e_k$ are the principal directions, the $\lambda_k \ge 0$ the variances along them.
To do statistics on functions we need the same diagonalization for the covariance
*operator* on $L^2$. Two things can go wrong in infinite dimensions, and we must
handle both:

1. **Eigenvalues may not exist.** Multiplication by $t$ on $L^2[0,1]$ is bounded
   and self-adjoint but has *no eigenvectors* (Example 2.4). So "self-adjoint" alone
   is not enough.
2. **Even when they exist, they may not form a basis,** or may fail to accumulate
   sensibly.

Compactness fixes both. We define compact operators (§1), see that Hilbert–Schmidt
operators — hence covariance operators — are compact (§1), develop just enough
spectrum language (§2–§3), prove the spectral theorem (§4), and read off the
variational and approximation consequences that are PCA (§5).

---

## 1. Compact operators

### Definition 1.1 (compact operator)
A bounded operator $T : H \to H$ (more generally between Banach spaces) is
**compact** if the image $T(B)$ of the closed unit ball $B = \{x : \|x\|\le1\}$ has
compact closure.

> **Reading.** Riesz's theorem (Chapter 2, Theorem 7.3) said the unit ball is
> *never* compact in infinite dimensions — that was the whole obstruction. A
> compact operator is precisely one that *repairs* this: it carries the
> non-compact ball into a relatively compact set, behaving as if the target were
> finite-dimensional. Compact operators are the bridge over which finite-dimensional
> intuition crosses safely into infinite dimensions.

### Proposition 1.2 (sequential characterization of compactness)
A bounded operator $T$ is compact if and only if every bounded sequence $(x_n)$
has a subsequence $(x_{n_k})$ with $(Tx_{n_k})$ convergent.

*Proof.* ($\Rightarrow$) Suppose $T$ is compact and $(x_n)$ is bounded,
$\|x_n\|\le C$. If $C=0$ the claim is trivial; otherwise $y_n := x_n/C$ lies in
$B$, so $(Ty_n)$ has a subsequence converging in the compact set
$\overline{T(B)}$ (Theorem 7.6 of Ch. 1: compact $\Rightarrow$ sequentially
compact). Thus $Tx_{n_k} = C\,Ty_{n_k}$ converges.

($\Leftarrow$) Let $(z_n)$ be a sequence in $\overline{T(B)}$. For each $n$
choose $x_n \in B$ with $\|z_n - Tx_n\| < 1/n$. By hypothesis a subsequence
$(Tx_{n_k})$ converges to some $z\in H$; then $z_{n_k}\to z$ as well, and since
$\overline{T(B)}$ is closed we have $z\in\overline{T(B)}$. Thus
$\overline{T(B)}$ is sequentially compact, hence compact by Theorem 7.6 of
Ch. 1. $\blacksquare$

### Proposition 1.3 (finite-rank operators are compact)
If the **range** $\operatorname{ran}T = \{Tx : x \in H\}$ is finite-dimensional, $T$
is compact.

*Proof.* Since $T$ is bounded and $\|x\|\le 1$ for $x\in B$, we have
$\|Tx\|\le\|T\|$, so $T(B)$ is a bounded subset of the finite-dimensional space
$\operatorname{ran}T$, hence has compact closure by Heine–Borel (Corollary 6.4 of
Ch. 2). $\blacksquare$

> **Remark.** A continuous image of a *closed* set need not be closed (e.g.
> $x\mapsto e^x$ sends $\mathbb{R}$ to $(0,\infty)$). What *is* true is that a
> continuous image of a *compact* set is compact (Theorem 7.10 of Ch. 1). So we
> do not claim $T(B)$ itself is closed — only that it has compact closure — and
> that is enough for Definition 1.1.

> **Exercise 1 (\*necessary).** Show the identity operator $I$ on an infinite-dimensional Hilbert
> space is **not** compact. (This is Riesz's theorem restated: $I(B) = B$ is not
> compact.) Conclude compactness is a genuine restriction.
>
> **Exercise 2.** Show the integral operator with **degenerate kernel** $k(s,t) =
> \sum_{i=1}^n a_i(s)\overline{b_i(t)}$ (with $a_i, b_i \in L^2$) has rank $\le n$,
> hence is compact. (Hint: $(Tf)(s) = \sum_i a_i(s)\langle f, b_i\rangle$.)

### Definition 1.4 (ring)
A **ring** is a set $R$ with two binary operations $+$ (addition) and $\cdot$
(multiplication) such that:
1. $(R,+)$ is an abelian group;
2. multiplication is associative: $(ab)c = a(bc)$;
3. the distributive laws hold: $a(b+c) = ab + ac$ and $(a+b)c = ac + bc$.

If there is an element $1\in R$ with $1\cdot a = a\cdot 1 = a$ for all $a$, the ring
is **unital** (and $1$ is its **unit**).

### Proposition 1.5 ($B(H)$ is a unital ring)
The space $B(H)$ of bounded operators on $H$, with operator addition and
composition as multiplication, is a unital ring. The unit is the identity
operator $I$.

*Proof.* By Theorem 2.1 of Ch. 6, $(B(H),+)$ is an abelian group (indeed a vector
space). Composition is associative: $\bigl((ST)R\bigr)x = (ST)(Rx) = S\bigl(T(Rx)
\bigr) = \bigl(S(TR)\bigr)x$. Distributivity is linearity of operators:
$\bigl(S(T+R)\bigr)x = S(Tx+Rx) = STx + SRx$, and likewise on the right. Finally
$ITx = Tx = TIx$, so $I$ is the unit. $\blacksquare$

### Definition 1.6 (two-sided ideal)
A linear subspace $J\subseteq B(H)$ is a **two-sided ideal** of the ring $B(H)$ if
$ST,\,TS\in J$ whenever $T\in J$ and $S\in B(H)$.

### Theorem 1.7 (compact operators form a closed two-sided ideal)
The set $K(H)$ of compact operators is a closed two-sided ideal of the ring
$B(H)$: it is a closed linear subspace of $B(H)$ (in operator norm), and if $T$
is compact and $S$ is bounded then $ST$ and $TS$ are compact. In particular, an
operator-norm limit of compact operators is compact.

*Proof.* We need to show three things: (i) linear combinations of compact
operators are compact; (ii) $ST$ and $TS$ are compact for $T$ compact, $S$
bounded; (iii) an operator-norm limit of compact operators is compact. We use
throughout the sequential form (Proposition 1.2).

*(i).* Suppose $T, S$ are compact, $\alpha \in \mathbb{F}$, and $(x_n)$ is
bounded. Since $T$ is compact, take a subsequence $(x_{n_k})$ with
$(Tx_{n_k})$ convergent; it is still bounded, so since $S$ is compact, take a
further subsequence $(x_{n_{k_j}})_j$ with $(Sx_{n_{k_j}})$ convergent. A
subsequence of a convergent sequence converges to the same limit, so
$(Tx_{n_{k_j}})$ still converges; thus
$(\alpha T + S)x_{n_{k_j}} = \alpha\,Tx_{n_{k_j}} + Sx_{n_{k_j}}$
converges. Hence $\alpha T + S$ is compact.

*(ii).* Suppose $(x_n)$ is bounded. Since $T$ is compact, take a subsequence
with $Tx_{n_k} \to z$; continuity of $S$ (Theorem 1.3 of Ch. 6) gives
$STx_{n_k} \to Sz$, so $ST$ is compact. For $TS$: $(Sx_n)$ is bounded (by
$\|S\|\sup_n\|x_n\|$), so compactness of $T$ extracts a subsequence with
$(TSx_{n_k})$ convergent.

*(iii).* Suppose $T_n \to T$ in operator norm with each $T_n$ compact, and
suppose $(x_m)$ is bounded, $\|x_m\| \le C$. Extract nested subsequences: a
subsequence $(x^{(1)}_m)$ of $(x_m)$ with $(T_1 x^{(1)}_m)_m$ convergent, a
subsequence $(x^{(2)}_m)$ of $(x^{(1)}_m)$ with $(T_2 x^{(2)}_m)_m$ convergent,
and so on; the **diagonal sequence** $y_j := x^{(j)}_j$ is, from its $n$-th term
on, a subsequence of $(x^{(n)}_m)$, so $(T_n y_j)_j$ converges for *every* $n$.
Suppose $\varepsilon > 0$. Choose $n$ with $\|T - T_n\| < \varepsilon/(3C)$, then
$N$ with $\|T_n y_j - T_n y_i\| < \varepsilon/3$ for $i,j \ge N$. For such $i,j$,
$$
\|Ty_j - Ty_i\|
\le \|(T - T_n)y_j\| + \|T_n y_j - T_n y_i\| + \|(T_n - T)y_i\|
< \tfrac{\varepsilon}{3} + \tfrac{\varepsilon}{3} + \tfrac{\varepsilon}{3}
= \varepsilon .
$$
Thus $(Ty_j)$ is Cauchy, hence convergent by completeness of $H$. So $T$ is
compact. $\blacksquare$

This closedness gives the decisive criterion: **anything approximable in operator
norm by finite-rank operators is compact.** Hilbert–Schmidt operators are exactly
such — which lands the covariance operator squarely in the compact class.

### Theorem 1.8 (Hilbert–Schmidt $\Rightarrow$ compact)
Every Hilbert–Schmidt operator on a separable Hilbert space is compact. In
particular, every integral operator $T_k$ with kernel $k \in L^2([a,b]^2)$ is
compact on $L^2[a,b]$.

*Proof.* Choose an orthonormal basis $(e_j)$ of $H$ (it exists by separability,
Theorem 4.3 of Ch. 4) and let $P_N$ be the projection onto
$\operatorname{span}\{e_1,\dots,e_N\}$. Then $T_N := T P_N$ has finite rank (its
range lies in $\operatorname{span}\{Te_1,\dots,Te_N\}$), hence is compact
(Proposition 1.3). For any $x$, writing $x = \sum_j \langle x, e_j\rangle e_j$,
$$
\|(T - T_N)x\| = \Big\|T\!\!\sum_{j>N}\langle x,e_j\rangle e_j\Big\|
\le \sum_{j>N}|\langle x,e_j\rangle|\,\|Te_j\|
\le \|x\|\Big(\sum_{j>N}\|Te_j\|^2\Big)^{1/2},
$$
by Lemma 1.4 of Ch. 6 (to pass $T$ through the tail sum), the triangle
inequality, Cauchy–Schwarz in $\ell^2$ (Theorem 2.1 of Ch. 3), and Bessel.
Hence $\|T - T_N\| \le \big(\sum_{j>N}\|Te_j\|^2
\big)^{1/2} \to 0$, since $\sum_j \|Te_j\|^2 = \|T\|_{\mathrm{HS}}^2 < \infty$. So
$T$ is an operator-norm limit of finite-rank operators, hence compact (Theorem
1.7). The integral-operator case is Theorem 7.2 of Chapter 6 ($T_k$ is HS).
$\blacksquare$

> **Reading (the payoff is now in reach).** The covariance operator of a random
> function with finite total variance has an $L^2$ kernel (Chapter 9), hence is
> Hilbert–Schmidt, hence — by Theorem 1.8 — **compact**. It is also self-adjoint
> and positive (its kernel is symmetric and positive-definite). The spectral
> theorem of §4 therefore applies to it without reservation, and that is functional
> PCA. Everything from here is making that precise.

> **Exercise 3.** Fill in the Bessel/Cauchy–Schwarz step in the proof of Theorem
> 1.8, and conclude $\|T - T_N\| \to 0$. Where is the hypothesis $\sum_j\|Te_j\|^2
> < \infty$ used?

---

## 2. The spectrum

### Definition 2.1 (resolvent set, spectrum, eigenvalues)
For $T \in B(H)$ over $\mathbb{C}$, the **resolvent set** is
$$
\rho(T) = \{\lambda \in \mathbb{C} : T - \lambda I \text{ is a bijection with bounded inverse}\},
$$
and the **spectrum** is $\sigma(T) = \mathbb{C}\setminus\rho(T)$. A scalar
$\lambda$ is an **eigenvalue** (a point of the *point spectrum*) if $T - \lambda I$
is not injective, i.e. $Tx = \lambda x$ for some $x \ne 0$; such $x$ is an
**eigenvector**, and $\ker(T - \lambda I)$ is the **eigenspace**.

### Facts 2.2 (cited: basic spectral properties)
For $T \in B(H)$ on a complex Hilbert space: $\sigma(T)$ is a nonempty closed
subset of $\{|\lambda| \le \|T\|\}$. In **finite** dimensions $\sigma(T)$ is exactly
the set of eigenvalues, but in infinite dimensions there can be spectrum that is
**not** eigenvalues (Example 2.4). *(Credit accounting: of these facts we ever
**use** only the norm bound, and that one is proved right here by the Neumann
series of Chapter 6: if $|\lambda| > \|T\|$ then $T - \lambda I = -\lambda(I -
T/\lambda)$ is invertible by Prop. 2.4 of Ch. 6. Nonemptiness of the spectrum —
a deeper fact whose proof needs complex analysis — is stated for orientation
only and cited; no later argument relies on it.)*

### Proposition 2.3 (self-adjoint spectra are real; eigen-facts)
Let $T \in B(H)$ be self-adjoint. Then:
1. $\langle Tx, x\rangle \in \mathbb{R}$ for all $x$;
2. every eigenvalue is real;
3. eigenvectors for distinct eigenvalues are orthogonal;
4. (cited) $\sigma(T) \subseteq \mathbb{R}$, and if $T$ is positive, $\sigma(T)
   \subseteq [0,\infty)$.

*Proof.* (1) $\langle Tx,x\rangle = \langle x, Tx\rangle = \overline{\langle Tx,x
\rangle}$, so it is real. (2) If $Tx = \lambda x$, $x \ne 0$, then $\lambda\|x\|^2 =
\langle Tx,x\rangle \in \mathbb{R}$, so $\lambda \in \mathbb{R}$. (3) If $Tx =
\lambda x$, $Ty = \mu y$, $\lambda \ne \mu$ (both real), then $\lambda\langle x,y
\rangle = \langle Tx,y\rangle = \langle x,Ty\rangle = \mu\langle x,y\rangle$, so
$(\lambda - \mu)\langle x,y\rangle = 0$ forces $\langle x,y\rangle = 0$. $\blacksquare$

### Example 2.4 (a self-adjoint operator with no eigenvalues)

> **⏭️ Skippable.** Pure motivation (self-adjointness alone need not give an
> eigenvalue ⇒ *compactness* is the hypothesis that rescues the spectral theorem).
> Never cited later; read the one-line moral and move on.

On $L^2[0,1]$ let $(Mf)(t) = t\,f(t)$ (multiplication by $t$, Example 1.7 of Ch. 6
with $\varphi(t) = t$). It is bounded, self-adjoint ($\varphi$ real), and positive.
Its spectrum is $\sigma(M) = [0,1]$, but it has **no eigenvalues**: $Mf = \lambda f$
means $(t-\lambda)f(t) = 0$ for a.e. $t$, and since $t - \lambda \ne 0$ for a.e.
$t$, this forces $f = 0$ in $L^2$. So a perfectly nice self-adjoint operator can be
entirely without eigenvectors. The reason is exactly that $M$ is **not compact**
(its spectrum is a whole interval, not a sequence tending to $0$). $\square$

> **Reading.** Example 2.4 is why we cannot diagonalize all self-adjoint operators:
> there may be nothing to diagonalize *with*. (The full spectral theorem for
> bounded self-adjoint operators replaces "sum over eigenvalues" by an "integral
> against a projection-valued measure" — beyond our needs.) Compactness is what
> guarantees a genuine eigenbasis, as we now show.

> **Exercise 4.** Verify the claims of Example 2.4: multiplication by $t$ on
> $L^2[0,1]$ has no eigenvalues, and deduce it is not compact. (Hint: a nonzero
> compact self-adjoint operator *must* have an eigenvalue, by Lemma 3.2.)

---

## 3. Two lemmas: norm attainment and the top eigenvalue

### Lemma 3.1 (a self-adjoint operator's norm is attained on the diagonal)
For self-adjoint $T \in B(H)$,
$$
\|T\| = \sup_{\|x\| = 1} |\langle Tx, x\rangle| .
$$

*Proof.* Write $M$ for the right-hand side. By Cauchy–Schwarz $|\langle Tx,x
\rangle| \le \|Tx\|\,\|x\| \le \|T\|$ for unit $x$, so $M \le \|T\|$. For the
reverse, use the self-adjoint polarization identity: for all $x,y$,
$$
\langle T(x+y), x+y\rangle - \langle T(x-y), x-y\rangle = 4\,\mathrm{Re}\langle Tx, y\rangle ,
$$
(expand, using $\langle Tx,y\rangle + \langle Ty,x\rangle = 2\,\mathrm{Re}\langle
Tx,y\rangle$ by self-adjointness). Bounding each term on the left by $M\|\cdot\|^2$
and applying the parallelogram law,
$$
4\,\mathrm{Re}\langle Tx,y\rangle \le M\big(\|x+y\|^2 + \|x-y\|^2\big)
= 2M\big(\|x\|^2 + \|y\|^2\big).
$$
For unit $x$ with $Tx \ne 0$, set $y = Tx/\|Tx\|$ (unit): the left side is
$4\,\mathrm{Re}\langle Tx, Tx/\|Tx\|\rangle = 4\|Tx\|$, the right is $2M(1+1) = 4M$,
so $\|Tx\| \le M$. Taking the supremum over unit $x$ gives $\|T\| \le M$. Hence
$\|T\| = M$. $\blacksquare$

> **Exercise 5.** Show self-adjointness is essential in Lemma 3.1: for $T =
> \big(\begin{smallmatrix}0&1\\0&0\end{smallmatrix}\big)$ on $\mathbb{F}^2$,
> compute $\sup_{\|x\|=1}|\langle Tx,x\rangle| = \tfrac12$ while $\|T\| = 1$.

### Lemma 3.2 (compact self-adjoint operators have a top eigenvalue)
Let $T \ne 0$ be compact and self-adjoint. Then $\|T\|$ or $-\|T\|$ is an
eigenvalue of $T$; that is, there is a unit vector $e$ with $Te = \lambda e$ and
$|\lambda| = \|T\|$.

*Proof.* By Lemma 3.1 there are unit vectors $x_n$ with $|\langle Tx_n, x_n\rangle|
\to \|T\|$. Passing to a subsequence, $\langle Tx_n, x_n\rangle \to \lambda$ with
$\lambda \in \mathbb{R}$ (Prop. 2.3) and $|\lambda| = \|T\| =: M > 0$. Now
$$
\|Tx_n - \lambda x_n\|^2 = \|Tx_n\|^2 - 2\lambda\langle Tx_n, x_n\rangle + \lambda^2
\le M^2 - 2\lambda\langle Tx_n, x_n\rangle + M^2 \to 2M^2 - 2\lambda^2 = 0,
$$
using $\|Tx_n\| \le M$ and $\lambda^2 = M^2$. So $Tx_n - \lambda x_n \to 0$. By
compactness, a subsequence has $Tx_n \to z$; then $\lambda x_n = Tx_n - (Tx_n -
\lambda x_n) \to z$, so (as $\lambda \ne 0$) $x_n \to e := z/\lambda$, a unit
vector. Continuity of $T$ gives $Te = \lim_n Tx_n = z = \lambda e$. $\blacksquare$

> **Reading (where compactness earns its keep).** Compare with Example 2.4. For the
> non-compact $M$, the analogous "approximate eigenvectors" $x_n$ exist but never
> converge, so no eigenvector is born. Compactness is exactly the hypothesis that
> turns an *approximate* eigenvector into a *genuine* one — by extracting a
> convergent subsequence from $(Tx_n)$. This is the same convexity-vs-compactness
> theme as the projection theorem (Chapter 3), now producing eigenvectors.

> **Exercise 6.** Prove Proposition 2.3(3) directly, and give the $2\times2$
> Hermitian-matrix instance, confirming eigenvectors for distinct eigenvalues are
> orthogonal.

---

## 4. The spectral theorem for compact self-adjoint operators

### Theorem 4.1 (spectral theorem)
Let $T$ be a compact self-adjoint operator on a Hilbert space $H$. Then there is a
finite or countably infinite orthonormal system $(e_k)$ of eigenvectors, with real
eigenvalues $(\lambda_k)$, such that:

1. $|\lambda_1| \ge |\lambda_2| \ge \cdots > 0$, and if there are infinitely many,
   $\lambda_k \to 0$;
2. $(e_k)$ is an orthonormal **basis of $\overline{\operatorname{ran}T} = (\ker
   T)^\perp$**, and adjoining any orthonormal basis of $\ker T$ (eigenvectors for
   eigenvalue $0$) gives an orthonormal basis of all of $H$;
3. for every $x \in H$,
   $$
   Tx = \sum_k \lambda_k \langle x, e_k\rangle\, e_k .
   $$

*Proof.* **Construction.** Set $H_1 = H$, $T_1 = T$. If $T_1 = 0$ stop. Otherwise
Lemma 3.2 gives a unit eigenvector $e_1$ with $Te_1 = \lambda_1 e_1$, $|\lambda_1| =
\|T\|$. Let $H_2 = \{e_1\}^\perp$ — a closed subspace (Proposition 5.2 of Ch. 3),
hence itself a Hilbert space. It is **$T$-invariant**: if $x \perp e_1$ then
$\langle Tx, e_1\rangle = \langle x, Te_1\rangle = \lambda_1\langle x, e_1\rangle =
0$, so $Tx \in H_2$. The restriction $T_2 = T|_{H_2}$ is again compact (a bounded
sequence in $H_2$ is bounded in $H$, and the limit of $Tx_{n_k}$ stays in the
closed $H_2$), self-adjoint (the defining identity holds in particular for
$x, y \in H_2$), with $\|T_2\| \le \|T\|$ (the supremum runs over a smaller set).
Repeat: at stage $k$ obtain $e_k \in
\{e_1,\dots,e_{k-1}\}^\perp$, $Te_k = \lambda_k e_k$, $|\lambda_k| = \|T_k\| \le
|\lambda_{k-1}|$. The process either **terminates** (some $T_{n+1} = 0$ on
$\{e_1,\dots,e_n\}^\perp$, so that subspace lies in $\ker T$) or yields an infinite
orthonormal sequence.

**Eigenvalues tend to $0$.** If infinitely many $|\lambda_k| \ge \delta > 0$, then
for $k \ne m$, $\|Te_k - Te_m\|^2 = \|\lambda_k e_k - \lambda_m e_m\|^2 = \lambda_k^2
+ \lambda_m^2 \ge 2\delta^2$, so $(Te_k)$ has no convergent subsequence though
$(e_k)$ is bounded — contradicting compactness. Hence $\lambda_k \to 0$.

**Expansion.** For $x \in H$ put $r_n = x - \sum_{k=1}^n \langle x, e_k\rangle e_k
\in \{e_1,\dots,e_n\}^\perp = H_{n+1}$, with $\|r_n\| \le \|x\|$ (Bessel). Since
$Te_k = \lambda_k e_k$,
$$
Tx - \sum_{k=1}^n \lambda_k\langle x,e_k\rangle e_k = T r_n,
\qquad \|Tr_n\| = \|T_{n+1}r_n\| \le \|T_{n+1}\|\,\|r_n\| = |\lambda_{n+1}|\,\|x\| \to 0.
$$
So $Tx = \sum_k \lambda_k\langle x, e_k\rangle e_k$ (in the terminating case the sum
is finite and $Tr_n = 0$ exactly).

**Basis of $(\ker T)^\perp$.** For self-adjoint $T$, $\ker T = (\operatorname{ran}
T)^\perp$ (since $Tx = 0 \iff \langle x, Ty\rangle = \langle Tx, y\rangle = 0\
\forall y$), so $(\ker T)^\perp = \overline{\operatorname{ran}T}$. Each $e_k =
\lambda_k^{-1}Te_k \in \operatorname{ran}T$, and the expansion shows
$\operatorname{ran}T \subseteq \overline{\operatorname{span}}\{e_k\}$; conversely if
$x \perp$ every $e_k$ then $Tx = \sum_k\lambda_k\cdot0 = 0$, i.e. $x \in \ker T$.
Hence $(e_k)$ is an orthonormal basis of $(\ker T)^\perp$, and $H = \ker T \oplus
\overline{\operatorname{span}}\{e_k\}$. $\blacksquare$

> **Reading (this is the theorem we came for).** A compact self-adjoint operator is
> diagonal in a suitable orthonormal basis, **exactly like a symmetric matrix** —
> the only new feature is that the eigenvalues form a sequence tending to $0$ (and
> $\lambda = 0$ may have a large eigenspace, $\ker T$). For a **positive** compact
> self-adjoint operator the eigenvalues are $\ge 0$ (Exercise 7), and we order them
> $\lambda_1 \ge \lambda_2 \ge \cdots \ge 0$. When $T$ is the covariance operator of
> a random function, this is precisely: *the data have an orthonormal basis of
> principal component functions $e_k$, with variances $\lambda_k$ decaying to $0$.*

### Corollary 4.2 (spectrum of a compact self-adjoint operator)
For compact self-adjoint $T$ on an infinite-dimensional $H$, $\sigma(T) = \{0\}
\cup \{\lambda_k\}$, each $\lambda_k \ne 0$ is an eigenvalue of finite
multiplicity, and $0 \in \sigma(T)$ (it is the only possible accumulation point).

*Proof.* The $\lambda_k$ are eigenvalues by construction; finite multiplicity
because an infinite orthonormal eigenset for a single $\lambda \ne 0$ would
contradict $\lambda_k \to 0$. That $0 \in \sigma(T)$: if $0 \in \rho(T)$ then $T$ is
invertible, so $I = T^{-1}T$ would be compact (Theorem 1.7) — impossible in
infinite dimensions (Exercise 1). Any other $\lambda \notin \{0\}\cup\{\lambda_k\}$
lies in $\rho(T)$: since $\lambda_k \to 0$ and $\lambda \ne 0,\lambda_k$, we have
$\delta := \min\big(|\lambda|,\, \inf_k|\lambda_k - \lambda|\big) > 0$, and the
diagonal operator
$Sx = \sum_k (\lambda_k - \lambda)^{-1}\langle x, e_k\rangle e_k - \lambda^{-1}
\big(x - \sum_k\langle x, e_k\rangle e_k\big)$
is bounded by $1/\delta$: the two summands are orthogonal ($x - \sum_k\langle
x,e_k\rangle e_k \in \ker T$ by Theorem 4.1(2)), so Pythagoras and Parseval give
$\|Sx\|^2 \le \delta^{-2}\|x\|^2$. And $S$ inverts $T - \lambda I$: both
compositions send each $e_k$ to itself (there $T - \lambda I$ acts as $\lambda_k - \lambda$)
and each vector of $\ker T$ (where it acts as $-\lambda$), hence act as the
identity on $\overline{\operatorname{span}}(\{e_k\} \cup \ker T) = H$
(Theorem 4.1(2)) by linearity and continuity. $\blacksquare$

> **Exercise 7 (\*necessary).** Show a positive operator has nonnegative eigenvalues, so the
> eigenvalues of a positive compact self-adjoint operator may be ordered $\lambda_1
> \ge \lambda_2 \ge \cdots \ge 0$.

---

## 5. Variational characterization, optimal truncation, and the calculus

The spectral theorem has three consequences that are, almost verbatim, the
statements of principal component analysis. Throughout, $T$ is **compact, positive,
self-adjoint**, with eigenpairs $(\lambda_k, e_k)$, $\lambda_1 \ge \lambda_2 \ge
\cdots \ge 0$.

### Theorem 5.1 (Rayleigh quotient and Courant–Fischer min–max)
$$
\lambda_1 = \max_{\|x\|=1}\langle Tx, x\rangle, \qquad
\lambda_k = \max_{\substack{\|x\|=1\\ x \perp e_1,\dots,e_{k-1}}}\langle Tx, x\rangle ,
$$
the maxima attained at $x = e_1, \dots, e_k$. More symmetrically (Courant–Fischer),
$\lambda_k = \max_{\dim V = k}\ \min_{x\in V,\,\|x\|=1}\langle Tx, x\rangle$.

*Proof.* Decompose $x = \sum_j \langle x,e_j\rangle e_j + x_0$ with $x_0 \in
\ker T$ (Theorem 4.1(2)). By the expansion of Theorem 4.1(3) and continuity of
the inner product (Proposition 2.6 of Ch. 3),
$$
\langle Tx, x\rangle = \sum_j \lambda_j |\langle x, e_j\rangle|^2 \le \lambda_1
\sum_j |\langle x,e_j\rangle|^2 \le \lambda_1\|x\|^2,
$$
using Bessel in the last step, with equality at $x = e_1$; this proves the
$\lambda_1$ formula. For $\lambda_k$,
restrict to $x \perp e_1,\dots,e_{k-1}$, so $\langle x, e_j\rangle = 0$ for $j < k$
and the sum starts at $j = k$, giving $\langle Tx,x\rangle \le \lambda_k\|x\|^2$
with equality at $e_k$. The Courant–Fischer form is proved by the dimension
count worked in Exercise 8. $\blacksquare$

> **Reading (this *is* PCA).** Read $\langle Tx, x\rangle$ as "the variance of the
> data in direction $x$" (Chapter 10 makes this literal: $\langle \mathcal C x, x
> \rangle = \operatorname{Var}\langle X, x\rangle$). Then Theorem 5.1 says: the
> first principal component $e_1$ is the **direction of maximal variance**; the
> $k$-th is the direction of maximal variance **among those orthogonal to the
> previous ones**; and the variance captured is $\lambda_k$. This is the textbook
> definition of principal components — now a theorem about a covariance operator on
> a function space.

> **Exercise 8 (\*necessary).** Prove the Courant–Fischer min–max identity $\lambda_k = \max_{\dim
> V = k}\min_{x\in V,\,\|x\|=1}\langle Tx,x\rangle$. (Hint: any $k$-dimensional $V$
> meets $\{e_1,\dots,e_{k-1}\}^\perp$; and $V = \operatorname{span}\{e_1,\dots,e_k\}$
> attains it.)

### Theorem 5.2 (optimal low-rank approximation)
Let $T_n = \sum_{k=1}^n \lambda_k\langle\cdot, e_k\rangle e_k$ (the truncation to
the top $n$ eigencomponents). Then $T_n$ is the **best rank-$\le n$ approximation**
of $T$ in both the operator and Hilbert–Schmidt norms:
$$
\|T - T_n\| = |\lambda_{n+1}|, \qquad
\|T - T_n\|_{\mathrm{HS}}^2 = \sum_{k>n}\lambda_k^2,
$$
and no operator $S$ of rank $\le n$ achieves a smaller error in either norm
(Eckart–Young).

*Proof.* $T - T_n = \sum_{k>n}\lambda_k\langle\cdot,e_k\rangle e_k$ is compact
self-adjoint with eigenvalues $\{\lambda_k\}_{k>n}$, so its operator norm is the
top one, $|\lambda_{n+1}|$ (Lemma 3.2 applied to $T - T_n$: its norm is the
largest eigenvalue modulus), and its HS norm squared is $\sum_j\|(T-T_n)e_j\|^2 =
\sum_{k>n}\lambda_k^2$ (computing in the eigenbasis completed across $\ker T$).

*Optimality in operator norm.* Suppose $S$ has rank $\le n$. The restriction of
$S$ to the $(n+1)$-dimensional space $E := \operatorname{span}\{e_1,\dots,
e_{n+1}\}$ has rank $\le n < \dim E$, so by rank–nullity there is $x \ne 0$ in
$E$ with $Sx = 0$. For such $x$,
expanding in the eigenbasis,
$\|(T-S)x\|^2 = \|Tx\|^2 = \sum_{k\le n+1}\lambda_k^2|\langle x,e_k\rangle|^2 \ge
\lambda_{n+1}^2\|x\|^2$, forcing $\|T - S\| \ge \lambda_{n+1}$.

*Optimality in Hilbert–Schmidt norm* is the Mirsky half of the
Eckart–Young–Mirsky theorem; its standard proof runs through singular-value
inequalities that this book does not develop, and we **cite** it (no later
result relies on this half; the operator-norm half above and the error formulas
are what Chapter 10 uses). $\blacksquare$

> **Reading (this is dimension reduction).** Theorem 5.2 is the exact justification
> of keeping the top $n$ principal components: the truncation $T_n$ is the
> *optimal* $n$-dimensional summary of $T$, and the error it leaves —
> $\sum_{k>n}\lambda_k^2$ in HS norm, or in statistical terms the **unexplained
> variance** $\sum_{k>n}\lambda_k$ — is as small as any rank-$n$ object can make it.
> The "scree plot" of $\lambda_k$ and the rule "retain enough components to explain
> $95\%$ of variance" are this theorem in applied dress.

### Proposition 5.3 (functional calculus and the square root)
For a positive compact self-adjoint $T$ and a function $g : [0,\infty) \to
\mathbb{R}$ with $g(0) = 0$ and $\sup_k |g(\lambda_k)| < \infty$, define
$g(T)x = \sum_k g(\lambda_k)\langle x,e_k\rangle e_k$. Then $g(T)$ is a bounded
self-adjoint operator with $\|g(T)\| = \sup_k|g(\lambda_k)|$, and $\sqrt{T} :=
g(T)$ with $g = \sqrt{\cdot}$ is the unique positive operator with
$(\sqrt T)^2 = T$.

*Proof.* The series converges for every $x$ by Riesz–Fischer (Theorem 2.3 of
Ch. 4: the coefficients $g(\lambda_k)\langle x, e_k\rangle$ are square-summable
since $|g(\lambda_k)|$ is bounded and Bessel applies), and Parseval gives
$\|g(T)x\|^2 = \sum_k |g(\lambda_k)|^2|\langle x,e_k\rangle|^2 \le
\sup_k|g(\lambda_k)|^2\,\|x\|^2$, with equality approached along $x = e_k$; so
$g(T)$ is bounded with the stated norm. Self-adjointness holds because the
coefficients $g(\lambda_k)$ are real ($\langle g(T)x, y\rangle = \sum_k
g(\lambda_k)\langle x,e_k\rangle\overline{\langle y,e_k\rangle} = \langle x,
g(T)y\rangle$, by continuity of the inner product). For $g = \sqrt\cdot$
(bounded on $[0,\lambda_1]$): $(\sqrt T)^2 e_k = (\sqrt{\lambda_k})^2 e_k =
\lambda_k e_k = Te_k$ and both sides vanish on $\ker T$, so $(\sqrt T)^2 = T$ on
$\overline{\operatorname{span}}(\{e_k\}\cup\ker T) = H$ (Theorem 4.1(2));
positivity is immediate from $\sqrt{\lambda_k} \ge 0$ and Parseval. Uniqueness:
a positive square root commutes with $T$ (from $S^2 = T$: $ST = S^3 = TS$),
hence preserves each eigenspace and $\ker T$, and must act there as the
nonnegative scalar root (carried out in Exercise 9). $\blacksquare$

> **In practice.** The square root and, where $T$ is invertible on its range, the
> inverse $T^{-1/2}$, are the **whitening / Mahalanobis** transforms of functional
> data: $T^{-1/2}$ rescales each principal direction by $1/\sqrt{\lambda_k}$ to make
> the covariance the identity, exactly as in multivariate statistics — but now the
> "coordinates" are the eigenfunctions $e_k$.

> **Exercise 9.** Construct the positive square root $\sqrt T$ of a positive
> compact self-adjoint $T$ via the functional calculus, and prove it is the unique
> positive operator with $(\sqrt T)^2 = T$.

---

## 6. The capstone example: diagonalizing the Brownian operator

### Example 6.1 (Karhunen–Loève expansion of Brownian motion)
Let $T$ be the integral operator on $L^2[0,1]$ with kernel $k(s,t) = \min(s,t)$
(Example 5.4 of Ch. 6): compact (HS, since $k \in L^2$), self-adjoint (real
symmetric), positive. Solve $Te = \lambda e$, i.e.
$$
\int_0^1 \min(s,t)\,e(t)\,dt = \lambda\,e(s),
\qquad\text{i.e.}\qquad \int_0^s t\,e(t)\,dt + s\!\int_s^1 e(t)\,dt = \lambda e(s).
$$
For $\lambda \ne 0$ the right side of the equation is a continuous function of
$s$ (integrals of $L^1$ functions), so $e$ is continuous; feeding that back, the
right side is then $C^1$, so $e$ is $C^1$, and once more, $C^2$ — the standard
bootstrap that legitimizes differentiating. Differentiating once gives $\lambda
e'(s) = \int_s^1 e(t)\,dt$; differentiating
again, $\lambda e''(s) = -e(s)$, i.e. $e'' + \omega^2 e = 0$ with $\omega^2 =
1/\lambda$. The boundary conditions fall out of the integral equation: at $s=0$,
$\lambda e(0) = 0 \Rightarrow e(0) = 0$; at $s=1$, $\lambda e'(1) = \int_1^1 e = 0
\Rightarrow e'(1) = 0$. So $e(s) = \sin(\omega s)$ with $\cos\omega = 0$, giving
$$
\omega_k = \Big(k - \tfrac12\Big)\pi, \qquad
\lambda_k = \frac{1}{\big((k-\tfrac12)\pi\big)^2}, \qquad
e_k(t) = \sqrt2\,\sin\!\Big(\big(k-\tfrac12\big)\pi t\Big), \quad k = 1,2,\dots
$$
(the $\sqrt2$ normalizes $\int_0^1 e_k^2 = 1$). The eigenvalues are positive and
$\lambda_k \to 0$ like $k^{-2}$, exactly as the spectral theorem requires, and the
eigenfunctions form an orthonormal basis of **all** of $L^2[0,1]$ because $\ker T
= \{0\}$: by the positivity identity of Example 5.4 (Ch. 6), $\langle Tf,
f\rangle = \int_0^1\big(\int_u^1 f\big)^2 du$, so $Tf = 0$ forces $\int_u^1 f = 0$
for a.e. $u$, hence $f = 0$ a.e. By the spectral theorem,
$$
\min(s,t) = \sum_{k=1}^\infty \lambda_k\, e_k(s)\,e_k(t)
= \sum_{k=1}^\infty \frac{2\,\sin\!\big((k-\tfrac12)\pi s\big)\sin\!\big((k-\tfrac12)\pi t\big)}{\big((k-\tfrac12)\pi\big)^2},
$$
as an identity in $L^2([0,1]^2)$ (the Hilbert–Schmidt expansion of the kernel,
Theorem 7.2 of Ch. 6); Mercer's theorem — previewed in Exercise 10 — upgrades the
convergence to uniform.
This is the **Karhunen–Loève expansion of Brownian motion** (Chapter 10): Brownian
motion is $W(t) = \sum_k \sqrt{\lambda_k}\,Z_k\,e_k(t)$ with i.i.d. standard normal
$Z_k$ — its principal components are sine functions, with variances $\lambda_k$.
$\square$

> **Exercise 10 (\*necessary).** Verify the **trace identity** $\sum_{k=1}^\infty \lambda_k =
> \int_0^1 k(s,s)\,ds$ for Example 6.1: show $\sum_k \big((k-\tfrac12)\pi\big)^{-2}
> = \tfrac12 = \int_0^1 s\,ds$. (Use $\sum_{k\ge1}(k-\tfrac12)^{-2} = \pi^2/2$.)
> This previews **Mercer's theorem**: for a continuous positive-definite kernel,
> $k(s,t) = \sum_k \lambda_k e_k(s)\overline{e_k(t)}$ converges uniformly and
> $\sum_k\lambda_k = \int k(s,s)\,ds$ (the total variance).

---

## 7. What we built, and the bridge to Chapter 8 and Part II

Part I culminates here. We isolated the **compact operators** — those that tame the
non-compact unit ball (§1) — and proved **Hilbert–Schmidt $\Rightarrow$ compact**,
so integral and covariance operators qualify (Theorem 1.8). We saw that
self-adjointness alone is not enough for eigenvalues (Example 2.4), that a
self-adjoint operator attains its norm on the diagonal (Lemma 3.1), and that
**compactness manufactures a top eigenvalue** (Lemma 3.2). Iterating gave the
**spectral theorem** (Theorem 4.1): a compact self-adjoint operator is diagonal in
an orthonormal eigenbasis with real eigenvalues $\lambda_k \to 0$. Its
consequences are PCA itself — the **Rayleigh/min–max** characterization of
eigenvalues as maximal variances (Theorem 5.1) and the **optimality of truncation**
for dimension reduction (Theorem 5.2) — and we diagonalized the **Brownian
covariance operator** explicitly (Example 6.1), meeting the Karhunen–Loève
expansion in advance.

**Two roads now open.** Chapter 8 (**reproducing kernel Hilbert spaces**) returns
to the defect that pointwise evaluation is discontinuous on $L^2$ (Chapters 1, 5):
it builds the Hilbert spaces of genuine functions where evaluation *is* continuous,
governed by a positive-definite kernel whose eigen-decomposition is exactly the
Mercer expansion glimpsed in Exercise 10 — the bridge between this spectral theory
and statistical learning. Then **Part II** begins: a random function has a **mean
function** and a **covariance operator** (Chapter 9), the covariance operator is
compact positive self-adjoint, and the spectral theorem applied to it is the
**Karhunen–Loève expansion / functional PCA** (Chapter 10) — the optimal
coordinates in which to do statistics on functions. Everything we built in Part I
was for this.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** If $I$ were compact, $I(B) = B$ would be relatively compact, i.e.
the closed unit ball would be compact — contradicting Riesz's theorem (Theorem 7.3
of Ch. 2) in infinite dimensions. Equivalently, an orthonormal sequence $(e_k)$ is
bounded but $Ie_k = e_k$ has no convergent subsequence ($\|e_k - e_m\| = \sqrt2$).
So $I$ is not compact; compactness genuinely excludes the identity. $\blacksquare$

**Exercise 2.** For $k(s,t) = \sum_{i=1}^n a_i(s)\overline{b_i(t)}$,
$(Tf)(s) = \int k(s,t)f(t)\,dt = \sum_{i=1}^n a_i(s)\int \overline{b_i(t)}f(t)\,dt
= \sum_{i=1}^n \langle f, b_i\rangle\, a_i(s)$, so $\operatorname{ran}T \subseteq
\operatorname{span}\{a_1,\dots,a_n\}$ has dimension $\le n$. A finite-rank operator
is compact (Proposition 1.3). $\blacksquare$

**Exercise 3.** With $x = \sum_j\langle x,e_j\rangle e_j$, linearity and the
triangle inequality give $\|T(I-P_N)x\| = \|\sum_{j>N}\langle x,e_j\rangle Te_j\|
\le \sum_{j>N}|\langle x,e_j\rangle|\,\|Te_j\|$; Cauchy–Schwarz on the two
sequences $(\langle x,e_j\rangle)_{j>N}$ and $(\|Te_j\|)_{j>N}$ bounds this by
$(\sum_{j>N}|\langle x,e_j\rangle|^2)^{1/2}(\sum_{j>N}\|Te_j\|^2)^{1/2} \le \|x\|
(\sum_{j>N}\|Te_j\|^2)^{1/2}$ (Bessel). So $\|T - TP_N\| \le (\sum_{j>N}
\|Te_j\|^2)^{1/2}$, and this tail of the convergent series $\sum_j\|Te_j\|^2 =
\|T\|_{\mathrm{HS}}^2$ tends to $0$ — exactly where finiteness of the HS norm is
used. $\blacksquare$

**Exercise 4.** $Mf = \lambda f$ means $(t-\lambda)f(t) = 0$ for a.e. $t$; the set
$\{t : t = \lambda\}$ is a single point, hence null, so $t - \lambda \ne 0$ a.e.,
forcing $f = 0$ in $L^2$. Thus $M$ has no eigenvalues. If $M$ were compact, being
self-adjoint and nonzero it would have an eigenvalue by Lemma 3.2 — contradiction.
So $M$ is not compact. $\blacksquare$

**Exercise 5.** For $T = \big(\begin{smallmatrix}0&1\\0&0\end{smallmatrix}\big)$
and $x = (x_1, x_2)$ with $|x_1|^2 + |x_2|^2 = 1$: $Tx = (x_2, 0)$, so $\langle Tx,
x\rangle = x_2\overline{x_1}$, and $|\langle Tx,x\rangle| = |x_1||x_2| \le \tfrac12$
(AM–GM), attained at $|x_1| = |x_2| = 1/\sqrt2$. But $\|T\| = 1$ (its only nonzero
singular value: $T^*T = \operatorname{diag}(0,1)$). So $\sup_{\|x\|=1}|\langle Tx,x
\rangle| = \tfrac12 < 1 = \|T\|$, and Lemma 3.1 fails — because $T$ is not
self-adjoint ($T^* \ne T$). $\blacksquare$

**Exercise 6.** If $Tx = \lambda x$, $Ty = \mu y$ with $\lambda \ne \mu$ (real by
Prop. 2.3(2)), then $\lambda\langle x,y\rangle = \langle Tx, y\rangle = \langle x,
Ty\rangle = \overline\mu\langle x,y\rangle = \mu\langle x,y\rangle$, so $(\lambda -
\mu)\langle x,y\rangle = 0$ and $\langle x,y\rangle = 0$. For $A = \operatorname
{diag}(1,2)$ on $\mathbb{R}^2$, eigenvectors $e_1, e_2$ are orthogonal — the
familiar fact, now seen as an instance. $\blacksquare$

**Exercise 7 (positive $\Rightarrow$ nonnegative eigenvalues).** If $T$ is positive
and $Te = \lambda e$ with $\|e\| = 1$, then $\lambda = \langle Te, e\rangle \ge 0$.
Combined with Prop. 2.3(4), $\sigma(T) \subseteq [0,\infty)$, and the spectral
eigenvalues may be ordered $\lambda_1 \ge \lambda_2 \ge \cdots \ge 0$.
$\blacksquare$

**Exercise 8 (Courant–Fischer).** Suppose $V \subseteq H$ with $\dim V = k$. The
linear map $V \to \mathbb{F}^{k-1}$, $x \mapsto \big(\langle x, e_1\rangle,
\dots, \langle x, e_{k-1}\rangle\big)$, has $\dim V = k > k-1$, so by
rank–nullity its kernel contains a nonzero $x$ — that is, $V$ meets
$\{e_1,\dots,e_{k-1}\}^\perp$ in a nonzero vector. For that $x$, the Rayleigh
bound of Theorem 5.1 gives $\langle Tx,x\rangle \le \lambda_k\|x\|^2$, so
$\min_{x\in V,\|x\|=1}\langle Tx,x\rangle \le \lambda_k$ for *every*
$k$-dimensional $V$. Taking $V = \operatorname{span}\{e_1,\dots,e_k\}$ achieves
$\lambda_k$: on this $V$, $\langle Tx,x\rangle = \sum_{j\le k}\lambda_j
|\langle x,e_j\rangle|^2 \ge \lambda_k\|x\|^2$ (each $\lambda_j \ge \lambda_k$
for $j \le k$), with equality at $x = e_k$. Hence
$\max_{\dim V=k}\min_{x\in V,\|x\|=1}\langle Tx,x\rangle = \lambda_k$. $\blacksquare$

**Exercise 9 (the square root).** Define $\sqrt T\,x = \sum_k \sqrt{\lambda_k}
\langle x,e_k\rangle e_k$ (legitimate: $\sqrt{\lambda_k} \to 0$, so $\sqrt T$ is
even compact). It is self-adjoint and positive (diagonal with nonnegative
entries), and $(\sqrt T)^2 x = \sum_k(\sqrt{\lambda_k})^2\langle x,e_k\rangle e_k =
\sum_k\lambda_k\langle x,e_k\rangle e_k = Tx$. Uniqueness: any positive $S$ with
$S^2 = T$ commutes with $T$ ($ST = S^3 = TS$), hence preserves each eigenspace
($Tx = \lambda x \Rightarrow T(Sx) = S(Tx) = \lambda\,Sx$). On the
finite-dimensional $\lambda_k$-eigenspace, $S$ is positive self-adjoint with
$S^2 = \lambda_k I$, so by the finite-dimensional spectral theorem its
eigenvalues $\mu \ge 0$ satisfy $\mu^2 = \lambda_k$, forcing $S =
\sqrt{\lambda_k}\,I$ there. On $\ker T$: $\|Sx\|^2 = \langle S^2 x, x\rangle =
\langle Tx, x\rangle = 0$, so $S$ vanishes there. Thus $S$ agrees with $\sqrt T$
on $\{e_k\} \cup \ker T$, whose closed span is $H$ (Theorem 4.1(2)), so $S =
\sqrt T$ by linearity and continuity. $\blacksquare$

**Exercise 10.** $\sum_{k\ge1}\lambda_k = \sum_{k\ge1}\big((k-\tfrac12)\pi\big)^{-2}
= \pi^{-2}\sum_{k\ge1}(k-\tfrac12)^{-2}$. Now $\sum_{k\ge1}(k-\tfrac12)^{-2} =
\sum_{\text{odd } m\ge1} (m/2)^{-2} = 4\sum_{\text{odd }m}m^{-2} = 4\cdot
\tfrac{\pi^2}{8} = \tfrac{\pi^2}{2}$ (using $\sum_{\text{odd}}m^{-2} = \pi^2/8$ from
Ch. 4, Exercise 6). Hence $\sum_k\lambda_k = \pi^{-2}\cdot\tfrac{\pi^2}{2} =
\tfrac12 = \int_0^1 s\,ds = \int_0^1 \min(s,s)\,ds$, confirming the trace identity.
$\blacksquare$

---

← [Chapter 6: Operators, functionals & Riesz](06_operators_riesz.md) · [README](README.md) · → [Chapter 8: Reproducing kernel Hilbert spaces](08_rkhs.md)


\newpage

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


\newpage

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


\newpage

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


\newpage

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


\newpage

# Chapter 12 — The Registration Problem

*This chapter is the hinge of the book. Part II built a complete statistical theory
on the $L^2$ geometry — mean, covariance, functional PCA, smoothing — and Chapter
10 §7 warned that this geometry misrepresents curves differing in **timing**. Here
we make the warning precise and turn it into a research program. We define **phase**
(timing) and **amplitude** (shape) variation, build the **group of warping
functions** that re-times curves, and then prove the negative results that force
Part III: the $L^2$ distance is **not invariant** under warping; minimizing it over
warpings is degenerate (the **pinching** catastrophe); and phase variation corrupts
both the mean and PCA. The chapter ends with a precise wish list — a
warping-invariant metric — which the Fisher–Rao metric of Part III answers.*

**Prerequisites.** [Chapter 1](01_metric_spaces.md) (metrics), [Chapter 5](05_lebesgue_lp.md)
($L^2$, change of variables), [Chapter 10](10_karhunen_loeve_fpca.md) (fPCA and the
§7 time-shift example), the [Prologue](00_prologue.md) (growth curves, the two-bump
mean). Undergraduate calculus (monotone changes of variable).

> **The spine of the chapter.** Two definitions and three impossibilities. The
> **warping group** $\Gamma$ (Definition 2.1) acts on functions by re-timing. The
> $L^2$ distance is **not $\Gamma$-invariant** (Proposition 4.1), it permits
> **pinching to zero** (Theorem 4.3), and the cross-sectional **mean blurs** under
> phase variation (Proposition 5.1). The cure named at the end — a warping-invariant
> distance (the wish list of §6) — is the whole content of Part III.

---

## 0. Orientation

Recall the growth curves of the Prologue. Two children can differ because one is
simply taller at every age (**amplitude**: a difference in the $y$-values) or
because one's adolescent growth spurt comes earlier (**phase**: a difference along
the $t$-axis). The standard $L^2$ machinery compares curves *at fixed times* — it
asks "how different are $f(t)$ and $g(t)$ for each $t$?" — which is exactly right for
amplitude and exactly wrong for phase: two identical spurts shifted in time look,
to $L^2$, like large disagreement everywhere between the spurts. The consequences
(Chapter 10 §7, Prologue) are concrete and bad: blurred means, inflated variances,
PCA spending many components on one timing parameter.

The remedy must operate on the **time axis itself**, treating *when* things happen as
data to be aligned. This chapter sets up the problem — phase/amplitude, the warping
group, the registration task — and then demonstrates, by explicit computation, that
the obvious approach (align by minimizing $L^2$ distance) is not merely suboptimal
but *fundamentally broken*. That demonstration is the motivation for the new
geometry of Part III.

---

## 1. Phase and amplitude

### Definition 1.1 (phase and amplitude variation)
Consider functions $f : [0,1] \to \mathbb{R}$. **Amplitude variation** is variation
in the *values* a curve takes (its height, shape, the magnitude of its features).
**Phase variation** is variation in the *timing* of those features (when a peak
occurs, how fast a rise happens) — formally, variation produced by re-parameterizing
the domain.

The idealized model separates them. A collection of curves exhibits **pure phase
variation** if
$$
f_i(t) = g\big(\gamma_i(t)\big), \qquad i = 1,\dots,n,
$$
for a single **template** $g$ and individual **warping functions** $\gamma_i$ (§2):
every curve is the *same shape*, re-timed. The general model allows both,
$$
f_i = g_i \circ \gamma_i,
$$
where the $g_i$ (the **aligned shapes**, carrying amplitude) differ and the
$\gamma_i$ (carrying phase) re-time them. The **registration problem** is to recover
this separation from the observed $f_i$.

> **Reading (the running example).** For growth-velocity curves, $g_i$ encodes *how
> big* each child's growth spurt is (amplitude) and $\gamma_i$ encodes *when* it
> happens (phase). A child with an early spurt has a $\gamma_i$ that "runs the clock
> fast" early on. The scientific questions — is the spurt earlier in girls? does
> nutrition affect its magnitude? — are questions about $\gamma_i$ (phase) and $g_i$
> (amplitude) *separately*, and conflating them, as $L^2$ does, answers neither.

---

## 2. Warping functions and the group $\Gamma$

The mathematical object carrying phase is the warping function.

### Definition 2.1 (warping function; the group $\Gamma$)
A **warping function** (or time-warp, reparameterization) of $[0,1]$ is a map
$\gamma : [0,1] \to [0,1]$ that is
- **boundary-preserving:** $\gamma(0) = 0$, $\gamma(1) = 1$;
- **strictly increasing** and continuous (an orientation-preserving homeomorphism;
  for the smooth theory, a diffeomorphism with $\gamma' > 0$).

Let $\Gamma$ denote the set of all warping functions. The group acts on a function
$f$ by **composition** (re-timing): $(f, \gamma) \mapsto f \circ \gamma$.

### Proposition 2.2 ($\Gamma$ is a group acting on functions)
$\Gamma$ is a group under composition $\circ$, with identity $\gamma_{\mathrm{id}}(t)
= t$ and inverses $\gamma^{-1} \in \Gamma$. The map $(f,\gamma) \mapsto f\circ\gamma$
is a **right group action**: $(f\circ\gamma_1)\circ\gamma_2 = f\circ(\gamma_1\circ
\gamma_2)$ and $f\circ\gamma_{\mathrm{id}} = f$.

*Proof.* *Closure:* if $\gamma_1,\gamma_2 \in \Gamma$, then $\gamma_1\circ\gamma_2$
is continuous, strictly increasing (a composition of strictly increasing maps), and
preserves $0,1$ (since $\gamma_2(0)=0 \Rightarrow \gamma_1(\gamma_2(0))=\gamma_1(0)=0$,
likewise at $1$); so $\gamma_1\circ\gamma_2 \in \Gamma$. *Identity:* $\gamma_{\mathrm
{id}} \in \Gamma$ and $\gamma\circ\gamma_{\mathrm{id}} = \gamma_{\mathrm{id}}\circ
\gamma = \gamma$. *Inverses:* a strictly increasing continuous bijection of $[0,1]$
preserving the endpoints has an inverse with the same properties, so $\gamma^{-1}\in\Gamma$.
Associativity of $\circ$ is automatic. The action axioms are the associativity and
identity laws of composition. $\blacksquare$

### Proposition 2.3 (warpings are probability distribution functions)
Every $\gamma \in \Gamma$ (smooth) satisfies $\gamma' > 0$ and
$$
\int_0^1 \gamma'(t)\,dt = \gamma(1) - \gamma(0) = 1 ,
$$
so $\gamma'$ is a probability density on $[0,1]$ and $\gamma$ is its cumulative
distribution function.

*Proof.* Suppose $\gamma \in \Gamma$ is smooth — a diffeomorphism with
$\gamma' > 0$ (Definition 2.1). We need to show $\gamma'$ is a probability
density on $[0,1]$ whose cumulative distribution function is $\gamma$. The
derivative $\gamma'$ is continuous and positive, and by the fundamental theorem
of calculus (undergraduate calculus, per the Prerequisites) together with the
boundary conditions of Definition 2.1,
$$
\int_0^1 \gamma'(t)\,dt = \gamma(1) - \gamma(0) = 1 - 0 = 1 .
$$
A nonnegative function integrating to $1$ is a probability density on $[0,1]$;
and for every $x \in [0,1]$, $\int_0^x \gamma' = \gamma(x) - \gamma(0) =
\gamma(x)$, which exhibits $\gamma$ as the cumulative distribution function of
that density. $\blacksquare$

> **Reading (a hint of the geometry to come).** Proposition 2.3 is small but
> prophetic. Because $\int_0^1 \gamma' = 1$, the function $\sqrt{\gamma'}$ satisfies
> $\int_0^1 (\sqrt{\gamma'})^2 = 1$ — it is a **unit vector in $L^2$**, a point on
> the unit sphere. The warping group is thereby identified with (half of) the unit
> sphere of $L^2$, a *curved* but completely understood space. This is the seed of
> the Fisher–Rao metric and the square-root velocity transform (Chapters 15–16):
> the right coordinates for warpings are square roots of derivatives, living on a
> sphere. Hold this thought; it is the whole trick of Part III in embryo.

### Example 2.4 (a one-parameter family of warpings in action)
For $a > 0$ let $\gamma_a(t) = t^a$. Each $\gamma_a$ lies in $\Gamma$: it is
continuous, strictly increasing, and preserves $0, 1$ (Exercise 10 checks the
details; for $a \ne 1$ these warpings sit at the edge of the *smooth* class,
since $\gamma_a'$ vanishes or blows up at $t = 0$). Watch the family act on the
bump $f(t) = \sin(\pi t)$, which peaks at $t = \tfrac12$: the warped curve
$(f\circ\gamma_a)(t) = \sin(\pi t^a)$ peaks where $t^a = \tfrac12$, i.e. at
$t = 2^{-1/a}$ — at $t = \tfrac12$ for $a=1$, at $t \approx 0.71$ for $a = 2$ (a
late spurt), at $t = \tfrac14$ for $a = \tfrac12$ (an early one). Every warped
curve traverses exactly the same values — the *amplitude* is untouched — while
the *timing* of the peak moves freely: pure phase variation, generated by
composition. In the density picture of Proposition 2.3, $\gamma_a' = a\,t^{a-1}$
piles its mass near $t=1$ for large $a$ (the clock crawls, then sprints), which
is the germ of the pinching degeneracy of §4 (Exercise 10). $\square$

> **Exercise 1.** Prove $\Gamma$ is closed under composition and inverses in full
> detail, including that $\gamma^{-1}$ is strictly increasing and boundary-preserving.
>
> **Exercise 2.** Verify the right-action identities $(f\circ\gamma_1)\circ\gamma_2 =
> f\circ(\gamma_1\circ\gamma_2)$ and $f\circ\gamma_{\mathrm{id}} = f$, and explain why
> it is a *right* (not left) action.
>
> **Exercise 3.** Show $\int_0^1\gamma'(t)\,dt = 1$ for $\gamma\in\Gamma$, and
> deduce $\|\sqrt{\gamma'}\|_{L^2} = 1$: every warping's square-root derivative lies
> on the unit sphere of $L^2$.

---

## 3. The registration problem, stated

### Problem 3.1 (registration / alignment)
Given observed functions $f_1, \dots, f_n$, find warpings $\gamma_1, \dots,
\gamma_n \in \Gamma$ and a template $\mu$ such that the **aligned** functions
$f_i \circ \gamma_i$ are as close to $\mu$ (and to each other) as possible — thereby
splitting each $f_i$ into its **amplitude** part (the aligned $f_i \circ \gamma_i$)
and its **phase** part (the warping $\gamma_i$).

To make "as close as possible" precise we need a discrepancy $D(f, g)$, and we align
by solving
$$
\gamma^\star = \arg\min_{\gamma \in \Gamma} D\big(f\circ\gamma,\ \mu\big) .
$$
The entire question is **which $D$**. The instinctive choice — and the one every
naive implementation reaches for — is the $L^2$ distance, $D(f,g) = \|f - g\|_{L^2}$.
The rest of this chapter shows, by three explicit failures, that this choice is not
merely suboptimal but degenerate.

---

## 4. Why the $L^2$ metric is the wrong ruler

### Failure 1: the $L^2$ distance is not warping-invariant

A distance fit to measure *shape* should not change when we re-time both curves the
same way: warping the clock identically for $f$ and $g$ rewrites their parameterization
but not their relationship. We would want
$$
d(f\circ\gamma,\ g\circ\gamma) = d(f, g) \qquad\text{for all }\gamma\in\Gamma \quad(\textbf{warping-invariance}).
$$
The $L^2$ distance fails this.

### Proposition 4.1 ($L^2$ is not $\Gamma$-invariant)
In general $\|f\circ\gamma - g\circ\gamma\|_{L^2} \ne \|f - g\|_{L^2}$. Precisely,
for continuous $f, g$ and smooth $\gamma \in \Gamma$ (Definition 2.1), the change
of variables $s = \gamma(t)$ gives
$$
\|f\circ\gamma - g\circ\gamma\|_{L^2}^2 = \int_0^1 \big(f(\gamma(t)) - g(\gamma(t))\big)^2\,dt
= \int_0^1 \big(f(s) - g(s)\big)^2\,\frac{1}{\gamma'(\gamma^{-1}(s))}\,ds,
$$
which equals $\|f-g\|_{L^2}^2$ for all $f,g$ **iff** $\gamma = \gamma_{\mathrm{id}}$.

*Proof.* The substitution $s = \gamma(t)$, $ds = \gamma'(t)\,dt$ (undergraduate
calculus, applicable since the integrand is continuous and $\gamma$ smooth and
monotone), gives the weight
$w = 1/\gamma'(\gamma^{-1}(\cdot))$, which is continuous and positive. If
$\gamma = \gamma_{\mathrm{id}}$ then $w
\equiv 1$ and the two sides agree. Conversely, if $\gamma \ne \gamma_{\mathrm{id}}$
then $\gamma' \not\equiv 1$, so the continuous weight $w$ differs from $1$ — say
$w < 1$ (or $> 1$) — on some open interval $I$. Take $f - g$ continuous,
supported in $I$, and not identically $0$; then $(f-g)^2(w - 1)$ is continuous,
of one sign, and not identically $0$, so its integral is nonzero (the
Example 1.9 argument of Ch. 1), i.e. the weighted and unweighted
integrals differ. So equality for **all** $f, g$ forces $w \equiv 1$, i.e.
$\gamma = \gamma_{\mathrm{id}}$. $\blacksquare$

### Example 4.2 (a concrete discrepancy)
Take $f(s) - g(s) = s$ and $\gamma(t) = t^2$ (so $f\circ\gamma - g\circ\gamma =
t^2$). Then $\|f - g\|^2 = \int_0^1 s^2\,ds = \tfrac13$, but $\|f\circ\gamma -
g\circ\gamma\|^2 = \int_0^1 t^4\,dt = \tfrac15 \ne \tfrac13$. The same pair of
curves, identically re-timed, has a *different* $L^2$ distance. $\square$

> **Reading.** Non-invariance means $L^2$ does not see the geometry "modulo timing"
> at all — it conflates a change of parameterization with a change of shape. The
> warping group acts on $(L^2, \|\cdot\|)$ **not** by isometries, so there is no
> hope of pushing the metric down to the space of shapes (orbits). This is the
> structural defect; the next failure shows its violent consequence.

### Failure 2: pinching — any curve can be warped into nothing

If non-invariance were the only problem, one might still hope that minimizing $\|f
\circ\gamma - \mu\|$ over $\gamma$ gives a sensible alignment. It does not: the
minimization is **degenerate**, because warping can drive the $L^2$ norm to zero.

### Theorem 4.3 (the pinching catastrophe)
Let $f \in C[0,1]$ with $f(0) = 0$. Then
$$
\inf_{\gamma \in \Gamma} \|f\circ\gamma\|_{L^2} = 0 .
$$
That is, $f$ can be warped to be arbitrarily close to the zero function. (More
generally, for any $f$ one can drive $\|f\circ\gamma - \mu\|$ near its
infimum by such degeneracy, destroying amplitude information.)

*Proof.* We need to show that for every $\varepsilon > 0$ there is $\gamma \in
\Gamma$ with $\|f\circ\gamma\|_{L^2} < \varepsilon$. Suppose $\delta \in (0,1)$,
and take $\gamma_\delta \in \Gamma$ mapping $[0, 1-\delta]$ onto $[0,\delta]$ and
$[1-\delta, 1]$ onto $[\delta, 1]$ — piecewise linear suffices, since
Definition 2.1 asks only for a continuous strictly increasing bijection
preserving the endpoints (Exercise 5 writes such a $\gamma_\delta$ out). Then
$$
\|f\circ\gamma_\delta\|_{L^2}^2 = \int_0^{1-\delta} f(\gamma_\delta(t))^2\,dt +
\int_{1-\delta}^1 f(\gamma_\delta(t))^2\,dt .
$$
On the first interval $\gamma_\delta(t) \in [0,\delta]$, so $f(\gamma_\delta(t))^2
\le m_\delta^2$ where $m_\delta = \sup_{[0,\delta]}|f| \to 0$ as $\delta\to0$ (since
$f$ is continuous and $f(0)=0$); the first integral is $\le m_\delta^2 \to 0$. On the
second interval $f(\gamma_\delta(t))^2 \le \|f\|_\infty^2$ over a set of length
$\delta$, contributing $\le \delta\|f\|_\infty^2 \to 0$. Hence $\|f\circ\gamma_\delta
\|_{L^2} \to 0$ as $\delta \to 0$, and choosing $\delta$ small enough gives
$\|f\circ\gamma_\delta\|_{L^2} < \varepsilon$. Thus
$\inf_{\gamma\in\Gamma}\|f\circ\gamma\|_{L^2} = 0$. $\blacksquare$

> **Reading (the catastrophe).** The warping $\gamma_\delta$ "parks the clock" near
> $t=0$ — where $f$ vanishes — for almost all of $[0,1]$, then sprints through the
> rest in a sliver of time. Under $L^2$, the curve $f$ is thereby *erased*. The
> immediate corollary is fatal: minimizing $\|f\circ\gamma - g\|$ over $\Gamma$ can
> make **any** $f$ look like (a piece of) **any** $g$, so "best $L^2$ alignment"
> declares unrelated curves identical. The amplitude information — the very thing
> registration is meant to preserve — is annihilated. This is not a numerical
> nuisance to be regularized away; it is the $L^2$ norm telling us, correctly, that
> it does not measure shape.

### Failure 3: asymmetry
There is a third, quieter defect: aligning $f$ to $g$ and aligning $g$ to $f$ give
different answers, $\min_\gamma\|f\circ\gamma - g\| \ne \min_\gamma\|g\circ\gamma -
f\|$ in general (Exercise 6). A genuine notion of distance between shapes must be
symmetric; the greedy $L^2$ alignment is not even that.

> **Exercise 4.** Carry out the change of variables in Proposition 4.1 and confirm
> the weight $1/\gamma'(\gamma^{-1}(s))$; verify Example 4.2 numerically.
>
> **Exercise 5.** Make the pinching construction explicit: write a formula for a
> piecewise-linear $\gamma_\delta$ as in Theorem 4.3 and bound $\|f\circ\gamma_\delta
> \|_{L^2}$ for $f(t) = t$, showing it $\to 0$.
>
> **Exercise 6 (\*necessary).** Exhibit $f, g$ for which $\min_\gamma\|f\circ\gamma - g\|_{L^2} \ne
> \min_\gamma\|g\circ\gamma - f\|_{L^2}$, confirming the asymmetry of greedy $L^2$
> alignment.

---

## 5. Phase variation also breaks the mean and PCA

The failures above concern *distance*; the next concerns the most basic *statistic*,
confirming that ignoring phase corrupts inference, not just geometry.

### Proposition 5.1 (the cross-sectional mean blurs under phase variation)
Suppose $f_i(t) = g(t - \tau_i)$ (shifts of a template $g$, on the circle), with
$\tau_i$ i.i.d. from a density $p$. Then the cross-sectional mean converges,
$$
\bar f_n(t) = \frac1n\sum_{i=1}^n g(t - \tau_i) \xrightarrow[n\to\infty]{} \mathbb{E}\,g(t-\tau) = (g * p)(t),
$$
the **convolution** of the template with the shift density. Convolution **lowers and
widens** every peak: $\max_t (g*p)(t) \le \max_t g(t)$, and the inequality is
**strict** whenever $g$ attains its maximum at a single point and $p$ is not a
point mass. (For a $g$ with a flat plateau at its maximum, a $p$ concentrated
within the plateau's width can preserve the peak — the strict-maximum hypothesis is
what rules this out.)

*Proof.* The convergence is the ordinary law of large numbers on $\mathbb{R}$
(undergraduate probability, as in Ch. 9's prerequisites), applied at each fixed
$t$ to the i.i.d. bounded variables $g(t - \tau_i)$. Convolution is an
average of shifted copies, $(g*p)(t) = \int g(t-\tau)p(\tau)\,d\tau$, a weighted
mean of values of $g$, hence bounded by $\max g$. Now suppose $g$ attains its
maximum only at $t^\star$, and suppose $t \in \mathbb{R}$. Then
$$
\max g - (g*p)(t) = \int \big(\max g - g(t-\tau)\big)\,p(\tau)\,d\tau \ge 0 ,
$$
and if this integral were $0$, then $(\max g - g(t-\tau))\,p(\tau) = 0$ for
a.e. $\tau$ (Facts 3.3 of Ch. 5). The first factor vanishes only at the single
point $\tau = t - t^\star$, so $p = 0$ a.e. — contradicting $\int p = 1$. Hence
$(g*p)(t) < \max g$ for every $t$: the peak is strictly lowered. $\blacksquare$

> **Reading (the two-bump artifact, quantified).** This is the Prologue's blurred
> mean made rigorous: the average of time-shifted curves is the template *smeared*
> by the timing distribution, so a single sharp spurt at varying times becomes a low,
> wide bump — or, for a bimodal shift distribution, the **two half-height bumps** of
> the Prologue, a feature *no individual curve has*. The cross-sectional mean is not
> estimating the shape $g$; it is estimating $g*p$, a different and misleading object.
> Together with the fPCA spectrum inflation of Chapter 10 §7, this shows phase
> variation corrupts **both** the first moment (mean) and the second (covariance/PCA).
> **Registration is a prerequisite for valid functional statistics, not a cosmetic
> preprocessing step.**

> **Exercise 7.** For $g$ a unit-height triangular bump and $\tau$ uniform on
> $[-a,a]$, compute $g * p$ and show its peak height is strictly less than $1$ and
> decreasing in $a$ — the mean flattens as phase variation grows.

---

## 6. What we need: a warping-invariant geometry

The failures are not accidents of a bad implementation; they are the $L^2$ norm
correctly reporting that it measures *vertical* discrepancy at fixed times, which is
not shape. To register curves we need a different ruler. The requirements, read off
from the failures, are precise.

### The wish list
We seek a distance $d$ on functions such that:

1. **Warping-invariance:** $d(f\circ\gamma,\ g\circ\gamma) = d(f, g)$ for all
   $\gamma \in \Gamma$ — the warping group acts by **isometries**. (This is exactly
   what $L^2$ lacks, Proposition 4.1.)
2. **No pinching:** invariance *forces* this — if $d(f\circ\gamma, 0) = d(f, 0)$ for
   all $\gamma$, then warping cannot shrink $f$ toward $0$, so the catastrophe of
   Theorem 4.3 is impossible (Exercise 8).
3. **A genuine metric on shapes:** with an invariant $d$, the **orbit** $[f] = \{f
   \circ\gamma : \gamma\in\Gamma\}$ (all re-timings of $f$ — the *shape* of $f$) is
   the natural object, and the quotient
   $$
   d_{\mathrm{amp}}([f],[g]) = \inf_{\gamma\in\Gamma} d\big(f,\ g\circ\gamma\big)
   $$
   becomes a genuine (symmetric, triangle-obeying) metric on shapes — the
   **amplitude distance** (Exercise 9).
4. **A metric on phase too:** the warpings $\gamma$ themselves should carry a metric,
   so that "how much re-timing" is quantified — the **phase distance**.

> **Reading (the answer, previewed).** Such a $d$ exists and is, up to scaling,
> **unique**: the **Fisher–Rao metric** (Chapter 15), which arises from information
> geometry and is invariant to warping precisely because warping acts on it by
> isometries. By itself it is a *curved* (Riemannian) metric, awkward to compute.
> The decisive device is the **square-root velocity transform** (Chapter 16), $f
> \mapsto q = \operatorname{sgn}(f')\sqrt{|f'|}$, under which the Fisher–Rao metric
> becomes the **ordinary $L^2$ metric** — and warping acts on the $q$'s by an
> *isometry* (a rotation by $\sqrt{\gamma'}$, recall Proposition 2.3!). Then all the
> Hilbert-space machinery of Part I returns, now applied to objects whose distances
> are warping-invariant: orbits become points in a quotient with a true metric,
> amplitude and phase separate cleanly (Chapter 17), and statistics — means
> (Chapter 18), PCA — can be done on shapes. The wish list is met in full.

> **Exercise 8 (\*necessary).** Prove that warping-invariance precludes pinching: if $d(f\circ
> \gamma, 0) = d(f,0)$ for all $\gamma$, then $\inf_\gamma d(f\circ\gamma, 0) =
> d(f,0) > 0$ for $f \ne 0$.
>
> **Exercise 9 (\*necessary).** Show that if $d$ is a warping-invariant metric and the action is
> by isometries, then $d_{\mathrm{amp}}([f],[g]) = \inf_\gamma d(f, g\circ\gamma)$ is
> symmetric and satisfies the triangle inequality on orbits (a genuine metric,
> assuming orbits are closed). Where does invariance enter each property?
>
> **Exercise 10.** Show the family $\gamma_a(t) = t^a$, $a > 0$, lies in $\Gamma$, and
> that as $a \to \infty$ (or $a \to 0$) it becomes pinching-like, concentrating the
> clock near an endpoint — a one-parameter window into the degeneracy of $\Gamma$.

---

## 7. What we built, and the bridge to Part III

This chapter diagnosed, precisely, why Part II's geometry cannot register curves:

- **phase vs amplitude** variation, and the registration goal of separating them
  via warpings $f_i = g_i\circ\gamma_i$ (§1);
- the **warping group** $\Gamma$ and its right action on functions, with the
  prophetic fact that $\sqrt{\gamma'}$ is a unit vector (§2);
- the **registration problem** as minimizing a discrepancy over $\Gamma$ (§3);
- the **three failures of $L^2$**: non-invariance (Prop. 4.1), the **pinching
  catastrophe** that erases any curve (Theorem 4.3), and asymmetry (§4);
- the corruption of the **mean** (and, with Chapter 10, PCA) by phase variation,
  showing registration is necessary for valid statistics (§5);
- the **wish list**: a warping-invariant metric, which kills pinching, yields a true
  amplitude metric on orbits, and a phase metric on warpings (§6).

**Part II is complete.** We have a full $L^2$-based theory *and* a sharp account of
its one structural limitation.

**Part III answers the wish list.** Chapter 13 develops the geometry of $\Gamma$ as
a group acting on function space — orbits, sections, the quotient — making "shape"
and "registration" rigorous. Chapter 14 deepens the $L^2$ autopsy. Chapter 15
constructs the **Fisher–Rao metric**, the essentially unique warping-invariant
Riemannian metric, and explains its information-geometry origin. Chapter 16
introduces the **square-root velocity transform**, which flattens Fisher–Rao into
$L^2$ and turns warping into a genuine isometry — the computational miracle. Chapter
17 then separates **amplitude and phase**, defining the elastic distance and aligning
by dynamic programming; Chapter 18 does **statistics** (template means, elastic PCA)
in the new geometry; and Chapter 19 extends everything to **curves and shapes** in
$\mathbb{R}^n$. The unit vector $\sqrt{\gamma'}$ glimpsed in §2 will be the hinge of
it all.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** Let $\gamma_1,\gamma_2 \in \Gamma$. *Composition:* $\gamma_1\circ
\gamma_2$ is continuous; strictly increasing because $t < t' \Rightarrow \gamma_2(t)
< \gamma_2(t') \Rightarrow \gamma_1(\gamma_2(t)) < \gamma_1(\gamma_2(t'))$; and fixes
endpoints, $\gamma_1(\gamma_2(0)) = \gamma_1(0) = 0$, similarly $1$. *Inverse:* a
continuous strictly increasing bijection $[0,1]\to[0,1]$ has a continuous inverse
(continuity of inverse of a monotone bijection on a compact interval), strictly
increasing (order-preserving), with $\gamma^{-1}(0)=0$, $\gamma^{-1}(1)=1$. So
$\gamma^{-1}\in\Gamma$. $\blacksquare$

**Exercise 2.** $((f\circ\gamma_1)\circ\gamma_2)(t) = (f\circ\gamma_1)(\gamma_2(t)) =
f(\gamma_1(\gamma_2(t))) = (f\circ(\gamma_1\circ\gamma_2))(t)$, and $f\circ\gamma_
{\mathrm{id}} = f$. It is a *right* action: acting first by $\gamma_1$ and then
by $\gamma_2$ equals acting once by $\gamma_1\circ\gamma_2$, in which the
first-applied element stands on the left of the product — the defining pattern
of a right action. (A left action would compose the other way, to $\gamma_2\circ
\gamma_1$.) $\blacksquare$

**Exercise 3.** $\int_0^1\gamma'(t)\,dt = \gamma(1)-\gamma(0) = 1$ by the
fundamental theorem of calculus and the boundary conditions. Hence $\|\sqrt{\gamma'}
\|_{L^2}^2 = \int_0^1 (\sqrt{\gamma'})^2 = \int_0^1\gamma' = 1$, so $\sqrt{\gamma'}$
is a unit vector — a point on the unit sphere of $L^2$, the geometric home of
warpings in Part III. $\blacksquare$

**Exercise 4.** With $s=\gamma(t)$, $ds = \gamma'(t)\,dt$ so $dt = ds/\gamma'(t) =
ds/\gamma'(\gamma^{-1}(s))$; substituting into $\int_0^1(f(\gamma(t))-g(\gamma(t)))^2
dt$ gives $\int_0^1 (f(s)-g(s))^2/\gamma'(\gamma^{-1}(s))\,ds$. For Example 4.2,
$f-g = \mathrm{id}$, $\gamma = (\cdot)^2$: directly $\int_0^1(t^2)^2dt = 1/5$ versus
$\|f-g\|^2 = \int_0^1 s^2 ds = 1/3$. $\blacksquare$

**Exercise 5.** Take $\gamma_\delta(t) = \frac{\delta}{1-\delta}t$ on $[0,1-\delta]$
and $\gamma_\delta(t) = \delta + \frac{1-\delta}{\delta}(t-(1-\delta))$ on $[1-\delta,
1]$ (piecewise linear, increasing, preserving $0,1$). For $f(t)=t$: $\int_0^{1-\delta}
\gamma_\delta(t)^2 dt = \int_0^{1-\delta}(\tfrac{\delta}{1-\delta}t)^2 dt = \tfrac
{\delta^2}{(1-\delta)^2}\cdot\tfrac{(1-\delta)^3}{3} = \tfrac{\delta^2(1-\delta)}3 \to
0$, and $\int_{1-\delta}^1 \gamma_\delta^2 \le \int_{1-\delta}^1 1\,dt = \delta \to
0$. So $\|f\circ\gamma_\delta\|^2 \to 0$. $\blacksquare$

**Exercise 6.** Take $f(t) = t$ and the constant $g \equiv 1$. Constants are fixed
by warping ($g\circ\gamma = g$ for every $\gamma$), so
$$
\inf_\gamma \|g\circ\gamma - f\|_{L^2} = \|1 - t\|_{L^2} = \tfrac{1}{\sqrt3} > 0 .
$$
In the other direction the infimum is $0$, by a pinching warp that parks the clock
where $f \approx 1$: let $\gamma_\delta$ map $[0,\delta]$ onto $[0, 1-\delta]$
linearly and $[\delta,1]$ onto $[1-\delta,1]$. For $t \ge \delta$,
$f(\gamma_\delta(t)) = \gamma_\delta(t) \ge 1-\delta$, so $|f\circ\gamma_\delta - 1|
\le \delta$ there, while on $[0,\delta]$ it is $\le 1$; hence
$\|f\circ\gamma_\delta - g\|_{L^2}^2 \le \delta + \delta^2 \to 0$. So
$\inf_\gamma\|f\circ\gamma - g\| = 0 \ne \tfrac{1}{\sqrt3} = \inf_\gamma\|g\circ
\gamma - f\|$: greedy $L^2$ alignment is not even symmetric — and the mechanism is
exactly the pinching of Theorem 4.3. $\blacksquare$

**Exercise 7.** For a unit triangle $g$ peaked at $0$ and $\tau\sim\mathrm{Unif}
[-a,a]$ ($p = \tfrac1{2a}\mathbf 1_{[-a,a]}$), $(g*p)(t) = \tfrac1{2a}\int_{-a}^a
g(t-\tau)\,d\tau = \tfrac1{2a}\int_{t-a}^{t+a} g(u)\,du$, the **moving average** of
$g$ over a window of width $2a$. Its peak (at $t=0$) is $\tfrac1{2a}\int_{-a}^a g =
\tfrac{1}{2a}\cdot(\text{area of } g\text{ near }0) < g(0) = 1$ for $a>0$, and
decreases as $a$ grows (wider averaging window). So the mean flattens with more phase
spread. $\blacksquare$

**Exercise 8.** If $d(f\circ\gamma, 0) = d(f, 0)$ for every $\gamma\in\Gamma$, then
the set $\{d(f\circ\gamma, 0) : \gamma\in\Gamma\}$ is the single value $\{d(f,0)\}$,
so $\inf_\gamma d(f\circ\gamma, 0) = d(f,0)$. For $f\ne0$, $d(f,0)>0$ (a metric), so
the infimum is bounded away from $0$: no warping shrinks $f$ to nothing, and the
pinching of Theorem 4.3 cannot occur. $\blacksquare$

**Exercise 9.** *Symmetry:* using the group structure and invariance, $d_{\mathrm
{amp}}([f],[g]) = \inf_\gamma d(f, g\circ\gamma) = \inf_\gamma d(f\circ\gamma^{-1}, g)$
(invariance, warping both by $\gamma^{-1}$) $= \inf_{\eta} d(g, f\circ\eta) =
d_{\mathrm{amp}}([g],[f])$ (relabel $\eta=\gamma^{-1}$, symmetry of $d$). *Triangle:*
for orbits $[f],[g],[h]$, choose $\gamma_1$ with $d(f, g\circ\gamma_1)$ near
$d_{\mathrm{amp}}([f],[g])$ and $\gamma_2$ with $d(g, h\circ\gamma_2)$ near
$d_{\mathrm{amp}}([g],[h])$. Invariance (warp both arguments by $\gamma_1$) gives
$d(g\circ\gamma_1,\ h\circ\gamma_2\circ\gamma_1) = d(g, h\circ\gamma_2)$, so the
triangle inequality for $d$ yields
$$
d\big(f,\ h\circ(\gamma_2\circ\gamma_1)\big) \le d(f, g\circ\gamma_1) +
d(g\circ\gamma_1,\ h\circ\gamma_2\circ\gamma_1);
$$
since $h\circ(\gamma_2\circ\gamma_1) \in [h]$, taking infima gives
$d_{\mathrm{amp}}([f],[h]) \le d_{\mathrm{amp}}([f],[g]) + d_{\mathrm{amp}}([g],[h])$.
Invariance enters in moving warpings across both arguments without changing $d$.
$\blacksquare$

**Exercise 10.** $\gamma_a(t) = t^a$ has $\gamma_a(0)=0$, $\gamma_a(1)=1$, and
$\gamma_a'(t) = a t^{a-1} > 0$ on $(0,1]$ — strictly increasing, so $\gamma_a\in
\Gamma$ for every $a>0$. As $a\to\infty$, $\gamma_a(t)\to0$ for $t<1$ and $=1$ at
$t=1$: the clock "parks" near $0$ until the very end, then jumps — the pinching
profile near $t=1$. As $a\to0^+$, $\gamma_a(t)\to1$ for $t>0$: parks near $1$. These
extremes concentrate $\gamma_a'$ (the density of Prop. 2.3) at an endpoint,
illustrating how $\Gamma$ approaches degenerate, norm-collapsing maps. $\blacksquare$

---

← [Chapter 11: Estimation — smoothing & splines](11_estimation_smoothing.md) · [README](README.md) · → [Chapter 13: Warping & group actions](13_warping_group_actions.md) *(Part III begins)*


\newpage

# Chapter 13 — Warping and Group Actions

*Part III rebuilds the geometry so that statistics on the **shapes** of curves
becomes possible. The first task is to make "shape" rigorous, and the right
language is that of **group actions**: the warping group $\Gamma$ acts on functions
by re-timing, and the **orbit** of a function — the set of all its re-timings — *is*
its shape. Shapes are points of the **quotient** $\mathcal F/\Gamma$. This chapter
develops that scaffolding, pinpoints the exact obstruction the pinching of Chapter
12 represents (orbits are not closed in $L^2$), and establishes the result that
makes everything downstream work: the **half-density map** $\gamma \mapsto
\sqrt{\gamma'}$ identifies $\Gamma$ with the positive unit sphere of $L^2$, on which
**warping acts by isometries**. That is the precise sense in which an invariant
geometry is within reach — the engine of the Fisher–Rao metric (Chapter 15) and the
SRVF (Chapter 16).*

**Prerequisites.** [Chapter 12](12_registration_problem.md) (the warping group
$\Gamma$, the action $f\circ\gamma$, the wish list, $\int\gamma' = 1$),
[Chapter 1](01_metric_spaces.md) (metrics, closed sets, completeness),
[Chapter 3](03_hilbert_spaces.md) (the unit sphere of $L^2$). Undergraduate
group theory (groups, actions, equivalence relations).

> **The spine of the chapter.** **Orbits partition** function space into shapes
> (Proposition 1.3); the quotient $\mathcal F/\Gamma$ is the **shape space**. The
> amplitude "distance" $d_{\mathrm{amp}}([f],[g]) = \inf_\gamma d(f, g\circ\gamma)$
> is a metric **iff** $d$ is invariant *and* orbits are closed — and under $L^2$
> they are **not** (Proposition 3.3: pinching = non-closed orbits). The repair is
> the **half-density map** (Theorem 5.1): $\Gamma \cong$ positive unit sphere via
> $\sqrt{\gamma'}$, and warping acts there by **isometries** (Theorem 5.3) — the
> structural promise Part III delivers.

---

## 0. Orientation

Chapter 12 ended with a wish list: a warping-invariant metric, under which shapes
(orbits) acquire a genuine distance. Before constructing such a metric (Chapter 15),
we must set up the objects it will measure. Two abstractions do the work:

1. **The orbit** $[f] = \{f\circ\gamma : \gamma\in\Gamma\}$ — all re-timings of $f$,
   i.e. its shape. Registration is the search for the best representative of one
   orbit relative to another.
2. **The quotient** $\mathcal F/\Gamma$ — the set of orbits, the **shape space** on
   which the amplitude metric lives.

The group structure of $\Gamma$ (Chapter 12) is exactly what makes orbits an
*equivalence* and the quotient well defined. But the $L^2$ geometry makes the
quotient ill-behaved (orbits are not closed — the geometric face of pinching), so we
also identify the coordinate change — $\gamma \mapsto \sqrt{\gamma'}$ — that will repair
it. This chapter is the bridge from "we want an invariant metric" to "here is the
space on which one exists."

Throughout, $\mathcal F$ is a space of functions on $[0,1]$ on which $\Gamma$ acts by
$f\cdot\gamma = f\circ\gamma$ (for definiteness, the absolutely continuous
functions — $f' \in L^1$ and $f(t) = f(0) + \int_0^t f'$, Ch. 5 Facts 4.7 — which
Chapter 16 identifies as exactly the natural domain of the SRVF).

---

## 1. Group actions and orbits

### Definition 1.1 (right group action)
A group $G$ **acts on the right** of a set $X$ if there is a map $X\times G \to X$,
$(x,g)\mapsto x\cdot g$, with $x\cdot e = x$ (identity $e$) and $(x\cdot g)\cdot h =
x\cdot(gh)$ for all $g,h\in G$.

For us $G = \Gamma$, $X = \mathcal F$, and $f\cdot\gamma = f\circ\gamma$; this is a
right action (Proposition 2.2 of Chapter 12).

### Definition 1.2 (orbit, stabilizer, quotient)
The **orbit** of $x$ is $[x] = \{x\cdot g : g\in G\}$. The **stabilizer** of $x$ is
$G_x = \{g\in G : x\cdot g = x\}$, a subgroup. The set of orbits is the **quotient**
$X/G$, with **canonical projection** $\pi : X \to X/G$, $\pi(x) = [x]$.

### Proposition 1.3 (orbits partition; "same shape" is an equivalence)
The relation $x \sim y \iff y = x\cdot g$ for some $g\in G$ is an equivalence
relation, whose classes are the orbits. Hence the orbits **partition** $X$, and
$X/G$ is the set of classes.

*Proof.* *Reflexive:* $x = x\cdot e$. *Symmetric:* if $y = x\cdot g$ then $x = y\cdot
g^{-1}$ (using the inverse, available because $G$ is a group). *Transitive:* if $y =
x\cdot g$ and $z = y\cdot h$ then $z = x\cdot(gh)$. Equivalence classes of $\sim$ are
exactly the orbits, and equivalence classes always partition. $\blacksquare$

> **Reading (why a *group*).** Proposition 1.3 uses all three group axioms:
> identity (reflexivity), inverses (symmetry), closure under products
> (transitivity). This is precisely why "shape" — sameness up to re-timing — is a
> clean equivalence: $\Gamma$ is a group, so its orbits genuinely partition. If
> $\Gamma$ were merely a semigroup (no inverses), "same shape" would not be
> symmetric, and there would be no shape space. The group structure of warpings is
> not a technicality; it is what makes the entire elastic framework coherent.

---

## 2. Orbits as shapes: examples and stabilizers

### Definition 2.1 (the shape of a function)
The **shape** of $f \in \mathcal F$ is its orbit $[f] = \{f\circ\gamma :
\gamma\in\Gamma\}$ — all functions obtained from $f$ by re-timing. Two functions
have the **same shape** iff $f = g\circ\gamma$ for some $\gamma\in\Gamma$.

### Example 2.2 (the orbit of the identity is $\Gamma$)
Take the identity ramp $\iota(t) = t$. Its orbit is
$$
[\iota] = \{\iota\circ\gamma : \gamma\in\Gamma\} = \{\gamma : \gamma\in\Gamma\} = \Gamma .
$$
So the warping group, viewed inside $\mathcal F$, *is* the orbit of the identity
function. Every warping is "the identity, re-timed." This identification — $\Gamma$
as a subset of function space — is the seed of the phase analysis: warpings are
themselves functions, and statistics on phase will be statistics on this orbit
(Chapter 17). $\square$

### Example 2.3 (a constant has a one-point orbit)
If $f \equiv c$ is constant, then $f\circ\gamma = c$ for every $\gamma$, so $[f] =
\{c\}$ is a single point: a constant has no phase. At the opposite extreme, a
strictly monotone or generically-featured curve has a "large" orbit, one copy of
$\Gamma$. $\square$

### Proposition 2.4 (stabilizers and injectivity)
If $f$ is injective (e.g. strictly monotone), its stabilizer is trivial, $\Gamma_f =
\{\gamma_{\mathrm{id}}\}$, and the orbit map $\gamma \mapsto f\circ\gamma$ is a
bijection $\Gamma \to [f]$. If $f$ is constant on a subinterval, $\Gamma_f$ is
nontrivial (warpings supported on that interval leave $f$ unchanged).

*Proof.* If $f$ is injective and $f\circ\gamma = f$, then $f(\gamma(t)) = f(t)$ for
all $t$ forces $\gamma(t) = t$, so $\gamma = \gamma_{\mathrm{id}}$; thus $\Gamma_f$ is
trivial and $\gamma\mapsto f\circ\gamma$ is injective (and onto $[f]$ by definition).
If $f$ is constant on $[a,b]$, any $\gamma$ that maps $[a,b]$ onto itself and is the
identity outside leaves $f\circ\gamma = f$, giving a nontrivial stabilizer.
$\blacksquare$

> **Reading.** The stabilizer measures the "internal symmetry" of a curve under
> re-timing: trivial for generic curves (no re-timing leaves them unchanged), large
> where the curve is flat (re-timing within a flat does nothing). For generic
> functional data, stabilizers are trivial, so the orbit is a faithful copy of
> $\Gamma$ and the phase $\gamma$ aligning two curves is *unique* — which is what we
> want for a well-defined phase/amplitude split (Chapter 17). Flat regions, where
> phase is genuinely ambiguous, are the degenerate case to watch.

> **Exercise 1.** Prove the relation $f \sim g \iff g = f\circ\gamma$ is an
> equivalence relation, naming where each group axiom is used.
>
> **Exercise 2.** Verify $[\iota] = \Gamma$ for the identity ramp and $[c] = \{c\}$
> for a constant, and describe the orbit of a single bump function.
>
> **Exercise 3.** Show an injective $f$ has trivial stabilizer, and exhibit an $f$
> (with a flat) whose stabilizer is infinite.

---

## 3. The quotient as shape space, and the obstruction

The amplitude distance of Chapter 12's wish list lives on the quotient.

### Definition 3.1 (amplitude distance on the quotient)
Given a distance $d$ on $\mathcal F$, define on the quotient $\mathcal F/\Gamma$
$$
d_{\mathrm{amp}}([f], [g]) = \inf_{\gamma\in\Gamma} d\big(f,\ g\circ\gamma\big) .
$$

For this to be a genuine metric — in particular for $d_{\mathrm{amp}}([f],[g]) = 0
\Rightarrow [f] = [g]$ — two conditions are needed.

### Proposition 3.2 ($d_{\mathrm{amp}}$ is a metric when $d$ is invariant and orbits are closed)
Suppose $d$ is **$\Gamma$-invariant** ($d(f\circ\gamma, g\circ\gamma) = d(f,g)$) and
each orbit $[g]$ is **closed** in $(\mathcal F, d)$. Then $d_{\mathrm{amp}}$ is a
metric on $\mathcal F/\Gamma$.

*Proof.* *Well defined on orbits:* replacing $f$ by $f\circ\eta$ leaves the
infimum unchanged, since $d(f\circ\eta, g\circ\gamma) = d(f, g\circ\gamma\circ
\eta^{-1})$ by invariance and $\gamma\circ\eta^{-1}$ ranges over all of $\Gamma$;
likewise for $g$ (directly from the definition). *Symmetry* and *triangle
inequality* follow from invariance (Exercise 9 of
Chapter 12). *Definiteness:* if $d_{\mathrm{amp}}([f],[g]) = 0$, there are
$\gamma_n$ with $d(f, g\circ\gamma_n)\to0$, so $f$ is in the closure of the orbit
$[g]$; if $[g]$ is closed, $f\in[g]$, i.e. $[f]=[g]$. $\blacksquare$

> **Reading.** Two hypotheses, two failures of $L^2$. Invariance fails (Chapter 12,
> Proposition 4.1). And — the subtler one — **orbits are not closed** under $L^2$,
> which is the geometric content of pinching, as we now show.

### Proposition 3.3 (pinching $=$ non-closed orbits)
Under the $L^2$ distance, $\Gamma$-orbits are **not closed**: for $g\in C[0,1]$ with
$g(0) = 0$ and $g \not\equiv 0$, the zero function lies in the $L^2$-closure of the
orbit $[g]$ but not in $[g]$. Consequently $d_{\mathrm{amp}}$ built from $L^2$ is only
a **pseudometric** — distinct shapes can have amplitude "distance" $0$.

*Proof.* By the pinching theorem (Theorem 4.3 of Chapter 12), $\inf_{\gamma}\|g\circ
\gamma - 0\|_{L^2} = 0$, so $0 \in \overline{[g]}$. But $0 \notin [g]$: since $g$
is continuous and not identically $0$, it is nonzero on some interval $I$, and
then $g\circ\gamma$ is nonzero on the interval $\gamma^{-1}(I)$, which has
positive length — so $g\circ\gamma$ is a nonzero element of $L^2$ for every
$\gamma$. So $[g]$ is not closed, and
$d_{\mathrm{amp}}([0],[g]) = \inf_\gamma\|0 - g\circ\gamma\| = 0$ although $[0]\ne[g]$.
$\blacksquare$

> **Reading (the obstruction, geometrically).** Pinching is now a clean topological
> statement: the $L^2$-orbits of $\Gamma$ are not closed, so the quotient
> $L^2/\Gamma$ is not Hausdorff and $d_{\mathrm{amp}}$ collapses distinct shapes to
> distance $0$. **We need a geometry in which (i) warping acts by isometries
> (invariance) and (ii) orbits are closed.** Remarkably, a single change of
> coordinates achieves both — and §5 reveals it.

---

## 4. Sections, templates, and alignment as projection

To *do* statistics we pick representatives — one function per orbit.

### Definition 4.1 (section; alignment to a template)
A **section** of $\pi : \mathcal F \to \mathcal F/\Gamma$ is a choice of one
representative per orbit. In practice a section is induced by a **template** $\mu$:
align each $f$ to $\mu$ by
$$
\gamma_f^\star = \arg\min_{\gamma\in\Gamma} d(f\circ\gamma,\ \mu), \qquad \tilde f = f\circ\gamma_f^\star,
$$
taking the aligned $\tilde f$ as the representative (its **amplitude**) and $\gamma_f
^\star$ as the **phase**.

> **Reading (alignment is projection onto an orbit).** Registering $f$ to a template
> $\mu$ is finding the point of the orbit $[f]$ closest to $\mu$ — *projection onto
> the orbit*. This echoes Chapter 3's projection theorem, with one crucial
> difference: orbits are **not** linear subspaces (nor convex), so the clean
> existence/uniqueness of Chapter 3 does not transfer for free. Existence of the
> minimizer needs the orbit to be **closed** (and the geometry to supply
> compactness), which $L^2$ denies (Proposition 3.3) but the SRVF geometry restores
> (Chapter 16). The template $\mu$ is itself estimated — the **Karcher/Fréchet mean**
> of the orbits (Chapter 18) — closing the loop between alignment and averaging.

---

## 5. The half-density map: $\Gamma$ as the positive unit sphere

We now turn the prophetic fact $\int_0^1\gamma' = 1$ (Chapter 12, Proposition 2.3)
into the coordinate system that geometrizes $\Gamma$ and, in §5.2, makes warping act
by isometries.

### Theorem 5.1 (the half-density / square-root representation of warpings)
The map
$$
\Phi : \Gamma \to L^2[0,1], \qquad \Phi(\gamma) = \sqrt{\gamma'} =: \psi,
$$
is a bijection from $\Gamma$ onto the **positive part of the unit sphere**
$$
\mathcal S_+ = \big\{\psi \in L^2[0,1] : \psi > 0 \text{ a.e.},\ \|\psi\|_{L^2} = 1\big\},
$$
with inverse $\psi \mapsto \gamma$, $\gamma(t) = \int_0^t \psi(s)^2\,ds$. The
identity warping corresponds to the constant $\psi \equiv 1$.

(Regularity convention: here and for the rest of Part III, $\Gamma$ denotes the
warpings that are **absolutely continuous with $\gamma' > 0$ a.e.** — the natural
class for the elastic theory, and the one for which $\Phi$ is exactly a bijection.
Smooth diffeomorphisms are the special case of continuous $\gamma'$; every formula
below reads the same for both. The change-of-variables formula $\int h(\gamma(t))
\gamma'(t)\,dt = \int h(s)\,ds$, used constantly from here on, is the familiar
calculus substitution for smooth $\gamma$ and, for the absolutely continuous
class, the substitution theorem of Lebesgue theory — a companion of Ch. 5,
Facts 4.7, which we likewise cite.)

*Proof.* We need to show that $\Phi$ maps $\Gamma$ into $\mathcal S_+$ and that
the displayed map $\psi \mapsto \gamma$ is a two-sided inverse. For
$\gamma\in\Gamma$ (with $\gamma' > 0$), $\psi = \sqrt{\gamma'} > 0$ and
$\|\psi\|^2 = \int_0^1\gamma' = 1$ (Chapter 12, Proposition 2.3), so $\psi\in\mathcal
S_+$. Conversely, for $\psi\in\mathcal S_+$, set $\gamma(t) = \int_0^t\psi^2$; then
$\gamma(0)=0$, $\gamma(1)=\|\psi\|^2=1$, $\gamma' = \psi^2 > 0$, so $\gamma\in\Gamma$
and $\sqrt{\gamma'} = \psi$. The two constructions invert each other, and $\gamma_
{\mathrm{id}}' = 1$ gives $\psi\equiv1$. $\blacksquare$

> **Reading (warpings become sphere points).** A warping is an awkward object — a
> nonlinear, constrained, monotone function. Its square-root derivative $\psi =
> \sqrt{\gamma'}$ is a **point on the unit sphere of $L^2$**, an object whose
> geometry we understand completely (Chapter 3). The nonlinear group $\Gamma$ is
> thereby coordinatized by a piece of a sphere, and the curvature of "the space of
> warpings" becomes the (known, constant) curvature of the sphere. This is the
> first and simplest instance of the square-root velocity idea: *replace a function
> by the square root of its derivative, and a hard geometry becomes a round one.*

### Definition 5.2 (the Fisher–Rao phase distance — preview)
Because warpings live on the unit sphere via $\Phi$, they inherit the sphere's
geodesic (great-circle) distance: for $\gamma_1,\gamma_2\in\Gamma$ with $\psi_i =
\sqrt{\gamma_i'}$,
$$
d_{\mathrm{phase}}(\gamma_1, \gamma_2) = \arccos\!\big\langle \psi_1, \psi_2\big\rangle
= \arccos\!\int_0^1 \sqrt{\gamma_1'(t)\,\gamma_2'(t)}\,dt \;\in [0, \tfrac\pi2).
$$
This is the **Fisher–Rao distance on $\Gamma$** — the metric on *phase* promised in
Chapter 12's wish list, item (4). (We derive it properly in Chapter 15 —
Definition 3.1 and Proposition 6.2 there; here it is the sphere's distance read
through $\Phi$.)

The decisive structural fact is that warping acts on the sphere by *isometries*.

### Theorem 5.3 (warping acts on the sphere by isometries)
For $\psi\in L^2$ and $\gamma\in\Gamma$, define the action
$$
(\psi, \gamma) \;\longmapsto\; \psi * \gamma := (\psi\circ\gamma)\,\sqrt{\gamma'} .
$$
This is a right action of $\Gamma$ on $L^2$ that **preserves the $L^2$ norm and
inner product**: $\|\psi*\gamma\| = \|\psi\|$ and $\langle \psi_1*\gamma,\ \psi_2*
\gamma\rangle = \langle\psi_1,\psi_2\rangle$. In particular it maps the unit sphere
to itself, and on $\Gamma \cong \mathcal S_+$ it is right-composition: if $\psi_i =
\sqrt{\gamma_i'}$ then $\psi_1 * \gamma_2 = \sqrt{(\gamma_1\circ\gamma_2)'}$.

*Proof.* *Isometry:* by the change of variables $s = \gamma(t)$, $ds = \gamma'(t)\,
dt$,
$$
\langle\psi_1*\gamma, \psi_2*\gamma\rangle = \int_0^1 \psi_1(\gamma(t))\psi_2(\gamma(t))
\,\gamma'(t)\,dt = \int_0^1 \psi_1(s)\psi_2(s)\,ds = \langle\psi_1,\psi_2\rangle,
$$
so norms and inner products are preserved (take $\psi_1=\psi_2$ for the norm).
*Action:* $(\psi*\gamma_1)*\gamma_2 = ((\psi\circ\gamma_1)\sqrt{\gamma_1'})\circ
\gamma_2 \cdot\sqrt{\gamma_2'} = (\psi\circ\gamma_1\circ\gamma_2)(\sqrt{\gamma_1'}
\circ\gamma_2)\sqrt{\gamma_2'} = (\psi\circ(\gamma_1\gamma_2))\sqrt{(\gamma_1\gamma_2)
'}$ using the chain rule $(\gamma_1\circ\gamma_2)' = (\gamma_1'\circ\gamma_2)\gamma_2'$;
this is $\psi*(\gamma_1\gamma_2)$, and $\psi*\gamma_{\mathrm{id}} = \psi$. The
group-law identity is the case $\psi = \sqrt{\gamma_1'}$. $\blacksquare$

> **Reading (the structural promise of Part III).** Theorem 5.3 is the whole point
> of the chapter, and the reason elastic FDA works. In the **square-root**
> coordinates $\psi$, the warping group acts on $L^2$ by **isometries** — exactly
> item (1) of the wish list, which the $L^2$ action on functions failed (Chapter 12,
> Proposition 4.1). Warping, the operation that *distorted* $L^2$ distances and
> enabled pinching, becomes a *rigid rotation* of the sphere. The consequences cascade
> through Part III: because the action is by isometries, the $L^2$ distance on
> $\psi$'s **is** warping-invariant; orbits become closed (rotations of a sphere are
> nice); the quotient acquires a genuine metric; and pinching is impossible
> (Chapter 12, Exercise 8). The square-root velocity transform of Chapter 16 applies
> exactly this idea to the *data* functions $f$ — replacing $f$ by $q = \operatorname
> {sgn}(f')\sqrt{|f'|}$ — so that the same isometric action aligns curves of any
> shape. Theorem 5.3, restricted to warpings, is the template.

> **Exercise 4.** Verify the half-density bijection $\Phi$ (Theorem 5.1) and compute
> $\psi = \sqrt{\gamma'}$ for $\gamma_a(t) = t^a$; where does it sit on the sphere as
> $a$ varies?
>
> **Exercise 5.** Show the composition law in $\psi$-coordinates: $\sqrt{(\gamma_1
> \circ\gamma_2)'} = (\sqrt{\gamma_1'}\circ\gamma_2)\sqrt{\gamma_2'}$.
>
> **Exercise 6.** Prove Theorem 5.3's isometry property by the change of variables,
> and conclude the action sends $\mathcal S_+$ into itself.

---

## 6. Why the group structure is exactly what statistics needs

Collecting the threads, the group action delivers precisely the operations the rest
of Part III requires:

- **partition into shapes** (Proposition 1.3) — so "shape space" $\mathcal F/\Gamma$
  is well defined and statistics on shapes makes sense;
- **transitivity within an orbit** — any re-timing of $f$ is reachable from any
  other, so alignment can move freely along the orbit (Exercise 10);
- **invariance descends** (Proposition 3.2) — an invariant metric on $\mathcal F$
  pushes down to a metric on shapes;
- **inverses give symmetry** — the phase distance is symmetric because $\gamma^{-1}
  \in\Gamma$ (Chapter 12), and one can undo any alignment;
- **closure gives chaining** — compose alignments, build group means of warpings
  (Chapter 18);
- and the **half-density map** turns all of this from abstract group theory into
  concrete sphere geometry, on which warping acts by isometries (Theorem 5.3).

> **Exercise 7.** Show $d_{\mathrm{amp}}$ from the $L^2$ distance is only a
> pseudometric by exhibiting distinct orbits $[0]$ and $[g]$ ($g(0)=0$, $g\ne0$)
> with $d_{\mathrm{amp}}([0],[g]) = 0$ (pinching).
>
> **Exercise 8.** Show directly that $0 \in \overline{[g]}^{\,L^2}$ but $0\notin[g]$,
> so the orbit is not $L^2$-closed.
>
> **Exercise 9.** Exhibit a sequence $\gamma_n\in\Gamma$ converging uniformly to a
> non-invertible monotone limit (a "degenerate warping"), showing $\Gamma$ is
> **incomplete** under the sup metric; relate the limit to pinching.
>
> **Exercise 10 (\*necessary).** Show the action is transitive on each orbit: for $f, g$ with
> $[f]=[g]$ there is $\gamma$ with $g = f\circ\gamma$, unique if $f$ is injective.

---

## 7. What we built, and the bridge to Chapters 14–16

We erected the geometric scaffolding of elastic FDA:

- **group actions, orbits, and the quotient** — making *shape* $= $ orbit and
  *shape space* $= \mathcal F/\Gamma$ rigorous (§1–§2);
- the **amplitude distance** $d_{\mathrm{amp}} = \inf_\gamma d(\cdot, \cdot\circ
  \gamma)$ on the quotient, a metric **iff** $d$ is invariant and orbits are closed
  (§3), with **pinching identified as non-closed orbits** (Proposition 3.3);
- **alignment as projection onto an orbit**, and templates/sections (§4);
- the **half-density map** $\Gamma \cong \mathcal S_+$ (Theorem 5.1), the **phase
  distance** as great-circle distance (Definition 5.2), and the decisive
  **Theorem 5.3: warping acts by isometries in square-root coordinates** — the
  structural promise that an invariant geometry exists (§5).

**The path is now clear.** Chapter 14 completes the autopsy of the $L^2$ approach,
making fully explicit why no repair within the function-space geometry can work — the
defect is intrinsic to comparing values at fixed times. Chapter 15 then constructs
the **Fisher–Rao metric**: the (essentially unique) Riemannian metric on functions
that is invariant to warping, with its origin in information geometry; we will see
that on warpings it is exactly the spherical metric of Definition 5.2, and that its
invariance is Theorem 5.3 in differential form. Chapter 16 introduces the
**square-root velocity transform** $q = \operatorname{sgn}(f')\sqrt{|f'|}$, which
extends the half-density map from warpings to *all* curves, flattening Fisher–Rao
into the ordinary $L^2$ metric and turning warping into the isometric action of
Theorem 5.3 — at which point Part I's Hilbert-space machinery returns, now measuring
shape. The unit vector $\sqrt{\gamma'}$ has become the center of gravity of the whole
theory.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** Reflexive: $f = f\circ\gamma_{\mathrm{id}}$ (identity). Symmetric: $g
= f\circ\gamma \Rightarrow f = g\circ\gamma^{-1}$ (inverse exists, $\Gamma$ a group).
Transitive: $g = f\circ\gamma_1$, $h = g\circ\gamma_2 \Rightarrow h = f\circ(\gamma_1
\circ\gamma_2)$ (closure). So $\sim$ is an equivalence whose classes are orbits.
$\blacksquare$

**Exercise 2.** $[\iota] = \{\iota\circ\gamma\} = \{\gamma : \gamma\in\Gamma\} =
\Gamma$ since $\iota\circ\gamma = \gamma$. $[c] = \{c\circ\gamma\} = \{c\}$ since
$c\circ\gamma = c$. A single bump $b$ has orbit $\{b\circ\gamma\}$ = all curves with
one bump of the same height but with the bump's location and width re-timed — "the
same bump, on every schedule." $\blacksquare$

**Exercise 3.** Injective $f$: $f\circ\gamma = f \Rightarrow f(\gamma(t)) = f(t)
\Rightarrow \gamma(t) = t$ (injectivity), so $\Gamma_f = \{\gamma_{\mathrm{id}}\}$.
Nontrivial example: $f = 0$ on $[0,\tfrac12]$ and $f(t) = t-\tfrac12$ on
$[\tfrac12,1]$; any $\gamma$ mapping $[0,\tfrac12]$ onto itself and equal to the
identity on $[\tfrac12,1]$ satisfies $f\circ\gamma = f$, an infinite stabilizer.
$\blacksquare$

**Exercise 4.** For $\gamma\in\Gamma$, $\psi = \sqrt{\gamma'} > 0$ and $\|\psi\|^2 =
\int\gamma' = 1$, so $\psi\in\mathcal S_+$; conversely $\gamma(t) = \int_0^t\psi^2$
recovers $\gamma\in\Gamma$ with $\sqrt{\gamma'} = \psi$. For $\gamma_a(t) = t^a$:
$\gamma_a' = a t^{a-1}$, so $\psi_a(t) = \sqrt a\, t^{(a-1)/2}$, a unit vector
($\int_0^1 a t^{a-1} = 1$). As $a\to\infty$, $\psi_a$ concentrates near $t=1$; as
$a\to0$, near $t=0$ — approaching the boundary $\partial\mathcal S_+$ (where $\psi$
hits $0$), i.e. the degenerate/pinching warpings. $\blacksquare$

**Exercise 5.** Chain rule: $(\gamma_1\circ\gamma_2)'(t) = \gamma_1'(\gamma_2(t))
\gamma_2'(t)$, so $\sqrt{(\gamma_1\circ\gamma_2)'} = \sqrt{\gamma_1'(\gamma_2)}\,
\sqrt{\gamma_2'} = (\sqrt{\gamma_1'}\circ\gamma_2)\sqrt{\gamma_2'}$, which is exactly
$\psi_1 * \gamma_2$ with $\psi_1 = \sqrt{\gamma_1'}$. $\blacksquare$

**Exercise 6.** $\langle\psi_1*\gamma, \psi_2*\gamma\rangle = \int_0^1 \psi_1(\gamma
(t))\psi_2(\gamma(t))\gamma'(t)\,dt$; substitute $s=\gamma(t)$, $ds = \gamma'(t)dt$
(valid as $\gamma\in\Gamma$ is an increasing bijection): $= \int_0^1\psi_1(s)\psi_2(s)
\,ds = \langle\psi_1,\psi_2\rangle$. With $\psi_1=\psi_2$, $\|\psi*\gamma\| = \|\psi\|$,
so unit vectors map to unit vectors: the action preserves $\mathcal S_+$ (positivity
is preserved since $\psi\circ\gamma > 0$ and $\sqrt{\gamma'} > 0$). $\blacksquare$

**Exercise 7.** By Proposition 3.3 (pinching), $d_{\mathrm{amp}}([0],[g]) =
\inf_\gamma\|0 - g\circ\gamma\|_{L^2} = \inf_\gamma\|g\circ\gamma\| = 0$ for $g(0)=0$,
$g\ne0$, while $[0] = \{0\} \ne [g]$. So $d_{\mathrm{amp}}$ vanishes between distinct
orbits — only a pseudometric. $\blacksquare$

**Exercise 8.** The pinching warpings $\gamma_\delta$ (Chapter 12, Theorem 4.3) give
$g\circ\gamma_\delta \to 0$ in $L^2$, so $0\in\overline{[g]}$. But $0\notin[g]$: each
$g\circ\gamma$ takes the same set of values as $g$ (just at re-timed arguments), so if
$g\not\equiv0$ then $g\circ\gamma\not\equiv0$. Hence $[g]$ is not $L^2$-closed.
$\blacksquare$

**Exercise 9.** $\gamma_n(t) = t^n \in \Gamma$ converges pointwise to the
discontinuous limit $\gamma_\infty(t) = 0$ for $t<1$, $\gamma_\infty(1)=1$ — a
degenerate, non-invertible monotone map (it collapses $[0,1)$ to $0$). Although the
convergence is not uniform here, a slight modification (e.g. $\gamma_n$ piecewise
linear with a knot approaching the corner) gives a uniformly Cauchy sequence whose
limit is a non-strictly-increasing map outside $\Gamma$. Either way $\Gamma$ is
**incomplete**: its limits include the pinching maps, which is the analytic root of
Theorem 4.3 of Chapter 12 (the infimum is approached at the degenerate boundary, not attained in
$\Gamma$). $\blacksquare$

**Exercise 10.** If $[f] = [g]$ then by definition $g = f\circ\gamma$ for some
$\gamma\in\Gamma$ — transitivity within the orbit. If $f$ is injective and $g =
f\circ\gamma = f\circ\gamma'$, then $f(\gamma(t)) = f(\gamma'(t))$ gives $\gamma =
\gamma'$ (injectivity), so the aligning warping is unique. $\blacksquare$

---

← [Chapter 12: The registration problem](12_registration_problem.md) · [README](README.md) · → [Chapter 14: Why the $L^2$ metric fails](14_why_l2_fails.md)


\newpage

# Chapter 14 — Why the $L^2$ Metric Fails

*Chapter 12 catalogued the symptoms — non-invariance, pinching, blurred means,
inflated PCA — and Chapter 13 gave them a geometric face (non-closed orbits). This
chapter delivers the **diagnosis**: a single root cause and a precise impossibility
theorem. The cause is that the warping group does **not act by isometries** on
$(L^2, \|\cdot\|)$ — the composition operator $C_\gamma : f \mapsto f\circ\gamma$ is
not unitary. The impossibility is sharper: **no nonzero inner-product metric on
function values can be made warping-invariant at all**, so the defect cannot be
patched within the function-space geometry — Part III is necessary, not optional.
Then comes the resolution in embryo: invariance is impossible on the values $f$, but
possible on the **square root of the derivative** $q = \operatorname{sgn}(f')
\sqrt{|f'|}$, for which the warping action *is* an isometry and $\|q_f - q_g\|$ *is*
warping-invariant. That single change of representation is the door into Fisher–Rao
(Chapter 15) and the SRVF (Chapter 16).*

**Prerequisites.** [Chapter 6](06_operators_riesz.md) (bounded operators, adjoints,
unitary operators, multiplication operators), [Chapter 12](12_registration_problem.md)
(non-invariance, pinching), [Chapter 13](13_warping_group_actions.md) (the isometric
$\sqrt{}$-action, Theorem 5.3). Undergraduate calculus (chain rule, change of
variables).

> **The spine of the chapter.** The composition operator $C_\gamma$ is **not
> unitary** (Proposition 1.2) — the operator-theoretic root cause. The
> **impossibility theorem** (Theorem 2.1): no nonzero weighted-$L^2$ inner product
> on function *values* is $\Gamma$-invariant, so no patch exists. The **resolution**
> (Theorem 4.2): under $q = \operatorname{sgn}(f')\sqrt{|f'|}$, warping acts by
> isometry and $\|q_f - q_g\|$ is invariant — invariance lives on derivatives, not
> values.

---

## 0. Orientation

We have seen *that* the $L^2$ approach to registration fails (Chapter 12) and
*where* it fails topologically (Chapter 13). The remaining question is *why*, at the
deepest level — and whether some cleverer choice within the same Hilbert-space
geometry might rescue it. This chapter answers: no. The failures are not independent
pathologies to be patched one by one; they are facets of one fact, that warping is
not an isometry of $(L^2, \|\cdot\|)$. And the obstruction is rigid: we will prove
that *no* inner-product metric comparing function values can be warping-invariant.
Invariance must therefore be sought in a different representation of the curve, and
the chain rule points unmistakably to the derivative — specifically its square root.
By the chapter's end we will have, as a motivated discovery rather than a definition
handed down, the object on which all of Part III is built.

Throughout, $C_\gamma$ denotes the **composition (re-timing) operator** $C_\gamma f =
f\circ\gamma$, and $\Gamma$ is the warping group (Chapters 12–13).

---

## 1. The root cause: warping is not an isometry of $L^2$

### Proposition 1.1 ($C_\gamma$ is bounded and invertible, with $C_\gamma^{-1} = C_{\gamma^{-1}}$)
For $\gamma\in\Gamma$ with $\gamma'$ bounded above and below (e.g. a $C^1$
diffeomorphism — ample for the diagnosis), $C_\gamma : L^2 \to L^2$ is a bounded
linear bijection with inverse $C_{\gamma^{-1}}$, and
$$
\|C_\gamma f\|^2 = \int_0^1 f(\gamma(t))^2\,dt = \int_0^1 f(s)^2\,\frac{1}{\gamma'(\gamma^{-1}(s))}\,ds .
$$

*Proof.* Linearity: composition acts pointwise on values, $C_\gamma(\alpha f + g)
= (\alpha f + g)\circ\gamma = \alpha (f\circ\gamma) + g\circ\gamma$. ($C_\gamma$
is also well defined on a.e.-classes: under the standing bounds on $\gamma'$,
both $\gamma$ and $\gamma^{-1}$ are Lipschitz, and a Lipschitz map sends null
sets to null sets — scale an interval cover by the Lipschitz constant,
Definition 2.1 of Ch. 5.) The displayed identity is the change of variables $s =
\gamma(t)$ (Chapter 12, Proposition 4.1); it shows $\|C_\gamma f\|^2 = \int f^2/
(\gamma'\circ\gamma^{-1})$, finite because $1/(\gamma'\circ\gamma^{-1}) \in L^\infty$
for a fixed smooth $\gamma$ with $\gamma' > 0$ bounded below — so $C_\gamma$ is
bounded. $C_\gamma C_{\gamma^{-1}} = C_{\gamma^{-1}\circ\gamma} = C_{\gamma_{\mathrm
{id}}} = I$ (Chapter 13), so $C_\gamma$ is invertible with the stated inverse.
$\blacksquare$

### Proposition 1.2 ($C_\gamma$ is unitary iff $\gamma = \gamma_{\mathrm{id}}$)
The adjoint satisfies $C_\gamma^* C_\gamma = M_{w}$, multiplication by $w = 1/(\gamma'
\circ\gamma^{-1})$. Hence $C_\gamma$ is **unitary** (norm-preserving) if and only if
$\gamma = \gamma_{\mathrm{id}}$.

*Proof.* For $f, g$, using the change of variables,
$$
\langle C_\gamma f, g\rangle = \int_0^1 f(\gamma(t))g(t)\,dt = \int_0^1 f(s)\,g(\gamma^{-1}(s))\,\frac{1}{\gamma'(\gamma^{-1}(s))}\,ds = \langle f,\ M_{w}\,C_{\gamma^{-1}} g\rangle,
$$
so $C_\gamma^* = M_w C_{\gamma^{-1}}$ and $C_\gamma^* C_\gamma = M_w C_{\gamma^{-1}}
C_\gamma = M_w$. $C_\gamma$ is unitary iff $C_\gamma^*C_\gamma = I$, i.e. $w \equiv
1$, i.e. $\gamma'\circ\gamma^{-1} \equiv 1$, i.e. $\gamma' \equiv 1$, i.e. $\gamma =
\gamma_{\mathrm{id}}$. $\blacksquare$

> **Reading (the one sentence behind every failure).** **The warping group acts on
> $(L^2, \|\cdot\|)$ by bounded invertible operators that are not isometries** —
> $C_\gamma^* C_\gamma = M_w \ne I$. Every pathology of Chapters 12–13 flows from
> this single operator equation. The "extra" factor $w = 1/(\gamma'\circ\gamma^{-1})$
> is the local stretching of the clock; because it is not $1$, warping inflates or
> deflates $L^2$ length, and — since $w$ can be made enormous or tiny — it can pump
> the norm toward $0$ (pinching) or distort any distance (non-invariance). The cure
> must somehow absorb that factor $w$. The chain rule will show $\sqrt{\gamma'}$
> absorbs exactly $\sqrt{w}$.

> **Exercise 1.** Verify $C_\gamma^* = M_w C_{\gamma^{-1}}$ with $w = 1/(\gamma'\circ
> \gamma^{-1})$, and hence $C_\gamma^* C_\gamma = M_w$; conclude unitarity forces
> $\gamma = \gamma_{\mathrm{id}}$.
>
> **Exercise 2.** Using $\|C_\gamma f\|^2 = \int f^2/(\gamma'\circ\gamma^{-1})$, find
> a warping and an $f$ making $\|C_\gamma f\|$ large, and another making it small —
> exhibiting both inflation and deflation of $L^2$ length.

---

## 2. The impossibility theorem: no invariant inner product on values

One might hope to *replace* the $L^2$ inner product by a cleverer weighted one,
$\langle f, g\rangle_w = \int_0^1 f(t)g(t)\,w(t)\,dt$, chosen so that warping becomes
an isometry. It cannot be done.

### Theorem 2.1 (no nonzero warping-invariant inner product on function values)
Let $w \ge 0$ be measurable and locally integrable on $(0,1)$ (integrable on
every closed subinterval). The weighted inner product $\langle f, g
\rangle_w = \int fg\,w$ is invariant under the warping action,
$$
\langle f\circ\gamma,\ g\circ\gamma\rangle_w = \langle f, g\rangle_w \quad \text{for all continuous } f, g \text{ and all smooth } \gamma\in\Gamma,
$$
**if and only if $w \equiv 0$ a.e.** No nontrivial inner-product metric comparing
function values is warping-invariant.

*Proof.* If $w = 0$ a.e., both sides vanish for all $f, g$ — so we need to show
the converse. Suppose invariance holds.

*Step 1 (interval masses transform).* Suppose $\gamma \in \Gamma$ is smooth and
$[a,b] \subset (0,1)$. Take $f = g = \tau_\delta$, the continuous trapezoid of
Theorem 7.1(3) of Ch. 5 that is $1$ on $[a+\delta, b-\delta]$ and $0$ outside
$(a,b)$. Then $f g = \tau_\delta^2 \to \mathbf 1_{(a,b)}$ pointwise as $\delta
\to 0$, with $0 \le \tau_\delta^2 \le \mathbf 1_{(a,b)}$; likewise
$(f\circ\gamma)(g\circ\gamma) \to \mathbf 1_{(\gamma^{-1}(a),\gamma^{-1}(b))}$
dominated by an interval indicator. Both dominating functions times $w$ are
integrable (local integrability), so DCT (Theorem 4.3 of Ch. 5) applied to the
invariance identity gives
$$
\int_{\gamma^{-1}(a)}^{\gamma^{-1}(b)} w \;=\; \int_a^b w
\qquad\text{for every } [a,b] \subset (0,1) \text{ and smooth } \gamma \in \Gamma .
$$

*Step 2 (all intervals carry the same mass).* $\Gamma$ is transitive on ordered
pairs of interior points: given $a < b$ and $c < d$ in $(0,1)$, the piecewise
linear increasing bijection through $(c, a)$ and $(d, b)$, with its two corners
rounded to make it a diffeomorphism, is a smooth $\gamma \in \Gamma$ with
$\gamma(c) = a$, $\gamma(d) = b$, i.e. $\gamma^{-1}(a) = c$, $\gamma^{-1}(b) =
d$. By Step 1, $\int_c^d w = \int_a^b w$: **every** closed subinterval of
$(0,1)$ carries the same $w$-mass $\mu \ge 0$.

*Step 3 (the common mass is zero).* Additivity over $[\tfrac14,\tfrac12] \cup
[\tfrac12,\tfrac34] = [\tfrac14,\tfrac34]$ gives $\mu + \mu = \mu$, so $\mu = 0$.
Thus $\int_a^b w = 0$ for every subinterval; since $w \ge 0$, Facts 3.3 of Ch. 5
gives $w = 0$ a.e. on every subinterval, hence a.e. on $(0,1)$ (Exercise 1 of
Ch. 5: a countable union of null sets is null). $\blacksquare$

> **Reading (Part III is necessary, not optional).** This is the chapter's hardest
> negative result and the justification for everything that follows. It says the
> failure of $L^2$ is **not** a defect of one particular weight: *the entire family
> of inner-product metrics on function values is incompatible with warping
> invariance.* You cannot reweight, rescale, or otherwise tune the value-comparison
> metric into invariance. The interval-mass rule of Step 1 — whose infinitesimal
> form is the pointwise transformation rule $w(u) = w(\gamma(u))\,\gamma'(u)$ —
> demands that the weight scale by the local time-stretch $\gamma'$ under every
> warping, and no fixed weight can do that for all $\gamma$ at once. The only way
> out is to compare something other than values — and the transformation rule itself
> tells us what: an object that **already carries a factor of $\gamma'$**, so that a
> square root of it transforms by $\sqrt{\gamma'}$ and the metric can be invariant.
> That object is the derivative.

### Corollary 2.2 (any invariant metric is non-flat or non-value-based)
A warping-invariant metric on functions cannot be a (constant-coefficient) Hilbert
norm on the values $f$. It must either vary with the base function — a **Riemannian
metric** $\langle\cdot,\cdot\rangle_f$ depending on $f$ (the Fisher–Rao route,
Chapter 15) — or be a flat metric on a **transformed representation** of $f$ (the
SRVF route, Chapter 16). These turn out to be the same metric in two guises.

*Proof.* Theorem 2.1 rules out the only remaining option, a fixed weighted-$L^2$
norm on values. $\blacksquare$

---

## 3. The catalogue of failures, unified

Every symptom is now a corollary of "$C_\gamma$ is not unitary" ($C_\gamma^*C_\gamma
= M_w \ne I$). The table makes the diagnosis explicit.

| Symptom (where) | Mechanism via $C_\gamma^*C_\gamma = M_w$ |
|---|---|
| **Non-invariance** of $\|f\circ\gamma - g\circ\gamma\|$ (Ch. 12, Prop. 4.1) | $\|C_\gamma h\|^2 = \langle M_w h, h\rangle \ne \|h\|^2$ for $h = f-g$ |
| **Pinching**, $\inf_\gamma\|C_\gamma f\| = 0$ (Ch. 12, Thm 4.3) | $w = 1/(\gamma'\circ\gamma^{-1})$ can be driven to $0$ where $f \ne 0$ |
| **Non-closed orbits** (Ch. 13, Prop. 3.3) | the non-isometric action lets the orbit approach $0$ |
| **Asymmetry** of greedy alignment (Ch. 12, §4) | $C_\gamma$ and $C_{\gamma^{-1}}$ weight differently ($w$ vs $1/w$) |
| **Blurred mean** $\bar f \to g*p$ (Ch. 12, Prop. 5.1) | $L^2$ Fréchet mean of an orbit-family lies off the orbit |
| **PCA spectrum inflation** (Ch. 10, §7) | phase is a *nonlinear* group action; $L^2$/PCA is *linear* |

### Proposition 3.1 (the operator view of pinching)
For $f\in C[0,1]$ with $f(0)=0$, $\inf_{\gamma\in\Gamma}\|C_\gamma f\|_{L^2} = 0$.

*Proof.* This restates Theorem 4.3 of Chapter 12: $\|C_\gamma f\| =
\|f\circ\gamma\|$, and the pinching warpings $\gamma_\delta$ constructed there
drive it to $0$. In the weight picture, $\gamma_\delta$ makes $\gamma'$ huge on
$\gamma_\delta^{-1}(\{f \text{ large}\})$, i.e. the weight $w =
1/(\gamma'\circ\gamma^{-1})$ tiny where $f$ is large — the operator equation
$C_\gamma^*C_\gamma = M_w$ read as a recipe for norm collapse. $\blacksquare$

> **Reading.** Read top to bottom, the table says: *one operator equation, six
> disasters.* This is the value of finding the root cause — it converts a
> bewildering list of failures into a single statement, and it tells us precisely
> what a repair must achieve: **make warping unitary.** The last row is worth a separate
> note: even if we somehow rescued the metric, PCA would still struggle, because a
> time-shift is a *nonlinear* path through function space (Chapter 10, Example 7.1),
> and no *linear* method represents it compactly. The elastic framework addresses
> both — an invariant metric *and* a nonlinear separation of phase from amplitude.

> **Exercise 3.** Prove Theorem 2.1's key step in detail: that $\int fg\,w_1 =
> \int fg\,w_2$ for all test $f,g$ forces $w_1 = w_2$ a.e. (a "fundamental lemma of
> the calculus of variations").
>
> **Exercise 4.** Recast pinching operator-theoretically: show $\inf_\gamma\|C_\gamma
> f\| = 0$ by choosing $w = 1/(\gamma'\circ\gamma^{-1})$ concentrated away from the
> support of $f$.

---

## 4. Where invariance lives: the square root of the derivative

Theorem 2.1 told us the weight must scale by $\gamma'$. The chain rule produces
exactly such an object.

### The chain rule as a transformation law
For $\gamma\in\Gamma$,
$$
(f\circ\gamma)' = (f'\circ\gamma)\cdot\gamma' .
$$
So under warping the **derivative** $f'$ transforms with the very factor $\gamma'$
that Theorem 2.1 demanded — and a quantity built to carry $\sqrt{\gamma'}$ will
transform by an *isometry*. Define it.

### Definition 4.1 (square-root velocity function, SRVF — preview)
For an absolutely continuous $f$ (so $f' \in L^1$, Ch. 5 Facts 4.7 — precisely
the condition that puts $q_f$ in $L^2$, since $\int|q_f|^2 = \int|f'|$), the
**square-root velocity function (SRVF)** is
$$
q_f(t) = \operatorname{sgn}\!\big(f'(t)\big)\sqrt{|f'(t)|} \;\in L^2[0,1],
$$
with $q_f = 0$ where $f' = 0$. (Note $\|q_f\|^2 = \int |f'| $; and $q_f$ ignores
additive constants in $f$, since it depends only on $f'$.)

### Theorem 4.2 (the SRVF turns warping into an isometry; the $q$-distance is invariant)
For $f$ as above and $\gamma\in\Gamma$,
$$
q_{f\circ\gamma} = (q_f\circ\gamma)\,\sqrt{\gamma'} ,
$$
and consequently, for any $f, g$,
$$
\big\|q_{f\circ\gamma} - q_{g\circ\gamma}\big\|_{L^2} = \big\|q_f - q_g\big\|_{L^2}
\qquad\text{for all } \gamma\in\Gamma .
$$
Thus $d_q(f,g) := \|q_f - q_g\|_{L^2}$ is **warping-invariant**: warping acts on the
SRVFs by the isometry of Theorem 5.3 of Chapter 13.

*Proof.* By the chain rule, $(f\circ\gamma)' = (f'\circ\gamma)\gamma'$; since
$\gamma' > 0$, $\operatorname{sgn}((f'\circ\gamma)\gamma') = \operatorname{sgn}(f'
\circ\gamma)$ and $|(f'\circ\gamma)\gamma'| = |f'\circ\gamma|\,\gamma'$, so
$$
q_{f\circ\gamma} = \operatorname{sgn}(f'\circ\gamma)\sqrt{|f'\circ\gamma|\,\gamma'}
= \big(\operatorname{sgn}(f')\sqrt{|f'|}\big)\!\circ\gamma\ \cdot \sqrt{\gamma'}
= (q_f\circ\gamma)\sqrt{\gamma'} .
$$
This is exactly the action $q_f * \gamma$ of Chapter 13 (Theorem 5.3), which is an
$L^2$-isometry. The map $\psi \mapsto (\psi\circ\gamma)\sqrt{\gamma'}$ is linear
in $\psi$, so $q_{f\circ\gamma} - q_{g\circ\gamma} = ((q_f -
q_g)\circ\gamma)\sqrt{\gamma'}$, and
$$
\|q_{f\circ\gamma} - q_{g\circ\gamma}\|^2 = \big\|((q_f - q_g)\circ\gamma)\sqrt{\gamma'}\big\|^2
= \int_0^1 (q_f - q_g)^2(\gamma(t))\,\gamma'(t)\,dt = \int_0^1 (q_f - q_g)^2(s)\,ds = \|q_f - q_g\|^2 . \quad\blacksquare
$$

> **Reading (the resolution, discovered not decreed).** Compare Theorem 4.2 with
> Theorem 2.1. On the *values* $f$, no inner-product metric can be invariant. On the
> *square-root velocities* $q_f$, the **ordinary $L^2$ metric is already invariant**
> — because warping acts on the $q$'s by an honest isometry (a "rotation" weighted by
> $\sqrt{\gamma'}$, the unit-sphere action of Chapter 13). The factor of $\gamma'$
> that Theorem 2.1 said the weight must carry is carried instead by the
> representation: the SRVF *builds $\sqrt{\gamma'}$ into the object*. This is the
> entire idea of elastic FDA in one identity. Three remarks anchor it:
> - **What $d_q$ measures.** Since $q_f$ depends only on $f'$, $d_q(f,g) = 0 \iff f -
>   g$ is constant: the $q$-distance compares *shape* (the pattern of rise and fall),
>   ignoring absolute vertical level — appropriate, since level is amplitude handled
>   separately.
> - **Invariance, not yet quotient.** Theorem 4.2 gives invariance under
>   *simultaneous* warping (wish-list item 1). The full **amplitude distance**
>   between *shapes* is the quotient $\inf_\gamma\|q_f - (q_g\circ\gamma)\sqrt{\gamma'}
>   \|$ (Chapter 17) — and because the action is now isometric, this infimum is a
>   genuine metric with **no pinching** (the orbits of the isometric action are
>   closed).
> - **Why no contradiction with Theorem 2.1.** $f \mapsto q_f$ is *nonlinear* (a
>   square root), so $d_q$ is **not** an inner-product norm on the values $f$;
>   Theorem 2.1 is not violated, it is *circumvented* by leaving the linear
>   value-space.

### Example 4.3 (the invariance, watched in action)
Take $f(t) = t$ and $g \equiv 0$ on $[0,1]$. Their SRVFs are $q_f \equiv 1$
($f' \equiv 1$) and $q_g \equiv 0$, so $d_q(f,g) = \|q_f - q_g\| = 1$. Now warp
both by $\gamma(t) = t^2$: the warped curve $f\circ\gamma = t^2$ has derivative
$2t \ge 0$, so $q_{f\circ\gamma}(t) = \sqrt{2t}$ — precisely $(q_f\circ\gamma)
\sqrt{\gamma'} = 1\cdot\sqrt{2t}$, as Theorem 4.2 predicts — while $g\circ\gamma
= g$ keeps $q = 0$. The $q$-distance is unchanged:
$$
\|q_{f\circ\gamma} - q_{g\circ\gamma}\|^2 = \int_0^1 2t\,dt = 1 = d_q(f,g)^2 .
$$
Contrast the raw $L^2$ distance on the same pair: $\|f - g\|^2 = \int_0^1 t^2 =
\tfrac13$, but $\|f\circ\gamma - g\circ\gamma\|^2 = \int_0^1 t^4 = \tfrac15$
(Example 4.2 of Chapter 12). The value metric bends with the clock; the SRVF
metric does not. $\square$

> **Exercise 5 (\*necessary).** Prove the identity $q_{f\circ\gamma} = (q_f\circ\gamma)\sqrt{\gamma'}$
> carefully, justifying the sign and absolute-value steps for increasing $\gamma$.
>
> **Exercise 6.** Deduce the invariance $\|q_{f\circ\gamma} - q_{g\circ\gamma}\| =
> \|q_f - q_g\|$ from Exercise 5 via change of variables.
>
> **Exercise 7.** Compute $q_f$ for $f(t) = t^2$ (so $f' = 2t$) and for an affine
> $f(t) = a + bt$; verify $d_q(f, f + c) = 0$ for constants $c$.
>
> **Exercise 8.** Show $\|q_f\|^2 = \int_0^1 |f'|$ (the total variation of monotone
> $f$), and interpret: the SRVF norm measures cumulative motion, not vertical level.

---

## 5. Why "register, then analyze" is not a cure

A common practical workaround is two-step: first align the curves by *some*
criterion, then run ordinary $L^2$ statistics on the aligned curves. Theorem 2.1
explains why this is, at best, a heuristic.

- **The alignment step is ill-posed under $L^2$.** Minimizing $\|f\circ\gamma -
  \mu\|$ over $\Gamma$ has no minimizer (pinching, Proposition 3.1), so practitioners
  add penalties or constraints on $\gamma$ — choices that are *ad hoc* and change the
  answer. The criterion is not intrinsic.
- **The two steps use inconsistent geometries.** Alignment implicitly uses one
  notion of discrepancy; the subsequent PCA/mean uses $L^2$. There is no single
  distance making both coherent, so quantities like "distance between two registered
  curves" or "variance of the aligned sample" are not well-defined metric objects.
- **Inference is invalid.** Without a metric on shapes, there is no proper Fréchet
  mean, no proper notion of variance, no consistent confidence statements about
  shape. The blurred-mean and inflated-PCA pathologies persist in disguise.

> **Reading (the principled alternative).** The cure is not a better *procedure* but
> a better *geometry*: a single warping-invariant metric under which alignment,
> distance, mean, and PCA are all defined and mutually consistent. Theorem 4.2 has
> shown such a metric exists — $d_q$ and its quotient — and Theorem 2.1 has shown it
> *must* live on a transformed representation. The next chapters build it properly:
> Chapter 15 derives the **Fisher–Rao metric** whose flattening is $d_q$, explaining
> *why* the square root is forced (information geometry), and Chapter 16 develops the
> **SRVF** as a complete, invertible representation, with the full amplitude/phase
> separation in Chapter 17.

> **Exercise 9.** For a two-point shift family $\{g(\cdot - \tau_1), g(\cdot -
> \tau_2)\}$, argue the $L^2$ Fréchet mean (minimizer of $\sum_i\|f - g(\cdot -
> \tau_i)\|^2$) is the average $\tfrac12(g(\cdot-\tau_1) + g(\cdot-\tau_2))$, which is
> **not** a shift of $g$ — the mean leaves the shape family, unlike a registered
> (elastic) mean.
>
> **Exercise 10.** Explain why adding a roughness penalty on $\gamma$ to the $L^2$
> alignment objective makes the minimizer well-defined but **penalty-dependent** and
> **non-invariant**, so it does not yield a metric on shapes.

---

## 6. What we built, and the bridge to Chapter 15

We completed the diagnosis of the $L^2$ approach to registration:

- the **root cause**: the composition operator $C_\gamma$ is bounded and invertible
  but **not unitary**, $C_\gamma^*C_\gamma = M_w \ne I$ (Propositions 1.1–1.2);
- the **impossibility theorem**: *no* nonzero inner-product metric on function values
  is warping-invariant (Theorem 2.1), so the defect cannot be patched within the
  value geometry (Corollary 2.2);
- the **unified catalogue**: every symptom (non-invariance, pinching, asymmetry,
  blurred mean, PCA inflation) as a consequence of the non-isometric action (§3);
- the **resolution in embryo**: the chain rule makes the **square root of the
  derivative** $q_f = \operatorname{sgn}(f')\sqrt{|f'|}$ transform by an isometry, so
  $\|q_f - q_g\|$ *is* warping-invariant (Theorem 4.2) — invariance impossible on
  values is possible on derivatives, without contradiction because $f\mapsto q_f$ is
  nonlinear;
- the argument that **two-step "register then analyze" is a heuristic**, not a
  metric-consistent method (§5).

**Now we build the invariant geometry properly.** Theorem 4.2 produced $d_q$ almost
by luck — a square root that happened to absorb $\sqrt{\gamma'}$. Chapter 15 reveals
this is no accident: there is an essentially **unique** Riemannian metric on
functions invariant under warping, the **Fisher–Rao metric**, descending from the
geometry of probability distributions (the Fisher information), and the SRVF is
exactly the change of variables that **flattens** it into the $L^2$ metric — turning
the curved invariant metric into the round, computable $d_q$. We will see that the
phase distance $\arccos\int\sqrt{\gamma_1'\gamma_2'}$ glimpsed in Chapter 13 is the
Fisher–Rao geodesic distance, and that the "square root" recurring throughout
($\sqrt{\gamma'}$, $\sqrt{|f'|}$) is the half-density of information geometry. With
the metric in hand, Chapter 16 makes the SRVF a complete representation and Chapter
17 separates amplitude from phase — at last doing statistics on the shapes of
curves.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** From $\langle C_\gamma f, g\rangle = \int f(\gamma(t))g(t)\,dt$,
substitute $s = \gamma(t)$: $= \int f(s)g(\gamma^{-1}(s))\,\frac{1}{\gamma'(\gamma^
{-1}(s))}\,ds = \langle f,\ M_w C_{\gamma^{-1}}g\rangle$ with $w = 1/(\gamma'\circ
\gamma^{-1})$. So $C_\gamma^* = M_w C_{\gamma^{-1}}$, and $C_\gamma^*C_\gamma = M_w
C_{\gamma^{-1}}C_\gamma = M_w$. Unitary $\iff C_\gamma^*C_\gamma = I \iff w \equiv 1
\iff \gamma'\equiv1 \iff \gamma = \gamma_{\mathrm{id}}$. $\blacksquare$

**Exercise 2.** $\|C_\gamma f\|^2 = \int f^2/(\gamma'\circ\gamma^{-1})$. *Large:*
take $f$ concentrated near a point $s_0$ where $\gamma'(\gamma^{-1}(s_0))$ is small
(clock slow, so $1/\gamma'$ large) — the norm inflates. *Small:* take $f$ near a
point where $\gamma'$ is large (clock fast) — the norm deflates. Both occur for any
non-identity $\gamma$ (whose $\gamma'$ is both $<1$ and $>1$ somewhere, since
$\int\gamma' = 1$). $\blacksquare$

**Exercise 3.** Let $h := w_1 - w_2$ (locally integrable). For any $[a,b] \subset
(0,1)$, take $f = g = \tau_\delta$, the trapezoid of Theorem 7.1(3) of Ch. 5
approximating $\mathbf 1_{[a,b]}$: then $fg = \tau_\delta^2 \to \mathbf
1_{(a,b)}$ pointwise, dominated by an interval indicator times $|h| \in
L^1_{\mathrm{loc}}$, so DCT gives $\int_a^b h = \lim_\delta \int \tau_\delta^2 h
= 0$. Hence $H(x) := \int_{1/2}^x h \equiv 0$, and $h = H' = 0$ a.e. by the
Lebesgue fundamental theorem of calculus (Facts 4.7 of Ch. 5). Thus $w_1 = w_2$
a.e. — the "fundamental lemma" in its $L^1_{\mathrm{loc}}$ form. $\blacksquare$

**Exercise 4.** Pinching operator-theoretically: $\|C_\gamma f\|^2 = \int f^2 w$ with
$w = 1/(\gamma'\circ\gamma^{-1})$. Using the pinching warpings $\gamma_\delta$ of
Chapter 12 (which make $\gamma_\delta'$ huge on the support of $f$, hence $w$ tiny
there), $\int f^2 w \to 0$. So $\inf_\gamma\|C_\gamma f\| = 0$: the operator can
shrink any $f$ (with $f(0)=0$) to norm zero. $\blacksquare$

**Exercise 5.** $(f\circ\gamma)' = (f'\circ\gamma)\gamma'$ (chain rule). As $\gamma'
> 0$: $\operatorname{sgn}((f'\circ\gamma)\gamma') = \operatorname{sgn}(f'\circ\gamma)
= \operatorname{sgn}(f')\circ\gamma$, and $\sqrt{|(f'\circ\gamma)\gamma'|} =
\sqrt{|f'\circ\gamma|}\sqrt{\gamma'} = (\sqrt{|f'|}\circ\gamma)\sqrt{\gamma'}$.
Multiplying, $q_{f\circ\gamma} = (\operatorname{sgn}(f')\sqrt{|f'|})\circ\gamma\cdot
\sqrt{\gamma'} = (q_f\circ\gamma)\sqrt{\gamma'}$. $\blacksquare$

**Exercise 6.** $\|q_{f\circ\gamma} - q_{g\circ\gamma}\|^2 = \|((q_f - q_g)\circ
\gamma)\sqrt{\gamma'}\|^2 = \int (q_f - q_g)^2(\gamma(t))\gamma'(t)\,dt$; substitute
$s = \gamma(t)$, $ds = \gamma'(t)dt$: $= \int(q_f - q_g)^2(s)\,ds = \|q_f - q_g\|^2$.
$\blacksquare$

**Exercise 7.** $f(t) = t^2$: $f' = 2t \ge 0$, so $q_f(t) = \sqrt{2t}$. Affine $f(t)
= a + bt$: $f' = b$, $q_f = \operatorname{sgn}(b)\sqrt{|b|}$ (a constant function).
For $f + c$ ($c$ constant): $(f+c)' = f'$, so $q_{f+c} = q_f$ and $d_q(f, f+c) =
\|q_f - q_f\| = 0$. $\blacksquare$

**Exercise 8.** $\|q_f\|^2 = \int_0^1 (\operatorname{sgn}(f')\sqrt{|f'|})^2 = \int_0^1
|f'|$, the total variation of $f$ (the cumulative absolute motion). For monotone $f$
this is $|f(1) - f(0)|$. So the SRVF norm measures how much the curve *moves*, not how
high it sits — it is blind to additive constants, consistent with Exercise 7.
$\blacksquare$

**Exercise 9.** $\sum_i\|f - g(\cdot-\tau_i)\|^2$ is minimized (over all $f\in L^2$)
by the arithmetic mean $f^\star = \tfrac1n\sum_i g(\cdot-\tau_i)$ (the $L^2$ Fréchet
mean is the ordinary mean). For two shifts this is $\tfrac12(g(\cdot-\tau_1) +
g(\cdot-\tau_2))$, a sum of two shifted copies — generally **not** of the form
$g(\cdot-\tau)$, so it leaves the shape family (e.g. it has two bumps where $g$ has
one). An elastic mean, by contrast, stays a shift of $g$. $\blacksquare$

**Exercise 10.** Adding $\lambda\,\mathrm{Pen}(\gamma)$ (e.g. $\lambda\int(\gamma' -
1)^2$) to $\|f\circ\gamma - \mu\|^2$ makes the objective coercive in $\gamma$, so a
minimizer exists — but the minimizer depends on $\lambda$ and on the chosen penalty,
so different analysts get different alignments; and the combined objective is not
warping-invariant (the penalty singles out $\gamma_{\mathrm{id}}$), so it does not
descend to a metric on orbits. It is a regularized heuristic, not an intrinsic
distance. $\blacksquare$

---

← [Chapter 13: Warping & group actions](13_warping_group_actions.md) · [README](README.md) · → [Chapter 15: The Fisher–Rao metric](15_fisher_rao_metric.md)


\newpage

# Chapter 15 — The Fisher–Rao Metric

*Chapter 14 proved that a warping-invariant metric cannot be a flat inner product on
function values — it must be a Riemannian metric, curved, varying from point to
point. This chapter constructs it, and the construction is not an invention but a
*recognition*: the metric we need is the **Fisher–Rao metric** of information
geometry, the natural Riemannian metric on probability distributions. Its defining
virtue is **uniqueness** — by Čencov's theorem it is, up to scale, the *only* metric
invariant under the relevant transformations — so elastic FDA does not *choose* a
geometry, it *discovers the forced one*. The half-density embedding $p \mapsto
\sqrt p$ turns the Fisher–Rao metric into the round metric of a sphere, making it
explicit; restricted to warpings it is the phase distance $\arccos\int\sqrt{\gamma_1'
\gamma_2'}$ glimpsed in Chapter 13; and the square-root velocity transform is exactly
the chart that **flattens** it to the ordinary $L^2$ metric of Chapter 14.*

**Prerequisites.** [Chapter 13](13_warping_group_actions.md) (half-density map,
isometric action, sphere geometry), [Chapter 14](14_why_l2_fails.md) (impossibility
of an invariant value-metric, the SRVF $q_f$ and the invariance of $\|q_f - q_g\|$),
[Chapter 3](03_hilbert_spaces.md) (unit sphere of $L^2$). Undergraduate probability
(densities, expectation) and multivariable calculus (Riemannian line element as a
quadratic form on tangents). One cited deep theorem: Čencov's uniqueness.

> **The spine of the chapter.** The **Fisher information** defines a Riemannian
> metric on densities (Definition 1.1), and the **half-density $\sqrt p$** turns it
> into $4\times$ the round sphere metric (Theorem 2.1) — so the Fisher–Rao distance
> is an **angle**, $\arccos\int\sqrt{p_1 p_2}$. Restricted to warpings ($\gamma
> \leftrightarrow \gamma'$) this is the **phase metric** (Theorem 3.2), invariant by
> the isometric action of Chapter 13. Extended to curves via the **SRVF** it is the
> non-parametric Fisher–Rao metric $\|q_f - q_g\|$ (Theorem 4.2), with information
> form $\int(\delta f')^2/(4f')$. **Čencov** (Theorem 5.1) makes it the *unique*
> invariant choice.

---

## 0. Orientation

Why should the geometry of *probability distributions* have anything to do with
aligning *curves*? The link is the observation of Chapter 12: a warping $\gamma$ has
$\int_0^1 \gamma' = 1$, so $\gamma'$ is a **probability density** and $\gamma$ its
cumulative distribution function. Re-timing a curve is reparameterizing it by a
density. The natural, invariant geometry of densities is therefore the natural,
invariant geometry of warpings — and, extended through the derivative, of curves.
That geometry is Fisher–Rao.

We proceed: the Fisher information metric on parametric families (§1, the warm-up);
the half-density embedding that makes it spherical and explicit (§2); its restriction
to the warping group, recovering the phase distance (§3); its extension to curves via
the SRVF, recovering the elastic distance and revealing the information-form (§4);
the uniqueness that makes it forced (§5); and explicit geodesics for computation (§6).

---

## 1. The Fisher information metric

We begin where information geometry begins: a family of probability densities
indexed by parameters, and the natural way to measure distance between them.

### Definition 1.1 (Fisher information metric)
Let $\{p_\theta : \theta\in\Theta\subseteq\mathbb{R}^k\}$ be a smooth family of
probability densities on a sample space. The **Fisher information matrix** is
$$
I(\theta)_{ij} = \mathbb{E}_\theta\!\Big[\frac{\partial \log p_\theta}{\partial\theta_i}\,\frac{\partial \log p_\theta}{\partial\theta_j}\Big] = \int \frac{\partial_i p_\theta\,\partial_j p_\theta}{p_\theta} ,
$$
and the **Fisher–Rao Riemannian metric** on $\Theta$ is the line element
$$
ds^2 = \sum_{i,j} I(\theta)_{ij}\,d\theta_i\,d\theta_j .
$$

### Example 1.2 (two classic informations)
- **Location family** $p_\theta(x) = \phi(x-\theta)$ (e.g. $\mathcal N(\theta,1)$):
  $\partial_\theta\log p = -\phi'/\phi\,(x-\theta)$ evaluates to $I(\theta) =
  \mathbb{E}[(X-\theta)^2] = 1$ — flat.
- **Bernoulli** $p_\theta(1)=\theta$, $p_\theta(0)=1-\theta$: $I(\theta) =
  \frac{1}{\theta} + \frac{1}{1-\theta} = \frac{1}{\theta(1-\theta)}$ — curved,
  blowing up at the boundary (distinguishing $\theta = 0.01$ from $0.02$ is "easier"
  than $0.50$ from $0.51$). $\square$

> **Exercise 1.** Compute the Fisher information $I(\theta)$ for the $\mathcal
> N(\theta,1)$ family (answer $1$) and for Bernoulli$(\theta)$ (answer $1/(\theta(1-
> \theta))$).

> **Reading (why this metric).** The Fisher information measures how distinguishable
> nearby distributions are: large $I$ means a small parameter change produces a
> statistically detectable change in the distribution. Distance in the Fisher–Rao
> metric is therefore *statistical distinguishability* — the right notion of "how far
> apart" two distributions are. Crucially (and this is the link to registration),
> this distinguishability does not depend on how we *coordinatize* the sample space:
> relabeling outcomes by an invertible transformation cannot change how
> distinguishable two distributions are. That invariance is the Fisher–Rao metric's
> signature, and it is exactly the warping invariance we need.

---

## 2. The half-density embedding: densities become a sphere

The Fisher–Rao metric looks complicated — a $\theta$-dependent quadratic form. A
single change of variable makes it the simplest curved geometry there is: the round
sphere.

(A convention on the calculations. Throughout §§2–4 we compute with first-order
perturbations $\delta p$, $\delta s$, $\delta f'$ — the Riemannian line-element
calculus assumed in the Prerequisites. These are formal infinitesimal
computations; every *distance-level* conclusion drawn from them is verified
independently by exact arguments: the sphere formulas in §6 and Exercises 2–3
and 9, and the flat SRVF case by the change-of-variables identities of
Chapter 14.)

### Theorem 2.1 (the square-root flattens Fisher–Rao to the round metric)
Map a density $p$ to its **half-density** $s = \sqrt p$. Then $\|s\|_{L^2}^2 = \int p
= 1$, so $s$ lies on the unit sphere of $L^2$, and the Fisher–Rao metric becomes
$$
ds^2_{\mathrm{FR}} = \int \frac{(\delta p)^2}{p} = 4\int (\delta s)^2 = 4\,\|\delta s\|_{L^2}^2 ,
$$
i.e. **four times the standard round metric** on the unit sphere. Consequently the
Fisher–Rao geodesic distance between densities is an angle:
$$
d_{\mathrm{FR}}(p_1, p_2) = 2\arccos\!\int \sqrt{p_1 p_2} \;=\; 2\arccos\langle \sqrt{p_1}, \sqrt{p_2}\rangle ,
$$
where $\int\sqrt{p_1 p_2}$ is the **Bhattacharyya affinity**.

*Proof.* From $s = \sqrt p$, $\delta p = 2s\,\delta s$, so $(\delta p)^2/p = (2s\delta
s)^2/s^2 = 4(\delta s)^2$; integrating gives $ds^2_{\mathrm{FR}} = 4\|\delta s\|^2$.
The nonparametric Fisher metric $\int(\delta p)^2/p$ is the infinitesimal form of the
Fisher information (Definition 1.1) for the "full" density family. Since the
half-densities lie on the unit sphere and the metric is $4\times$ the sphere's round
metric, geodesics are great circles — that great circles are the length-minimizing
paths on the unit sphere of a Hilbert space is a classical fact we cite (and whose
formulas we verify in §6) — and the distance is $2\times$ the great-circle
angle $\arccos\langle s_1, s_2\rangle = \arccos\int\sqrt{p_1 p_2}$. $\blacksquare$

> **Reading (the round-sphere miracle).** This is the same move as Chapter 13's
> half-density map, now with its meaning revealed. The space of probability densities
> with the Fisher–Rao metric is, after $p \mapsto \sqrt p$, simply a **piece of a
> sphere** — a space of constant positive curvature, the most explicit curved
> geometry possible. Distances are angles; geodesics are great circles; everything
> is computable in closed form. The "square root" that kept appearing ($\sqrt{\gamma'}$,
> $\sqrt{|f'|}$) is the **half-density of information geometry**, and its job is
> always the same: turn a complicated invariant metric into the round metric of a
> sphere. (Scale conventions differ — using the half-density directly, without the
> factor $2$, gives $\arccos\int\sqrt{p_1p_2}$; we adopt that convention below to
> match Chapter 13.)

> **Exercise 2.** Carry out $ds^2_{\mathrm{FR}} = \int(\delta p)^2/p = 4\int(\delta
> s)^2$ with $s = \sqrt p$, confirming Fisher–Rao is $4\times$ the round metric.
>
> **Exercise 3.** Show $d_{\mathrm{FR}}(p_1,p_2) = 2\arccos\int\sqrt{p_1 p_2}$ and
> identify the Bhattacharyya affinity $\int\sqrt{p_1 p_2}$ (equal to $1$ iff $p_1 =
> p_2$).

---

## 3. Warpings as densities: the Fisher–Rao phase metric

Now specialize to warpings, using $\gamma \leftrightarrow \gamma'$ (warping $\to$
its density).

### Definition 3.1 (Fisher–Rao metric on $\Gamma$)
Identify $\gamma\in\Gamma$ with the density $\gamma'$ (Chapter 12, Proposition 2.3)
and hence with the half-density $\psi = \sqrt{\gamma'}\in\mathcal S_+$ (Chapter 13,
Theorem 5.1). The **Fisher–Rao distance on $\Gamma$** is the great-circle distance of
the half-densities:
$$
d_{\mathrm{FR}}(\gamma_1,\gamma_2) = \arccos\langle\psi_1,\psi_2\rangle = \arccos\!\int_0^1 \sqrt{\gamma_1'(t)\,\gamma_2'(t)}\,dt \;\in[0,\tfrac\pi2) .
$$

This is precisely the phase distance previewed in Chapter 13 (Definition 5.2). Its
defining property — the one Chapter 12's wish list demanded — is invariance.

### Theorem 3.2 ($d_{\mathrm{FR}}$ on $\Gamma$ is warping-invariant)
For all $\gamma_1,\gamma_2,\gamma\in\Gamma$,
$$
d_{\mathrm{FR}}(\gamma_1\circ\gamma,\ \gamma_2\circ\gamma) = d_{\mathrm{FR}}(\gamma_1,\gamma_2) .
$$

*Proof.* In half-density coordinates, $\psi_{\gamma_i\circ\gamma} = (\psi_i\circ
\gamma)\sqrt{\gamma'} = \psi_i * \gamma$ (Chapter 13, Theorem 5.3 / its composition
law). That action preserves the inner product, $\langle\psi_1*\gamma, \psi_2*\gamma
\rangle = \langle\psi_1,\psi_2\rangle$ (Theorem 5.3 of Chapter 13), so $\arccos\langle\cdot,\cdot
\rangle$ is unchanged. $\blacksquare$

> **Reading (the phase metric, secured).** The Fisher–Rao metric makes $\Gamma$ — the
> awkward, infinite-dimensional, nonlinear group of warpings — into a piece of a
> round sphere, with an invariant, symmetric, closed-form distance. This is the
> **metric on phase** (wish-list item 4): "how much re-timing separates two
> schedules" is the angle between their half-densities. The identity warping
> $\gamma_{\mathrm{id}} \leftrightarrow \psi\equiv1$ is the "north pole," and a
> warping's distance from the identity, $\arccos\int\sqrt{\gamma'}$, measures how
> much it distorts the clock. Statistics on phase (Chapter 18) is statistics on this
> sphere.

### Example 3.3 (how far is a warping from the identity?)
For the family $\gamma_a(t) = t^a$ ($a > 0$; Example 2.4 of Chapter 12), the
half-density is $\psi_a = \sqrt{a}\,t^{(a-1)/2}$, and the phase distance from
the identity ($\psi \equiv 1$) has a closed form:
$$
d_{\mathrm{FR}}(\gamma_{\mathrm{id}}, \gamma_a)
= \arccos \int_0^1 \sqrt{a}\;t^{(a-1)/2}\,dt
= \arccos\frac{2\sqrt a}{a + 1} .
$$
At $a = 1$ the affinity is $1$ and the distance $0$ — the identity itself. As
$a \to \infty$ (or $a \to 0$), the affinity $2\sqrt a/(a+1) \to 0$ and the
distance increases to $\pi/2$ — the supremum in Definition 3.1's range, attained
only in the limit as $\gamma_a$ degenerates toward a pinching warp
(Exercise 10 of Chapter 12). The phase distance thus grades re-timings from
"none" to "maximal", with the degenerate warps sitting exactly on the boundary.
$\square$

> **Exercise 4.** Compute $d_{\mathrm{FR}}(\gamma_1,\gamma_2)$ for $\gamma_1 =
> \mathrm{id}$ and $\gamma_2(t) = t^2$ (answer $\arccos\tfrac{2\sqrt2}{3} \approx
> 0.34$ — the case $a = 2$ of Example 3.3).
>
> **Exercise 5.** Prove Theorem 3.2 (invariance of the phase metric) from the
> isometric composition law $\psi_{\gamma_i\circ\gamma} = \psi_i*\gamma$ of Chapter 13.

---

## 4. The non-parametric Fisher–Rao metric on curves

We now extend from warpings (monotone, density-like) to *all* curves, via the SRVF —
recovering the elastic distance of Chapter 14 and exposing its Riemannian form.

### Definition 4.1 (non-parametric Fisher–Rao metric)
For absolutely continuous $f$ with $f'\in L^2$, represented by its SRVF $q_f =
\operatorname{sgn}(f')\sqrt{|f'|}$ (Chapter 14), the **(non-parametric) Fisher–Rao
metric** is the pullback of the $L^2$ metric under $f\mapsto q_f$. Its geodesic
distance is
$$
d_{\mathrm{FR}}(f, g) = \|q_f - q_g\|_{L^2} .
$$

### Theorem 4.2 (invariance, and the information form)
The non-parametric Fisher–Rao metric is **warping-invariant**, $d_{\mathrm{FR}}(f
\circ\gamma, g\circ\gamma) = d_{\mathrm{FR}}(f,g)$. For a monotone increasing $f$
(so $q_f = \sqrt{f'}$), the Riemannian line element is the **Fisher information
form**
$$
ds^2_{\mathrm{FR}} = \int_0^1 (\delta q_f)^2 = \int_0^1 \frac{(\delta f')^2}{4\,f'} ,
$$
identical to the Fisher metric $\int(\delta p)^2/p$ on densities (Theorem 2.1) with
$p = f'$.

*Proof.* Invariance is Theorem 4.2 of Chapter 14 ($\|q_{f\circ\gamma} - q_{g\circ
\gamma}\| = \|q_f - q_g\|$, via the isometric action). For the form: with $q_f =
\sqrt{f'}$, a tangent perturbation $\delta f$ gives $\delta q_f = \delta f'/(2\sqrt
{f'})$, so $(\delta q_f)^2 = (\delta f')^2/(4f')$; integrating gives the line element,
which is the density Fisher metric with $p = f'$. $\blacksquare$

> **Reading (the unity revealed).** Three objects we have built separately are now
> one. The **elastic distance** $\|q_f - q_g\|$ (Chapter 14, found almost by luck) is
> the **geodesic distance** of the non-parametric **Fisher–Rao metric**, and that
> metric is the **Fisher information metric** applied to the *velocity density* $f'$.
> The square root in the SRVF is the half-density of §2; the invariance is the
> information-geometric invariance of §1; the $L^2$-flatness is the round-sphere
> picture of §2 with the unit-norm constraint relaxed (general curves have $\|q_f\|^2
> = \int|f'| =$ total variation, not fixed to $1$, so the SRVF space is *flat* $L^2$,
> not a sphere — the source of the clean linear geodesics in §6). For monotone
> curves and warpings, where $\int f' $ is fixed, we are back on the sphere. This is
> why warpings get a *spherical* geometry (phase) and general amplitudes get a *flat*
> one — a distinction that organizes all of Chapter 17.

> **Exercise 6.** Derive the information form $ds^2_{\mathrm{FR}} = \int(\delta f')^2/
> (4f')$ for monotone $f$ from $q_f = \sqrt{f'}$, matching the density Fisher metric
> with $p = f'$.
>
> **Exercise 7.** Show $d_{\mathrm{FR}}(f,g) = \|q_f - q_g\|$ is a metric on curves
> *modulo additive constants* ($d_{\mathrm{FR}}(f, f+c) = 0$), inheriting symmetry and
> the triangle inequality from $L^2$.

---

## 5. Uniqueness: the metric is forced, not chosen

The deepest justification for Fisher–Rao is that there is no alternative.

### Theorem 5.1 (Čencov's uniqueness theorem — cited)
On the manifold of probability distributions (on a fixed finite sample space, and in
the appropriate infinite-dimensional sense), the Fisher–Rao metric is, up to a
positive scalar, the **unique** Riemannian metric invariant under sufficient
statistics (Markov morphisms) — equivalently, invariant under the relevant
reparameterizations of the sample space.

*Proof.* Beyond our scope; this is the foundational theorem of information geometry
(Čencov 1972; Campbell; Ay–Jost–Lê–Schwachhöfer for the infinite-dimensional/general
case). It is the one deep import of Part III's core chapters, flagged in the
Prerequisites; nothing downstream uses more than its statement (Corollary 5.2,
and the uniqueness narrative of Chapter 18). $\blacksquare$

### Corollary 5.2 (the elastic metric is forced)
Any Riemannian metric on curves that is invariant under the warping group $\Gamma$
is, up to scale, the non-parametric Fisher–Rao metric. In particular the elastic
distance $\|q_f - q_g\|$ is not one modeling choice among many — it is the essentially
unique warping-invariant option.

*Proof.* Warping invariance is exactly the reparameterization invariance of Čencov's
theorem (warpings of $[0,1]$ are the relevant sample-space transformations, with
$\gamma'$ the density), so any invariant metric must be a multiple of Fisher–Rao.
$\blacksquare$

> **Reading (why this resolves Chapter 14).** Chapter 14 proved no invariant *flat*
> metric exists on function values (Theorem 2.1). Čencov proves a unique invariant
> *Riemannian* metric **does** exist — and it is flat not on the values but on the
> SRVF representation $q_f$. The apparent contradiction dissolves: invariance forces
> curvature in $f$-coordinates, and the SRVF is precisely the chart that straightens
> it. There is exactly one invariant geometry, we have found it, and it is computable.
> Elastic FDA is therefore not a method to be compared against rivals on the same
> footing; within the requirement of warping invariance, it is *the* theory. This
> uniqueness is the intellectual payoff of Part III.

> **Exercise 8.** Explain, using Čencov's theorem, why one cannot "tune" the elastic
> metric for a particular dataset without sacrificing warping invariance — and why
> that is a feature, not a limitation.

---

## 6. Geodesics: morphing one curve into another

Because Fisher–Rao is flat in SRVF coordinates (for general curves) or spherical
(for warpings/densities), its geodesics — the shortest invariant paths, used to
*interpolate* and to *average* (Chapter 18) — are explicit.

### Proposition 6.1 (geodesics in SRVF space are straight lines)
For curves $f, g$ (modulo additive constants), the Fisher–Rao geodesic is the
straight line between their SRVFs,
$$
q_\tau = (1-\tau)\,q_f + \tau\,q_g, \qquad \tau\in[0,1],
$$
pulled back to functions $f_\tau$ via the inverse SRVF (Chapter 16). Its length is
$\|q_f - q_g\| = d_{\mathrm{FR}}(f,g)$.

*Proof.* In flat $L^2$ the geodesic between $q_f$ and $q_g$ is the line segment, of
length $\|q_f - q_g\|$; the SRVF map is an isometry onto its image, so the pullback
is the Fisher–Rao geodesic of the stated length. $\blacksquare$

### Proposition 6.2 (geodesics between warpings are great circles)
For warpings $\gamma_1,\gamma_2$ with half-densities $\psi_1,\psi_2$ and angle
$\theta = \arccos\langle\psi_1,\psi_2\rangle$, the Fisher–Rao geodesic is the
spherical interpolation (SLERP)
$$
\psi_\tau = \frac{\sin((1-\tau)\theta)}{\sin\theta}\,\psi_1 + \frac{\sin(\tau\theta)}{\sin\theta}\,\psi_2, \qquad \tau\in[0,1],
$$
with endpoints $\psi_{\tau=0} = \psi_1$ and $\psi_{\tau=1} = \psi_2$, with
$\|\psi_\tau\| = 1$ throughout, and length
$\theta = d_{\mathrm{FR}}(\gamma_1,\gamma_2)$.

*Proof.* The great-circle (constant-speed geodesic) on the unit sphere between two
unit vectors is the SLERP formula (minimality of great circles is the classical
fact cited in Theorem 2.1). The endpoint conditions and $\|\psi_\tau\| = 1$ for
all $\tau$ are verified by direct computation in Exercise 9, and constant speed
makes the arc length equal the angle $\theta$. $\blacksquare$

> **In practice.** These geodesics are what a practitioner sees as **morphing**: a
> continuous, shortest, warping-invariant deformation of one curve (or warping) into
> another. The midpoint $\tau = \tfrac12$ is the geodesic average of two curves — the
> two-sample case of the elastic (Karcher) mean of Chapter 18, which, unlike the
> blurred cross-sectional mean (Chapter 12), preserves shape. Linear interpolation of
> SRVFs is the computational workhorse of elastic FDA.

> **Exercise 9.** Verify Proposition 6.2: check $\psi_0 = \psi_1$, $\psi_1 = \psi_2$
> (endpoints), $\|\psi_\tau\| = 1$ for all $\tau$, and that the curve has constant
> speed $\theta$.
>
> **Exercise 10.** Examine the great-circle geodesic as $\gamma_1\to\gamma_2$ (so
> $\theta\to0$) and as $\gamma_2$ approaches a degenerate warping ($\theta\to\pi/2$):
> show degeneracy is confined to the closed boundary $\partial\mathcal S_+$, the
> spherical analogue of pinching.

---

## 7. What we built, and the bridge to Chapter 16

We constructed the warping-invariant geometry from first (information-geometric)
principles:

- the **Fisher information metric** on densities — *statistical distinguishability*,
  invariant by construction (§1);
- the **half-density embedding** $p\mapsto\sqrt p$, turning Fisher–Rao into the
  **round sphere metric**, with distance $\arccos\int\sqrt{p_1p_2}$ (§2);
- its restriction to the **warping group**, recovering the invariant **phase
  distance** $\arccos\int\sqrt{\gamma_1'\gamma_2'}$ (§3);
- its extension to **curves** via the SRVF, recovering the **elastic distance**
  $\|q_f - q_g\|$ as a Fisher–Rao geodesic distance, with the **information form**
  $\int(\delta f')^2/(4f')$ (§4);
- **Čencov uniqueness**: Fisher–Rao is the *only* invariant metric, so the elastic
  framework is forced (§5);
- explicit **geodesics** — straight lines (curves) and great circles (warpings) —
  the basis of morphing and elastic means (§6).

**The metric is built; now we make the representation complete.** Chapter 16 develops
the **square-root velocity transform** in full: that $f \mapsto q_f$ is a *bijection*
(with explicit inverse $f(t) = f(0) + \int_0^t q_f|q_f|$) between curves (modulo
constants) and $L^2$, so nothing is lost; the precise function spaces involved; and
the consequence that **all of Part I's Hilbert-space machinery now applies to $q$**,
but measuring shape. Then Chapter 17 forms the **quotient** by the warping group —
the orbits of the *isometric* SRVF action are closed, so the amplitude distance
$\inf_\gamma\|q_f - (q_g\circ\gamma)\sqrt{\gamma'}\|$ is a genuine metric with **no
pinching** — and separates amplitude from phase, aligning by dynamic programming.
With the Fisher–Rao metric of this chapter as the ruler and the SRVF as the chart,
statistics on the shapes of curves (Chapter 18) becomes ordinary Hilbert-space
statistics in disguise.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** $\mathcal N(\theta,1)$: $\log p_\theta(x) = -\tfrac12(x-\theta)^2 +
\text{const}$, $\partial_\theta\log p = (x-\theta)$, $I(\theta) = \mathbb{E}[(X-
\theta)^2] = 1$. Bernoulli$(\theta)$: $\log p = \mathbf 1_{x=1}\log\theta + \mathbf
1_{x=0}\log(1-\theta)$, $\partial_\theta\log p = \tfrac{\mathbf 1_{x=1}}{\theta} -
\tfrac{\mathbf 1_{x=0}}{1-\theta}$, and $I(\theta) = \tfrac{\theta}{\theta^2} +
\tfrac{1-\theta}{(1-\theta)^2} = \tfrac1\theta + \tfrac1{1-\theta} = \tfrac{1}{\theta
(1-\theta)}$. $\blacksquare$

**Exercise 2.** $s = \sqrt p \Rightarrow \int s^2 = \int p = 1$ (unit sphere). With
$\delta p = 2s\,\delta s$: $\int (\delta p)^2/p = \int (2s\delta s)^2/s^2 = 4\int
(\delta s)^2 = 4\|\delta s\|^2$. So the Fisher metric is $4\times$ the $L^2$ (round
sphere) metric on half-densities. $\blacksquare$

**Exercise 3.** Geodesic distance on the unit sphere between $s_1 = \sqrt{p_1}$ and
$s_2 = \sqrt{p_2}$ is the angle $\arccos\langle s_1, s_2\rangle = \arccos\int\sqrt
{p_1 p_2}$; with the factor-$2$ density convention, $d_{\mathrm{FR}} = 2\arccos\int
\sqrt{p_1 p_2}$. The affinity $\int\sqrt{p_1 p_2}$ is the Bhattacharyya coefficient,
$=1$ iff $p_1 = p_2$ (distance $0$) and $\to 0$ as the densities separate (distance
$\to\pi$ or $\pi/2$ per convention). $\blacksquare$

**Exercise 4.** $\gamma\leftrightarrow\gamma'$, $\psi = \sqrt{\gamma'}$, $d_{\mathrm
{FR}}(\gamma_1,\gamma_2) = \arccos\int\sqrt{\gamma_1'\gamma_2'}$. For $\gamma_1 =
\mathrm{id}$ ($\gamma_1' = 1$) and $\gamma_2 = (\cdot)^2$ ($\gamma_2' = 2t$):
$\int_0^1\sqrt{1\cdot2t}\,dt = \sqrt2\int_0^1 t^{1/2}dt = \sqrt2\cdot\tfrac23 =
\tfrac{2\sqrt2}{3}\approx0.943$, so $d_{\mathrm{FR}} = \arccos(0.943)\approx0.34$ rad
— a moderate phase distance from the identity. $\blacksquare$

**Exercise 5.** $\psi_{\gamma_i\circ\gamma} = (\psi_i\circ\gamma)\sqrt{\gamma'} =
\psi_i*\gamma$ (Chapter 13, Theorem 5.3 composition law). Since $\langle\psi_1*\gamma,
\psi_2*\gamma\rangle = \langle\psi_1,\psi_2\rangle$ (isometry), $\arccos\langle\cdot,
\cdot\rangle$ is preserved: $d_{\mathrm{FR}}(\gamma_1\circ\gamma,\gamma_2\circ\gamma)
= d_{\mathrm{FR}}(\gamma_1,\gamma_2)$. $\blacksquare$

**Exercise 6.** For increasing $f$, $q_f = \sqrt{f'}$ and $\delta q_f = \delta f'/(2
\sqrt{f'})$ (chain rule for the square root). So $(\delta q_f)^2 = (\delta f')^2/(4
f')$ and $ds^2_{\mathrm{FR}} = \int(\delta q_f)^2 = \int(\delta f')^2/(4f')$ — the
Fisher information form with density $p = f'$. $\blacksquare$

**Exercise 7.** $d_{\mathrm{FR}}(f,g) = \|q_f - q_g\|$ inherits symmetry and the
triangle inequality from the $L^2$ norm. But $q_f$ depends only on $f'$, so $q_{f+c}
= q_f$; hence $d_{\mathrm{FR}}(f, f+c) = 0$ although $f \ne f+c$. So $d_{\mathrm{FR}}$
is a genuine metric on curves **modulo additive constants** (equivalently, on the
derivatives), a pseudometric on functions. $\blacksquare$

**Exercise 8.** By Čencov (Theorem 5.1), the Fisher–Rao metric is the *unique*
(up to scale) reparameterization-invariant metric. Any modification — a data-adaptive
weight, a different exponent — that genuinely changes the geometry must therefore
break warping invariance (else it would be a second invariant metric, contradicting
uniqueness). So "tuning" the elastic metric necessarily sacrifices the very property
(invariance to timing) that motivates elastic analysis. This is a feature: it means
the geometry is *determined by the problem* (compare shapes invariantly), not by
arbitrary analyst choices, giving reproducibility and a canonical answer.
$\blacksquare$

**Exercise 9.** At $\tau=0$: $\psi_{\tau=0} = \tfrac{\sin\theta}{\sin\theta}\psi_1 + 0 =
\psi_1$; at $\tau=1$: $\psi_{\tau=1} = 0 + \tfrac{\sin\theta}{\sin\theta}\psi_2 = \psi_2$. Norm:
$\|\psi_\tau\|^2 = a^2 + 2ab\cos\theta + b^2$ with $a = \sin((1-\tau)\theta)/\sin
\theta$, $b = \sin(\tau\theta)/\sin\theta$; the identity $\sin^2((1-\tau)\theta) +
2\sin((1-\tau)\theta)\sin(\tau\theta)\cos\theta + \sin^2(\tau\theta) = \sin^2\theta$
(a product-to-sum computation) gives $\|\psi_\tau\| = 1$. Constant speed $\theta$
follows since the SLERP is the unit-speed great circle reparameterized linearly to
$[0,1]$. $\blacksquare$

**Exercise 10.** *(Great-circle endpoints and degeneracy.)* For $\gamma_1 = \gamma_2$,
$\theta = 0$ and the SLERP formula is a $0/0$ limit equal to $\psi_1$ for all $\tau$
(a constant geodesic, distance $0$). As $\gamma_2$ approaches a degenerate warping
(half-density hitting the boundary $\partial\mathcal S_+$, some $\psi_2 \to 0$ on a
set), $\theta \to \pi/2$ and the geodesic approaches the boundary of $\mathcal S_+$ —
the spherical analogue of pinching, now occurring only at the (closed) boundary, not
in the interior. This is why the *closed* sphere geometry tames pinching: degeneracy
is confined to a measure-zero boundary the geodesics merely approach. $\blacksquare$

---

← [Chapter 14: Why the $L^2$ metric fails](14_why_l2_fails.md) · [README](README.md) · → [Chapter 16: The square-root velocity transform](16_srvf_transform.md)


\newpage

# Chapter 16 — The Square-Root Velocity Transform

*Chapters 14–15 introduced the SRVF $q_f = \operatorname{sgn}(f')\sqrt{|f'|}$ and
showed that the Fisher–Rao distance is simply $\|q_f - q_g\|_{L^2}$. This chapter
makes the transform a complete, working tool. We prove it is a **bijection** between
curves (modulo additive constants) and the entire Hilbert space $L^2$, with an
explicit inverse $f(t) = f(0) + \int_0^t q\,|q|$; we pin down the exact function
spaces; and we draw the decisive consequence: under the SRVF, the curved,
warping-invariant Fisher–Rao geometry becomes the **flat geometry of $L^2$**, so that
**every tool of Part I — projection, orthonormal bases, operators, functional PCA —
applies verbatim to $q$, now measuring shape.** The SRVF is the linearizing chart of
elastic FDA, and this chapter is where the abstract becomes computational. We also
prove the exponent $\tfrac12$ is not a choice but is forced by the demand for
isometry — a second face of Čencov uniqueness.*

**Prerequisites.** [Chapter 14](14_why_l2_fails.md) (SRVF definition, the isometric
action $q_{f\circ\gamma} = (q_f\circ\gamma)\sqrt{\gamma'}$), [Chapter 15](15_fisher_rao_metric.md)
(Fisher–Rao $= \|q_f - q_g\|$, geodesics), [Chapter 5](05_lebesgue_lp.md) (absolutely
continuous functions, $L^1$/$L^2$), and all of Part I (the machinery that transfers).

> **The spine of the chapter.** The SRVF is a **bijection** $\mathcal F_0
> \leftrightarrow L^2$ with explicit inverse (Theorem 1.2), so it is an **isometry**
> of $(\mathcal F_0, d_{\mathrm{FR}})$ onto flat $L^2$ (Theorem 2.2) — whence **all of
> Part I transfers to shapes** (§3). The exponent $\tfrac12$ is **forced** by
> isometry (Theorem 6.1). Everything elastic is now ordinary Hilbert-space analysis
> on $q$.

---

## 0. Orientation

We have an invariant distance, $d_{\mathrm{FR}}(f,g) = \|q_f - q_g\|$, but a distance
alone is not a working theory. To do statistics we need to know that the
representation $f \mapsto q_f$ **loses nothing** (so we can move back and forth
between curves and their SRVFs), that the space of SRVFs is a familiar one (so we can
compute), and that the operations of Part I — averaging, projecting, decomposing —
make sense on $q$. This chapter establishes all three: the SRVF is a bijection onto
$L^2$, hence an isometry from the (nonlinear) shape geometry to (flat) $L^2$, and
through it the entire apparatus of Part I becomes available. The result is that
elastic FDA, despite its curved-geometry origins, reduces to *linear* Hilbert-space
analysis performed on square-root velocities — the computational heart of the
subject.

Throughout, $\mathcal F = \mathrm{AC}[0,1]$ is the space of **absolutely continuous**
functions $f:[0,1]\to\mathbb{R}$ (those with $f' \in L^1$ and $f(t) = f(0) + \int_0^t
f'$), and $\mathcal F_0 = \{f\in\mathcal F : f(0) = 0\}$.

---

## 1. The SRVF is a bijection, with explicit inverse

### Definition 1.1 (the SRVF map)
The **square-root velocity transform** is
$$
Q : \mathcal F \to L^2[0,1], \qquad Q(f) = q_f = \operatorname{sgn}(f')\sqrt{|f'|},
$$
with $q_f(t) = 0$ where $f'(t) = 0$. It is well defined into $L^2$ because $\|q_f\|^2
= \int_0^1 |q_f|^2 = \int_0^1 |f'| = \|f'\|_{L^1} < \infty$ for $f \in \mathrm{AC}$.

### Theorem 1.2 (bijection and inverse)
$Q$ restricted to $\mathcal F_0$ is a **bijection** $\mathcal F_0 \to L^2[0,1]$, with
inverse
$$
Q^{-1}(q)(t) = \int_0^t q(s)\,|q(s)|\,ds .
$$
On all of $\mathcal F$, $Q(f) = Q(g) \iff f - g$ is a constant; and $Q$ is **onto**
$L^2$ — every $q\in L^2$ is the SRVF of some curve.

*Proof.* *Inverse recovers $f'$:* for $q\in L^2$, set $f(t) = \int_0^t q|q|$. Since
$\int_0^1 |q\,|q||= \int_0^1 |q|^2 = \|q\|^2 < \infty$, the integrand $q|q|\in L^1$,
so $f\in\mathrm{AC}$ with $f(0)=0$ and $f' = q|q|$ a.e. (the Lebesgue fundamental
theorem, Ch. 5 Facts 4.7). Now $q|q| = \operatorname{sgn}
(q)|q|^2$, and $|q|^2 = |f'|$, $\operatorname{sgn}(q) = \operatorname{sgn}(f')$, so
$q_f = \operatorname{sgn}(f')\sqrt{|f'|} = \operatorname{sgn}(q)\sqrt{|q|^2} = q$.
Thus $Q(Q^{-1}(q)) = q$ — **onto**, and $Q^{-1}$ is a right inverse. *Injective on
$\mathcal F_0$:* if $Q(f) = Q(g)$ then $f' = q_f|q_f| = q_g|q_g| = g'$ a.e., so $f -
g$ is constant; with $f(0) = g(0) = 0$, $f = g$. On $\mathcal F$ the same shows
$Q(f) = Q(g) \iff f' = g' \iff f - g \equiv \text{const}$. $\blacksquare$

> **Reading (nothing is lost).** The SRVF is **invertible**: a curve and its
> square-root velocity carry exactly the same information, *except* the absolute
> vertical level $f(0)$, which $q$ discards (it depends only on $f'$). This is
> appropriate — level is a separate, scalar piece of amplitude, carried by a
> single number —
> and once $f(0)$ is specified (say $f(0)=0$, or carried alongside), the correspondence
> $f \leftrightarrow q$ is perfect. So we may compute entirely in $q$-space and
> translate back at will. The inverse $f(t) = \int_0^t q|q|$ is the formula that turns
> an "average SRVF" or a "principal-component SRVF" back into an honest curve — used
> constantly in Chapter 18.

> **Exercise 1.** Verify $Q^{-1}(q)' = q|q|$ and hence $Q(Q^{-1}(q)) = q$, and that
> $Q$ is injective on $\mathcal F_0$.
>
> **Exercise 2.** Reconstruct $f = Q^{-1}(q)$ for $q \equiv c$ (constant): show $f(t)
> = c|c|\,t$, a line of slope $c|c|$. What is the SRVF of a line $f(t) = bt$?

---

## 2. The function spaces, and the isometry to flat $L^2$

### Theorem 2.1 (the SRVF norm is total variation)
For $f\in\mathcal F$, $\|q_f\|_{L^2}^2 = \int_0^1 |f'| = $ the **total variation** of
$f$. Hence $q_f \in L^2 \iff f \in \mathrm{AC}$, and $Q$ maps $\mathcal F_0$ onto
*all* of $L^2$ (Theorem 1.2). The condition for membership is exactly absolute
continuity (no smoothness beyond $f'\in L^1$ is needed).

*Proof.* $\|q_f\|^2 = \int |q_f|^2 = \int |f'| = \mathrm{Var}(f)$; finiteness is
$f'\in L^1$, i.e. $f\in\mathrm{AC}$. Surjectivity is Theorem 1.2. $\blacksquare$

### Theorem 2.2 ($(\mathcal F_0, d_{\mathrm{FR}})$ is isometric to flat $L^2$)
Equip $\mathcal F_0$ with the Fisher–Rao distance $d_{\mathrm{FR}}(f,g) = \|q_f -
q_g\|_{L^2}$ (Chapter 15). Then $Q : (\mathcal F_0, d_{\mathrm{FR}}) \to (L^2,
\|\cdot\|)$ is a **bijective isometry**. Consequently $(\mathcal F_0, d_{\mathrm{FR}})$
is a **complete, separable** metric space, and Fisher–Rao geodesics are the
$Q$-preimages of straight lines in $L^2$.

*Proof.* $Q$ is a bijection (Theorem 1.2) and $d_{\mathrm{FR}}(f,g) = \|Q(f) -
Q(g)\|$ by definition, so $Q$ is a distance-preserving bijection — an isometry.
Completeness and separability transfer across isometries from $L^2$ (Chapters 4–5).
Geodesics: $Q$ carries the metric geometry of $\mathcal F_0$ to that of $L^2$, whose
geodesics are line segments (Chapter 15, Proposition 6.1). $\blacksquare$

> **Reading (the curved made flat).** This is the structural punchline. The shape
> geometry on curves is *curved* in the natural $f$-coordinates (Fisher–Rao is a
> nontrivial Riemannian metric, Chapter 15). But the SRVF is a **global isometry onto
> flat $L^2$** — it straightens the entire geometry at once. There is no residual
> curvature in $q$-space: $L^2$ is as flat as a space gets. (Contrast the warping
> subgroup, whose SRVFs are constrained to the unit *sphere* $\|q\|=1$ — there the
> geometry stays spherical. General curves have no norm constraint, $\|q_f\|^2 =
> \mathrm{Var}(f)$ free, so their $q$-space is the full flat $L^2$.) The price paid
> for flatness was the nonlinearity of $Q$ — exactly what circumvented Chapter 14's
> impossibility theorem. We now collect the dividend.

> **Exercise 3.** Compute $\|q_f\|^2 = \int|f'|$ for a monotone $f$ (e.g. $f(t)=t^2$)
> and for a peaked $f$ (e.g. $f(t) = \sin\pi t$), interpreting the SRVF norm as
> "total amount of motion."
>
> **Exercise 4.** Show $Q$ maps Fisher–Rao geodesics to straight-line segments
> $(1-\tau)q_f + \tau q_g$ in $L^2$, so morphing curves $=$ linear SRVF interpolation
> followed by $Q^{-1}$.
>
> **Exercise 5.** Deduce from the isometry (Theorem 2.2) that $(\mathcal F_0,
> d_{\mathrm{FR}})$ is complete and separable, licensing projection, KL, and fPCA on
> SRVFs.

---

## 3. The dividend: all of Part I transfers to shapes

Because $Q$ is an isometric bijection onto $L^2$, **every theorem of Part I holds in
$q$-space and pulls back to a statement about shapes.** This is the engine of
everything that follows.

| Part I tool | In $q$-space (via $Q$) | Elastic meaning |
|---|---|---|
| Distance, geodesics (Ch. 3, 15) | $\|q_f - q_g\|$; segments $(1-\tau)q_f + \tau q_g$ | warping-invariant shape distance; morphing |
| Projection theorem (Ch. 3) | nearest point in a closed set of SRVFs | best shape approximation; alignment (Ch. 17) |
| Orthonormal bases, Parseval (Ch. 4) | expand $q$ in a basis | finite coordinates for shapes |
| Covariance operator, spectral thm (Ch. 7, 9) | covariance of $q$, eigen-SRVFs | **elastic fPCA** (Ch. 18) |
| Karhunen–Loève (Ch. 10) | KL of the random SRVF $q_X$ | optimal shape coordinates |
| Mean (Ch. 9) | $\bar q = \frac1n\sum q_{f_i}$, then $Q^{-1}$ | elastic/Karcher mean (Ch. 18) |

### Proposition 3.1 (elastic statistics as $L^2$ statistics on SRVFs — preview)
Let $f_1,\dots,f_n \in \mathcal F_0$ with SRVFs $q_i = q_{f_i}$. The curve whose SRVF
is the $L^2$ mean $\bar q = \frac1n\sum_i q_i$,
$$
\bar f = Q^{-1}(\bar q), \qquad \bar f(t) = \int_0^t \bar q\,|\bar q| ,
$$
minimizes $\sum_i d_{\mathrm{FR}}(f, f_i)^2$ over $f\in\mathcal F_0$ — it is the
Fisher–Rao (Fréchet) mean *before* warping alignment. Likewise the eigen-decomposition
of the sample covariance of the $q_i$ gives the elastic principal components.

*Proof.* By the isometry (Theorem 2.2), $\sum_i d_{\mathrm{FR}}(f,f_i)^2 = \sum_i\|q_f
- q_i\|^2$, and the expansion
$$
\sum_i \|q - q_i\|^2 = n\,\|q - \bar q\|^2 + \sum_i \|q_i - \bar q\|^2
$$
(multiply out both sides; the cross terms cancel because $\sum_i (q_i - \bar q) =
0$) shows the unique minimizer over $q \in L^2$ is $\bar q$. Pulling back by
$Q^{-1}$ gives $\bar f$. The covariance
statement is the spectral theorem (Chapter 7) applied to the $q_i$. $\blacksquare$

> **Reading (elastic FDA = FDA on SRVFs).** Proposition 3.1 is Chapters 9–10
> transported through $Q$. The recipe for elastic statistics is now visible:
> **transform curves to SRVFs, do ordinary Hilbert-space statistics, transform
> back.** Mean curves, principal components, regression, classification — each is its
> Part II self, run on $q$ instead of $f$, and the results are automatically
> warping-invariant because the $q$-distance is. The *only* remaining subtlety is the
> warping **quotient**: Proposition 3.1 computes the mean over SRVFs *as given*, but
> two curves of the same shape have *different* SRVFs (related by the isometric action
> $q*\gamma$), so to compare shapes we must also optimize over warpings — the
> alignment of Chapter 17. With that one addition, elastic FDA is complete.

> **Exercise 6.** Outline **elastic fPCA**: from curves $f_i$, form SRVFs $q_i$,
> their mean $\bar q$ and sample covariance, and identify the eigen-SRVFs as principal
> components; describe the modes of variation $Q^{-1}(\bar q \pm c\sqrt{\hat\lambda_k}
> \hat e_k)$. (This is fPCA of Chapter 10 run on SRVFs, before the warping quotient.)

---

## 4. Worked computations

### Example 4.1 (SRVFs of basic curves)
- **Monotone** $f(t) = t^2$: $f' = 2t \ge 0$, so $q_f(t) = \sqrt{2t}$ (nonnegative,
  as for any increasing $f$).
- **Peaked** $f(t) = \sin\pi t$ (up then down): $f' = \pi\cos\pi t$, so $q_f(t) =
  \operatorname{sgn}(\cos\pi t)\sqrt{\pi|\cos\pi t|}$ — positive on $[0,\tfrac12)$,
  negative on $(\tfrac12,1]$, zero at the peak $t=\tfrac12$. The sign of $q$ encodes
  *direction of motion*; its magnitude encodes *speed*.
- **Affine** $f(t) = a + bt$: $f' = b$, so $q_f \equiv \operatorname{sgn}(b)\sqrt{|b|}$,
  a constant; the additive level $a$ is invisible to $q$. $\square$

### Example 4.2 (SRVF of a warping recovers the half-density)
For $\gamma\in\Gamma$ ($\gamma' > 0$), $q_\gamma = \operatorname{sgn}(\gamma')\sqrt
{|\gamma'|} = \sqrt{\gamma'} = \psi_\gamma$, the half-density of Chapter 13, with
$\|q_\gamma\|^2 = \int\gamma' = 1$. So **warpings are exactly the nonnegative,
unit-norm SRVFs** — the positive part of the unit sphere $\mathcal S_+$. This is why
warpings get a *spherical* geometry while general curves get the flat $L^2$: the
warping constraint $\gamma' > 0$, $\int\gamma' = 1$ is precisely $q \ge 0$, $\|q\| =
1$. $\square$

> **Reading (one transform, two geometries).** The SRVF unifies amplitude and phase
> under a single map. *General curves* $\to$ unconstrained $q \in L^2$ (flat). *Warpings*
> $\to$ nonnegative unit-norm $q \in \mathcal S_+$ (sphere). The amplitude analysis
> (Chapter 17, 18) lives in flat $L^2$; the phase analysis lives on the sphere; both
> are SRVF pictures, and they fit together because warping acts isometrically on both
> (Chapters 13–14). This is the structural elegance that makes the elastic framework
> a single theory rather than two glued-together methods.

> **Exercise 7.** Compute $q_f$ for $f(t) = t^2$, $f(t) = \sin\pi t$, and $f(t) = a +
> bt$; identify where $q_f$ changes sign and where it vanishes.
>
> **Exercise 8.** Show warpings are exactly the SRVFs with $q \ge 0$ and $\|q\| = 1$,
> and that $Q$ restricted to $\Gamma$ is the half-density map of Chapter 13.

---

## 5. What the SRVF sees: translation, scaling, and motion

### Proposition 5.1 (invariances and equivariances of the SRVF)
For $f\in\mathcal F$, constant $c$, and scale $a > 0$:
1. **Translation-invariant:** $q_{f+c} = q_f$;
2. **Scale-equivariant:** $q_{af} = \sqrt a\,q_f$ (vertical scaling becomes radial
   scaling in $q$-space);
3. **Norm $=$ motion:** $\|q_f\|^2 = \int_0^1|f'|$ is the total variation (cumulative
   absolute motion of the curve).

*Proof.* (1) $(f+c)' = f'$. (2) $(af)' = af'$, so $q_{af} = \operatorname{sgn}(af')
\sqrt{|af'|} = \sqrt a\,\operatorname{sgn}(f')\sqrt{|f'|} = \sqrt a\,q_f$ (as $a>0$).
(3) Theorem 2.1. $\blacksquare$

> **Reading (toward shape spaces).** The SRVF is automatically blind to vertical
> *translation* (level), reports vertical *scaling* as a radius, and measures total
> *motion* by its norm. To compare curves modulo scaling as well as warping (pure
> *shape*), one normalizes $\|q_f\| = 1$ — projecting onto the unit sphere — so that
> shape lives on the sphere modulo the warping action. This is the gateway to the
> shape spaces of curves in $\mathbb{R}^n$ (Chapter 19), where translation, scaling,
> rotation, and warping are all quotiented out and the SRVF (now vector-valued) maps
> shape to a sphere modulo a group. For scalar functions we usually keep scale (it is
> meaningful amplitude) and quotient only warping (Chapter 17). $\square$

---

## 6. Why the exponent is exactly one half

The square root is not one option among many. It is the *unique* power that makes
warping an isometry — a second, hands-on derivation of the Fisher–Rao uniqueness of
Chapter 15.

### Theorem 6.1 ($\tfrac12$ is forced by isometry)
Consider the generalized transform $q^{(a)}_f = \operatorname{sgn}(f')\,|f'|^a$ for a
power $a > 0$. The $L^2$ distance $\|q^{(a)}_f - q^{(a)}_g\|$ is warping-invariant
for all $f, g, \gamma$ **iff** $a = \tfrac12$.

*Proof.* Under warping, $q^{(a)}_{f\circ\gamma} = \operatorname{sgn}(f'\circ\gamma)
|f'\circ\gamma|^a (\gamma')^a = (q^{(a)}_f\circ\gamma)(\gamma')^a$. Then
$$
\|q^{(a)}_{f\circ\gamma}\|^2 = \int_0^1 |q^{(a)}_f(\gamma(t))|^2 (\gamma'(t))^{2a}\,dt
= \int_0^1 |q^{(a)}_f(s)|^2\,\big(\gamma'(\gamma^{-1}(s))\big)^{2a-1}\,ds
$$
by the substitution $s = \gamma(t)$. This equals $\|q^{(a)}_f\|^2$ for all $f$ and
all $\gamma$ **iff** the weight $(\gamma'\circ\gamma^{-1})^{2a-1} \equiv 1$ for all
$\gamma$ — a weight differing from $1$ on an interval is detected by a $q$
supported there, exactly as in Chapter 12, Proposition 4.1 — i.e. iff
$2a - 1 = 0$, i.e. $a = \tfrac12$. (The same computation on
differences $q^{(a)}_f - q^{(a)}_g$ gives invariance of the distance under the same
condition.) $\blacksquare$

> **Reading (uniqueness, twice).** The exponent $\tfrac12$ is exactly the value that
> makes the warping Jacobian $\gamma'$ cancel under change of variables — neither
> over- nor under-counting the time-stretch. Any other power leaves a residual factor
> $(\gamma')^{2a-1}$, breaking invariance. This is the concrete, computational shadow
> of Čencov's theorem (Chapter 15): there the Fisher–Rao metric was the unique
> invariant Riemannian metric; here its flattening transform has the unique invariant
> exponent. Two routes, one conclusion — **the square-root velocity transform is not
> a clever guess but the forced choice.** $\square$

> **Exercise 9.** Verify Proposition 5.1: $q_{f+c} = q_f$, $q_{af} = \sqrt a\,q_f$.
>
> **Exercise 10.** Prove Theorem 6.1: carry out the change of variables and show the
> invariance condition is $2a - 1 = 0$.

---

## 7. What we built, and the bridge to Chapter 17

We turned the Fisher–Rao geometry into a computational engine:

- the SRVF is a **bijection** $\mathcal F_0 \leftrightarrow L^2$ with explicit inverse
  $f(t) = \int_0^t q|q|$ (Theorem 1.2) — nothing is lost but the trivial vertical
  level;
- the **function spaces**: $f\in\mathrm{AC}$ iff $q_f\in L^2$, and $Q$ is onto all of
  $L^2$ (Theorem 2.1), so SRVFs fill the whole Hilbert space;
- $(\mathcal F_0, d_{\mathrm{FR}})$ is **isometric to flat $L^2$** (Theorem 2.2) — the
  curved invariant geometry straightened globally;
- the **dividend**: every Part I tool — projection, bases, operators, fPCA, means —
  transfers to shapes via $Q$, so elastic statistics is $L^2$ statistics on SRVFs
  (§3);
- **worked SRVFs**, including warpings as nonnegative unit-norm SRVFs (one transform,
  flat amplitude + spherical phase, §4–§5);
- and the proof that the exponent $\tfrac12$ is **forced** by isometry (Theorem 6.1) —
  Čencov uniqueness in computational form.

**One subtlety remains: the warping quotient.** The SRVF gives each curve *one* point
$q_f\in L^2$, and $\|q_f - q_g\|$ is invariant under warping *both* curves the same
way. But two curves of the *same shape, differently timed* have *different* SRVFs,
related by the isometric action $q*\gamma = (q\circ\gamma)\sqrt{\gamma'}$. To measure
the distance between *shapes* — orbits under this action — we must minimize over the
warping of one relative to the other:
$$
d_{\mathrm{amp}}(f,g) = \inf_{\gamma\in\Gamma} \big\|q_f - (q_g\circ\gamma)\sqrt{\gamma'}\big\| .
$$
Chapter 17 studies this quotient: because the action is by **isometries** (Chapter 14)
and its orbits are **closed** (unlike the $L^2$ orbits of Chapter 13), this infimum is
a **genuine metric with no pinching** — the **amplitude distance** — and the
optimizing $\gamma$ is the **phase**. We will compute the optimization by **dynamic
programming** over warpings, prove the amplitude/phase separation is well defined, and
establish the elastic distance as the proper metric on shapes. Then Chapter 18 does
statistics — Karcher means, elastic fPCA — using exactly the $Q$-transported machinery
of §3, now on aligned SRVFs. The square-root velocity transform has made the shapes of
curves into points of a Hilbert space; the rest is statistics.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** For $q\in L^2$, $f(t) = \int_0^t q|q|$ has $f' = q|q|$ a.e. (the
Lebesgue FTC, Ch. 5 Facts 4.7, for
the $L^1$ integrand $q|q|$, since $\int|q|q|| = \int|q|^2 < \infty$). Then $|f'| =
|q|^2$ and $\operatorname{sgn}(f') = \operatorname{sgn}(q)$, so $q_f = \operatorname
{sgn}(q)\sqrt{|q|^2} = q$. Thus $Q\circ Q^{-1} = \mathrm{id}$. Injectivity on
$\mathcal F_0$: $Q(f)=Q(g)\Rightarrow f'=g'\Rightarrow f-g$ const $\Rightarrow f=g$
(both vanish at $0$). $\blacksquare$

**Exercise 2.** $q\equiv c$: $f(t)=\int_0^t c|c|\,ds = c|c|\,t$, a line of slope
$c|c|$ (e.g. $c=2 \Rightarrow$ slope $4$). Conversely a line $f(t)=bt$ has $q_f=
\operatorname{sgn}(b)\sqrt{|b|}$; applying $Q^{-1}$ recovers slope $\operatorname{sgn}
(b)\sqrt{|b|}\cdot|\operatorname{sgn}(b)\sqrt{|b|}| = b$. Consistent. $\blacksquare$

**Exercise 3.** $\|q_f\|^2=\int_0^1|f'|$. For $f=t^2$: $\int_0^1 2t\,dt = 1$. For
$f=\sin\pi t$: $\int_0^1\pi|\cos\pi t|\,dt = \pi\cdot\tfrac{2}{\pi} = 2$ (the curve
goes up by $1$ then down by $1$, total motion $2$). The SRVF norm counts total
absolute motion, not net displacement (which is $0$ for $\sin\pi t$). $\blacksquare$

**Exercise 4.** *(Isometry maps geodesics to lines.)* $Q$ is a bijective isometry
$(\mathcal F_0,d_{\mathrm{FR}})\to(L^2,\|\cdot\|)$ (Theorem 2.2). A geodesic in $L^2$
between $q_f,q_g$ is the segment $q_\tau=(1-\tau)q_f+\tau q_g$ (flat space); its
$Q$-preimage $f_\tau=Q^{-1}(q_\tau)$ is a Fisher–Rao geodesic of length $\|q_f-q_g\|
=d_{\mathrm{FR}}(f,g)$. So morphing curves $=$ linear SRVF interpolation, then invert.
$\blacksquare$

**Exercise 5.** $(\mathcal F_0,d_{\mathrm{FR}})$ is isometric to $L^2$ (Theorem 2.2),
and isometries preserve completeness and separability. $L^2[0,1]$ is a complete
(Riesz–Fischer, Ch. 5) separable (Ch. 5) space, so $(\mathcal F_0,d_{\mathrm{FR}})$ is
too. (This is what licenses applying the projection theorem, KL expansion, etc. to
SRVFs.) $\blacksquare$

**Exercise 6.** *(Elastic fPCA outline.)* Given curves $f_1,\dots,f_n$, form SRVFs
$q_i=q_{f_i}$, the SRVF mean $\bar q=\tfrac1n\sum q_i$, and the sample covariance
operator $\widehat{\mathcal C}_n^q$ of the $q_i$; its eigenfunctions $\hat e_k\in L^2$
(eigen-SRVFs) and eigenvalues $\hat\lambda_k$ are the **elastic principal components**.
Each curve's elastic PC scores are $\langle q_i-\bar q,\hat e_k\rangle$, and modes of
variation are $Q^{-1}(\bar q\pm c\sqrt{\hat\lambda_k}\,\hat e_k)$. This is ordinary
fPCA (Ch. 10) run on SRVFs — *before* the warping quotient; Chapter 17–18 add
alignment so the analysis is on aligned shapes. $\blacksquare$

**Exercise 7.** $f=t^2$: $f'=2t\ge0$, $q_f=\sqrt{2t}$ (no sign change; vanishes at
$t=0$). $f=\sin\pi t$: $f'=\pi\cos\pi t$, $q_f=\operatorname{sgn}(\cos\pi t)\sqrt{\pi
|\cos\pi t|}$, $>0$ on $[0,\tfrac12)$, $=0$ at $\tfrac12$, $<0$ on $(\tfrac12,1]$.
$f=a+bt$: $f'=b$, $q_f=\operatorname{sgn}(b)\sqrt{|b|}$ constant, independent of $a$.
$\blacksquare$

**Exercise 8.** For $\gamma\in\Gamma$: $\gamma'>0$, so $q_\gamma=\sqrt{\gamma'}\ge0$
and $\|q_\gamma\|^2=\int\gamma'=1$. Conversely $q\ge0$, $\|q\|=1$ gives $f=\int_0^t
q^2$ with $f'=q^2>0$ a.e., $f(0)=0$, $f(1)=\int q^2=1$ — a warping; and $q_f=\sqrt
{q^2}=q$. So $\{$warpings$\}=\{q\ge0:\|q\|=1\}=\mathcal S_+$, and $Q|_\Gamma=$ the
half-density map. $\blacksquare$

**Exercise 9.** $q_{f+c}=\operatorname{sgn}((f+c)')\sqrt{|(f+c)'|}=\operatorname{sgn}
(f')\sqrt{|f'|}=q_f$. $q_{af}=\operatorname{sgn}(af')\sqrt{|af'|}$; for $a>0$,
$\operatorname{sgn}(af')=\operatorname{sgn}(f')$ and $\sqrt{|af'|}=\sqrt a\sqrt{|f'|}$,
so $q_{af}=\sqrt a\,q_f$. $\blacksquare$

**Exercise 10.** $q^{(a)}_{f\circ\gamma}=(q^{(a)}_f\circ\gamma)(\gamma')^a$, so
$\|q^{(a)}_{f\circ\gamma}\|^2=\int|q^{(a)}_f(\gamma(t))|^2(\gamma'(t))^{2a}\,dt$;
substitute $s=\gamma(t)$, $dt=ds/\gamma'(\gamma^{-1}(s))$: $=\int|q^{(a)}_f(s)|^2
(\gamma'(\gamma^{-1}(s)))^{2a-1}\,ds$. Equality with $\|q^{(a)}_f\|^2$ for all $f$,
$\gamma$ forces $(\gamma'\circ\gamma^{-1})^{2a-1}\equiv1$, i.e. $2a-1=0$, $a=\tfrac12$.
$\blacksquare$

---

← [Chapter 15: The Fisher–Rao metric](15_fisher_rao_metric.md) · [README](README.md) · → [Chapter 17: Amplitude & phase separation](17_amplitude_phase.md)


\newpage

# Chapter 17 — Amplitude and Phase Separation

*The square-root velocity transform (Chapter 16) gave each curve a point $q_f$ in
flat $L^2$, with a warping-invariant distance $\|q_f - q_g\|$. But two curves of the
**same shape, differently timed** have **different** SRVFs, related by the isometric
action $q*\gamma = (q\circ\gamma)\sqrt{\gamma'}$. To compare *shapes* we must
quotient by this action — and this chapter shows the quotient works perfectly,
because the action is by **isometries**. The **amplitude distance** $\inf_\gamma\|q_f
- q_g*\gamma\|$ is a genuine metric with **no pinching** (the orbits live on spheres
of fixed radius, bounded away from zero), the optimal warping is the **phase**, and
the separation of each curve into amplitude (aligned shape) and phase (warping) is
well defined. We then give the algorithm — **dynamic programming** — that computes
the optimal alignment globally, with no local minima. Chapter 12's wish list is, at
last, fulfilled.*

**Prerequisites.** [Chapter 12](12_registration_problem.md) (the wish list, pinching),
[Chapter 13](13_warping_group_actions.md) (orbits, quotient, $d_{\mathrm{amp}}$),
[Chapter 14](14_why_l2_fails.md)/[Chapter 16](16_srvf_transform.md) (the isometric
SRVF action $q*\gamma$, $\|q*\gamma\| = \|q\|$). Undergraduate algorithms (shortest
paths / dynamic programming) for §5.

> **The spine of the chapter.** The **amplitude distance** $d_a = \inf_\gamma\|q_f -
> q_g*\gamma\|$ is a genuine metric (Theorem 1.3), and the reason is one line: the
> action is by **isometries**, so every orbit sits on a sphere of radius $\|q_g\|$ and
> **cannot pinch to zero** (Theorem 1.2). Alignment is **projection onto the orbit**,
> existing (Theorem 2.1) and computed **globally by dynamic programming** (§5). Each
> curve splits, well-definedly, into **amplitude** (aligned, in flat $L^2$) and
> **phase** (a warping, on the sphere) — §3.

---

## 0. Orientation

Chapter 16 left one subtlety: the SRVF $q_f$ identifies a *parameterized* curve, but
shape is a curve *modulo re-timing*. The set of all re-timings of $f$ is the orbit
$$
[q_f] = \{q_f * \gamma : \gamma\in\Gamma\}, \qquad q*\gamma := (q\circ\gamma)\sqrt{\gamma'},
$$
and the shape of $f$ is this orbit. To measure distance between shapes we minimize
the $L^2$ distance over the orbit — and the whole point of the SRVF, established now,
is that this minimization is *well-posed* exactly where the analogous $L^2$
minimization on curves (Chapter 12) was catastrophic. The difference is a single
property: the action $q\mapsto q*\gamma$ **preserves the norm** (Chapter 14, Theorem
4.2), whereas $f\mapsto f\circ\gamma$ did not (Chapter 14, Proposition 1.2). From this
one fact the entire amplitude/phase theory follows.

---

## 1. The amplitude distance is a genuine metric

### Definition 1.1 (amplitude distance)
For curves $f, g$ (in $\mathcal F_0$, modulo constants), the **amplitude distance**
between their shapes is
$$
d_a(f, g) = \inf_{\gamma\in\Gamma}\big\|\,q_f - q_g*\gamma\,\big\|_{L^2}
= \inf_{\gamma\in\Gamma}\Big\|\,q_f - (q_g\circ\gamma)\sqrt{\gamma'}\,\Big\|_{L^2} .
$$
It depends only on the orbits $[q_f], [q_g]$ (Exercise 1), so it is a function on the
shape space $\mathcal F_0/\Gamma$.

The decisive property — the one $L^2$ lacked — is that orbits cannot collapse.

### Theorem 1.2 (no pinching: orbits lie on a sphere)
For every $g$ and every $\gamma\in\Gamma$, $\|q_g*\gamma\| = \|q_g\|$. Hence the
entire orbit $[q_g]$ lies on the sphere of radius $\|q_g\|$ in $L^2$, and
$$
d_a(0, g) = \inf_{\gamma}\|q_g*\gamma\| = \|q_g\| > 0 \quad\text{for } g \not\equiv \text{const}.
$$
**Pinching is impossible**: no warping can shrink a nonzero shape toward zero.

*Proof.* The action is an isometry (Chapter 14, Theorem 4.2): $\|q_g*\gamma\|^2 =
\int (q_g\circ\gamma)^2\gamma' = \int q_g^2 = \|q_g\|^2$ by change of variables. So
$[q_g] \subseteq \{q : \|q\| = \|q_g\|\}$, and $d_a(0,g) = \inf_\gamma\|q_g*\gamma\| =
\|q_g\|$, positive unless $q_g = 0$ (i.e. $g$ constant). $\blacksquare$

> **Reading (the wish list fulfilled).** Compare with Chapter 12, Theorem 4.3, where
> $\inf_\gamma\|f\circ\gamma\|_{L^2} = 0$ — any curve could be warped into nothing.
> Here $\inf_\gamma\|q_g*\gamma\| = \|q_g\|$ is *constant*: the orbit is trapped on a
> sphere and bounded away from the origin. This is exactly wish-list item 2 (Chapter
> 12, §6), and it holds for the single reason that the SRVF action is an **isometry**.
> The catastrophe of $L^2$ registration was that warping distorted length; the SRVF
> makes warping *rigid*, so length — and with it the shape's identity — is preserved
> under every re-timing. Everything below rests on this.

### Theorem 1.3 ($d_a$ is a metric on shape space)
$d_a$ is a metric on $\mathcal F_0/\Gamma$: it is symmetric, satisfies the triangle
inequality, and $d_a(f,g) = 0 \iff [q_f] = [q_g]$ (same shape), provided orbits are
closed (Theorem 2.1).

*Proof.* *Symmetry:* since $*\gamma^{-1}$ is an isometry and $(q_g*\gamma)*\gamma^{-1}
= q_g$,
$$
\|q_f - q_g*\gamma\| = \|(q_f - q_g*\gamma)*\gamma^{-1}\| = \|q_f*\gamma^{-1} - q_g\|,
$$
so $\inf_\gamma\|q_f - q_g*\gamma\| = \inf_\eta\|q_f*\eta - q_g\| = \inf_\eta\|q_g -
q_f*\eta\| = d_a(g,f)$. *Triangle:* given near-optimal $\gamma_1$ for $(f,g)$ and
$\gamma_2$ for $(g,h)$, the isometry gives $\|q_g*\gamma_1 - q_h*(\gamma_2\circ
\gamma_1)\| = \|(q_g - q_h*\gamma_2)*\gamma_1\| = \|q_g - q_h*\gamma_2\|$, so
$$
\|q_f - q_h*(\gamma_2\circ\gamma_1)\| \le \|q_f - q_g*\gamma_1\| + \|q_g - q_h*\gamma_2\|;
$$
taking infima yields $d_a(f,h) \le d_a(f,g) + d_a(g,h)$. *Definiteness:* $d_a(f,g) = 0$
means $q_f \in \overline{[q_g]}$; if orbits are closed (Theorem 2.1), $q_f \in [q_g]$,
i.e. same shape. (Non-negativity and $d_a(f,f) = 0$ are immediate.) $\blacksquare$

> **Reading (why isometry gives *all three* axioms).** Notice that **every** metric
> axiom used the isometry property: symmetry (move the warping to the other side),
> triangle (compose warpings without changing norm), definiteness (orbits on a sphere
> are closed, so the infimum-zero set is a single orbit). This is the precise sense in
> which "warping acts by isometries" (Chapter 13, Theorem 5.3) is the *one* hypothesis
> that makes elastic geometry work — and Chapter 14 proved it is unattainable on the
> values $f$ but automatic on the SRVFs $q_f$. The amplitude distance is the genuine
> metric on shapes that Chapter 12 wished for and $L^2$ could not provide.

### Example 1.4 (two amplitude distances, computed exactly)
*Same shape, different clocks.* Let $f(t) = t$ (so $q_f \equiv 1$) and let $g$ be
**any** smooth strictly increasing curve with $g(0) = 0$, $g(1) = 1$. Taking
$\gamma = g^{-1} \in \Gamma$ gives $g\circ\gamma = \gamma_{\mathrm{id}}$, so
$q_g * \gamma = \sqrt{(g\circ\gamma)'} \equiv 1 = q_f$ and $d_a(f, g) = 0$:
every such $g$ has the *same shape* as the ramp — the whole family is one orbit
(the orbit of the identity, Example 2.2 of Chapter 13), and its members differ
by phase alone. Aligning $g$ to the template $f$ extracts that phase exactly:
$\gamma_g^\star = g^{-1}$.

*Different shapes, no matter the clock.* Now let $h(t) = 2t$, so $q_h \equiv
\sqrt2$. For any $\gamma \in \Gamma$,
$$
\|q_f - q_h*\gamma\|^2 = \int_0^1 \big(1 - \sqrt2\,\sqrt{\gamma'}\big)^2
= 1 + 2 - 2\sqrt2\int_0^1\sqrt{\gamma'} \;\ge\; 3 - 2\sqrt2 ,
$$
since $\int_0^1\sqrt{\gamma'} \le \big(\int 1\big)^{1/2}\big(\int\gamma'
\big)^{1/2} = 1$ by Cauchy–Schwarz (Theorem 2.1 of Ch. 3), with equality iff
$\sqrt{\gamma'}$ is a.e. constant, i.e. $\gamma = \gamma_{\mathrm{id}}$. So
$d_a(f, h) = \sqrt{3 - 2\sqrt2} = \sqrt2 - 1 > 0$, attained with **no** warping
at all: the difference between the ramps of slope $1$ and $2$ is pure
amplitude, and no re-timing can reduce it. $\square$

> **Exercise 1 (\*necessary).** Show $d_a(f,g)$ depends only on the orbits $[q_f],[q_g]$ (warping
> either curve internally leaves $d_a$ unchanged), so it is well defined on shape
> space.
>
> **Exercise 2.** Prove the no-pinching identity $d_a(0,g) = \|q_g\|$ and contrast it
> explicitly with the $L^2$ pinching $\inf_\gamma\|f\circ\gamma\|_{L^2} = 0$ of
> Chapter 12.
>
> **Exercise 3.** Write out the triangle-inequality argument, identifying each use of
> the isometry property.

---

## 2. Alignment: existence of the optimal warping

The infimum defining $d_a$ is attained, and the optimizer is the registration.
The attainment rests on one imported analytic fact, which we state precisely.

**Fact (cited: compactness for the alignment problem).** *Identify each $\gamma
\in \overline\Gamma$ — the boundary-preserving, non-decreasing, absolutely
continuous maps of $[0,1]$, the closure of $\Gamma$ in which optimal warpings
live — with its half-density $\psi = \sqrt{\gamma'}$, a nonnegative element of
the closed unit ball of $L^2$. That set is weakly compact, and for SRVFs of
piecewise continuously differentiable curves $f, g$, the alignment functional
$\gamma \mapsto \|q_f - q_g * \gamma\|^2$ passes to weak limits along minimizing
sequences; consequently its infimum over $\overline\Gamma$ is attained, and the
$\overline\Gamma$-orbit of $q_g$ is closed in $L^2$. (For arbitrary $L^2$ SRVFs
attainment can genuinely fail — the reason $\overline\Gamma$, and some
regularity, is the right setting.) This analysis is standard in the elastic-FDA
literature — Srivastava & Klassen (2016), Ch. 4; Bruveris (2016) for sharp
attainment conditions — and it is the one imported analytic fact of Chapters
17–19: Theorem 4.2 and Proposition 5.1 of Chapter 19 lean on exactly this Fact.*

### Theorem 2.1 (existence of optimal alignment; closed orbits)
For curves $f, g$ with piecewise continuous derivatives (ample for every use in
this book; the Fact above records the general conditions), the infimum
$$
d_a(f,g) = \inf_{\gamma\in\overline\Gamma}\big\|q_f - q_g*\gamma\big\|
$$
is **attained** at some $\gamma^\star \in \overline\Gamma$, and the orbit
$[q_g]$ (under $\overline\Gamma$) is **closed** in $L^2$. The minimizer
$\gamma^\star$ is the **optimal warping** aligning $g$ to $f$.

*Proof.* We need to show attainment and closedness; two of the three
ingredients are in-book.

*(i) The action extends isometrically to $\overline\Gamma$.* For non-decreasing
absolutely continuous $\gamma$ preserving the endpoints, the substitution rule
(the regularity note of Ch. 13, Theorem 5.1) still gives
$\|q*\gamma\|^2 = \int_0^1 (q\circ\gamma)^2\,\gamma' = \int_0^1 q^2 = \|q\|^2$.

*(ii) The orbit sits on a sphere.* By (i), $[q_g] \subseteq \{q : \|q\| =
\|q_g\|\}$, exactly as in Theorem 1.2 — bounded and bounded away from $0$ for
nonconstant $g$.

*(iii) Attainment and closedness* are the cited Fact — the one imported step.
Its mechanism is worth naming: it is the extreme-value theorem of Chapter 1
(Theorem 7.7) transplanted to the **weak** topology, where the unit ball regains
the compactness it lost in norm (Riesz's theorem, Ch. 2) — the same trade that
powers existence proofs throughout modern analysis. $\blacksquare$

> **Reading (alignment is projection onto the orbit).** Theorem 2.1 realizes the
> "alignment as projection" idea of Chapter 13, §4: $\gamma^\star$ is the warping
> whose image $q_g*\gamma^\star$ is the point of the orbit $[q_g]$ **closest to**
> $q_f$ — the orthogonal-projection picture of Chapter 3, now onto a (closed,
> non-convex) orbit rather than a subspace. Closedness, which $L^2$ orbits lacked
> (Chapter 13, Proposition 3.3), is restored because the orbit lives on a sphere
> under the isometric action. The minimizer exists; §5 computes it. Generically (no
> flat stretches, Chapter 13, Proposition 2.4) it is unique, so the registration is
> well defined.

> **Exercise 4.** Show alignment is projection onto the orbit: $d_a(f,g) =
> \operatorname{dist}(q_f, [q_g])$ and the aligned SRVF $q_g*\gamma^\star$ is the point
> of the closed orbit $[q_g]$ nearest to $q_f$.

---

## 3. The amplitude–phase decomposition

With a template $\mu$ (in practice the elastic mean, Chapter 18), every curve splits
cleanly.

### Definition 3.1 (amplitude and phase of a curve)
Given a template $\mu$, align $f$ to $\mu$:
$$
\gamma_f^\star = \arg\min_{\gamma\in\overline\Gamma}\big\|q_\mu - q_f*\gamma\big\| .
$$
The **phase** of $f$ is the warping $\gamma_f^\star$; the **amplitude** of $f$ is the
**aligned curve** $\tilde f = f\circ\gamma_f^\star$ (with aligned SRVF $q_f*\gamma_f
^\star$). A minimizer exists by Theorem 2.1; we assume throughout the generic case
in which it is unique (no flat stretches; see the Reading after Theorem 2.1 above
and Proposition 2.4 of Chapter 13), so that "the" phase is well defined.

### Proposition 3.2 (the amplitude is a shape invariant)
The amplitude $\tilde f$ depends only on the **shape** of $f$ (its orbit), not on the
particular parameterization: if $f$ is re-timed to $f\circ\beta$ ($\beta\in\Gamma$),
its aligned amplitude is unchanged, $\widetilde{f\circ\beta} = \tilde f$, while its
phase composes, $\gamma_{f\circ\beta}^\star = \beta^{-1}\circ\gamma_f^\star$.

*Proof.* Aligning $f\circ\beta$ minimizes $\|q_\mu - q_{f\circ\beta}*\gamma\| = \|q_\mu
- q_f*(\beta\circ\gamma)\|$ (the action composes), so the optimal $\gamma$ for
$f\circ\beta$ is $\beta^{-1}\circ\gamma_f^\star$, giving aligned curve $(f\circ\beta)
\circ(\beta^{-1}\circ\gamma_f^\star) = f\circ\gamma_f^\star = \tilde f$. $\blacksquare$

> **Reading (the separation achieved).** Proposition 3.2 is the theorem the whole book
> has been driving toward. The data $\{f_i\}$ split into:
> - **amplitude data** $\{\tilde f_i\}$ — the aligned curves, all on the same time
>   frame as $\mu$, carrying *shape* variation (how tall, how sharp the spurt) — and
>   these are **shape invariants**, independent of the original timing;
> - **phase data** $\{\gamma_i^\star\}$ — the warpings, carrying *timing* variation
>   (spurt earlier or later).
>
> The amplitude lives in **flat $L^2$** (SRVF space, Chapter 16), the phase on the
> **sphere** $\mathcal S_+$ (half-densities, Chapters 13, 15). Two clean geometries
> for two distinct kinds of variation. For the growth curves of the Prologue: after
> alignment, the mean shows **one crisp spurt** (not two blurred bumps), amplitude PCA
> quantifies *how big* spurts are, and phase PCA quantifies *when* they occur — the
> scientific questions, now answerable separately. This is what "doing statistics on
> the shapes of curves" means, and it is now rigorous and computable.

> **Exercise 5.** Prove Proposition 3.2: re-timing $f\mapsto f\circ\beta$ leaves the
> aligned amplitude $\tilde f$ unchanged and composes the phase by $\beta^{-1}$.
>
> **Exercise 6.** Show the decomposition is invertible: from amplitude $\tilde f$ and
> phase $\gamma_f^\star$ recover $f = \tilde f\circ(\gamma_f^\star)^{-1}$.

---

## 4. The geometry of the split: amplitude flat, phase spherical

The two pieces inhabit the two geometries the SRVF produced (Chapter 16).

### The amplitude space
The aligned SRVFs $q_{\tilde f_i} = q_{f_i}*\gamma_i^\star$ are unconstrained points of
**flat $L^2$** (their norms $\|q_{\tilde f_i}\| = \|q_{f_i}\|$ vary). The amplitude
distance between two shapes is the post-alignment residual $\|q_{\tilde f} - q_{\tilde
g}\|$. Statistics here is ordinary Hilbert-space statistics (Chapter 16, §3): means,
fPCA, regression — all in $L^2$, now on aligned shapes.

### The phase space
The warpings $\gamma_i^\star$ map to half-densities $\psi_i = \sqrt{(\gamma_i^\star)'}$
on the **unit sphere** $\mathcal S_+$ (Chapter 13), with the Fisher–Rao phase distance
$\arccos\langle\psi_i,\psi_j\rangle$ (Chapter 15). Statistics here is statistics on a
sphere — done in the **tangent space at the identity** $\psi\equiv1$ (the "north
pole"), via the inverse exponential map, so that linear methods apply to the
tangent-space images (Chapter 18). The phase distance from the identity, $d_{\mathrm
{FR}}(\gamma_{\mathrm{id}}, \gamma_i^\star) = \arccos\int\sqrt{(\gamma_i^\star)'}$,
measures how much re-timing each curve needed.

> **Reading (one transform, two statistics).** The elegance of the elastic framework
> is that a single object — the SRVF — produces both geometries and links them: the
> amplitude is the SRVF after alignment (flat), the phase is the aligning warping's
> half-density (spherical). Amplitude variation and phase variation, conflated and
> corrupted by the $L^2$ analysis of Part II (blurred mean, inflated PCA), are now
> **disentangled into two separate, well-posed analyses**, each in its natural
> geometry. Chapter 18 carries out both.

> **Exercise 7.** Express the "amount of warping" each curve needs as the phase cost
> $d_{\mathrm{FR}}(\gamma_{\mathrm{id}}, \gamma_i^\star) = \arccos\int\sqrt{(\gamma_i
> ^\star)'}$, and explain why it is $0$ iff $\gamma_i^\star = \gamma_{\mathrm{id}}$ (no
> re-timing needed).

---

## 5. Computing the alignment by dynamic programming

The optimization $\min_\gamma\|q_f - q_g*\gamma\|^2$ is over the infinite-dimensional
$\overline\Gamma$, but it has a structure — **additivity over the domain** — that
makes it a shortest-path problem, solvable exactly.

### The additive structure
Expanding,
$$
\|q_f - q_g*\gamma\|^2 = \int_0^1 \Big(q_f(t) - q_g(\gamma(t))\sqrt{\gamma'(t)}\Big)^2 dt ,
$$
an integral over $t$. For any partition $0 = t_0 < t_1 < \cdots < t_N = 1$, the
integral **splits as a sum** over subintervals, and on each subinterval the cost
depends only on the values of $\gamma$ at the endpoints (the local segment of the
warping). This additivity is exactly the structure dynamic programming exploits.

### Algorithm 5.1 (dynamic programming for elastic alignment)
Discretize the domain of $f$ as $\{s_i\}_{i=0}^N$ and of $g$ as $\{t_j\}_{j=0}^N$. A
warping is a **monotone path** on the grid from $(0,0)$ to $(N,N)$; the node $(i,j)$
means "$\gamma$ maps $s_i$ to $t_j$." Define the cumulative cost $E(i,j) = $ minimal
alignment cost of $f|_{[0,s_i]}$ to $g|_{[0,t_j]}$. Then
$$
E(i,j) = \min_{(i',j')\,\to\,(i,j)} \Big[\, E(i',j') + c\big((i',j')\to(i,j)\big)\Big],
$$
where the minimum is over allowed predecessor edges (monotone, bounded slope) and the
**local cost** $c$ is the integral of $(q_f - q_g\circ\gamma_{\mathrm{lin}}\sqrt{\gamma
'_{\mathrm{lin}}})^2$ over the segment, with $\gamma$ linear (constant slope) between
the nodes. The answer is $d_a(f,g)^2 = E(N,N)$, and back-tracking the optimal
predecessors recovers $\gamma^\star$.

*Correctness.* By additivity, the total cost of any warping path is the sum of its
edge costs, so the minimal-cost path is found by the Bellman recursion; this is the
exact global optimum over piecewise-linear warpings on the grid. That these grid
optima converge to the true optimum as the grid refines is a consistency fact we
cite from the same literature as §2's Fact. Complexity is $O(N^2)$ nodes times a
bounded number of predecessor edges. $\blacksquare$

> **Reading (global optimum, no local minima).** Dynamic programming finds the
> **global** optimal alignment — a decisive advantage. Gradient descent directly on
> the warping $\gamma$ (e.g. parameterizing $\sqrt{\gamma'}$ and moving on the sphere)
> is prone to **local minima**, because the alignment objective is non-convex in
> $\gamma$. The DP formulation sidesteps this entirely: by exploiting additivity over
> the domain, it solves the non-convex problem *exactly* (to grid resolution) in
> polynomial time. This is why the SRVF + DP combination is the standard
> computational method in elastic FDA — the geometry (SRVF) makes the distance
> invariant, and the algorithm (DP) makes the alignment tractable and globally
> optimal. The same recursion underlies dynamic time warping, but here it minimizes a
> *proper metric* (the amplitude distance), so the result is a registration with
> mathematical meaning, not just a heuristic match.

> **Exercise 8.** Show the alignment objective $\|q_f - q_g*\gamma\|^2$ is **additive**
> over any partition of $[0,1]$ — the property that makes dynamic programming
> applicable.
>
> **Exercise 9.** Hand-align a simple pair: $f$ a bump centered at $\tfrac12$ and $g$
> the same bump centered at $\tfrac12 + \delta$; describe the optimal warping
> $\gamma^\star$ (it shifts the bump back into alignment) and argue $d_a(f,g)$ is
> small (pure phase difference).
>
> **Exercise 10.** Explain why DP finds the global optimum while gradient descent on
> $\gamma$ may not — relate to the non-convexity of the objective in $\gamma$ versus
> the additivity exploited by DP.

---

## 6. What we built, and the bridge to Chapter 18

We made the warping quotient a working theory:

- the **amplitude distance** $d_a(f,g) = \inf_\gamma\|q_f - q_g*\gamma\|$, a **genuine
  metric** on shapes (Theorem 1.3), with **no pinching** because the isometric action
  traps orbits on spheres (Theorem 1.2) — Chapter 12's wish list fulfilled;
- **existence of the optimal warping** (Theorem 2.1): alignment is projection onto a
  closed orbit, the minimizer is the phase;
- the **amplitude/phase decomposition** (Definition 3.1), with the amplitude a **shape
  invariant** (Proposition 3.2) — disentangling the two kinds of variation that Part
  II conflated;
- the **two geometries**: amplitude in flat $L^2$, phase on the sphere $\mathcal S_+$
  (§4);
- the **dynamic-programming algorithm** computing the **global** optimal alignment
  (§5), tractable and free of local minima.

**Now we do statistics.** Chapter 18 carries out inference in each geometry. The
**elastic (Karcher/Fréchet) mean** minimizes $\sum_i d_a(\mu, f_i)^2$ — computed by
the iterative scheme: align all curves to a current template, average the aligned
SRVFs in flat $L^2$, invert, repeat — and, unlike the cross-sectional mean (Chapter
12), it preserves shape (one crisp spurt). **Elastic functional PCA** runs the
Karhunen–Loève machinery (Chapter 10) on the aligned SRVFs for **amplitude
components**, and on the tangent-space images of the warpings for **phase components**
— two separate PCAs, each in its proper geometry, together explaining the variability
that a single $L^2$ PCA could only blur. Chapter 19 then lifts everything from scalar
functions to **curves and shapes in $\mathbb{R}^n$**, where the SRVF becomes
vector-valued and additional groups (rotation, scaling) join the quotient. With the
amplitude distance as the ruler and the SRVF-plus-DP as the engine, statistics on the
shapes of curves is now ordinary statistics in disguise — the promise of the Prologue,
delivered.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** Replacing $g$ by $g\circ\beta$ replaces $q_g$ by $q_g*\beta$, and
$\inf_\gamma\|q_f - (q_g*\beta)*\gamma\| = \inf_\gamma\|q_f - q_g*(\beta\circ\gamma)\|
= \inf_\eta\|q_f - q_g*\eta\|$ (as $\beta\circ\gamma$ ranges over $\Gamma$). Similarly
re-timing $f$ uses the isometry to move the warping (as in symmetry). So $d_a$ depends
only on the orbits. $\blacksquare$

**Exercise 2.** $\|q_g*\gamma\|^2 = \int(q_g\circ\gamma)^2\gamma' = \int q_g^2 =
\|q_g\|^2$ (change of variables), so $d_a(0,g) = \inf_\gamma\|q_g*\gamma\| = \|q_g\|$,
which is $> 0$ for non-constant $g$. Contrast: in $L^2$ on the *curves*, $\inf_\gamma
\|f\circ\gamma\| = 0$ (Chapter 12, Theorem 4.3) because $f\mapsto f\circ\gamma$ is
**not** an isometry — the norm could be driven to $0$. The SRVF's isometry is exactly
what forbids this. $\blacksquare$

**Exercise 3.** For near-optimal $\gamma_1$ (for $f,g$) and $\gamma_2$ (for $g,h$):
$\|q_f - q_h*(\gamma_2\circ\gamma_1)\| \le \|q_f - q_g*\gamma_1\| + \|q_g*\gamma_1 -
q_h*(\gamma_2\circ\gamma_1)\|$. The second term $= \|(q_g - q_h*\gamma_2)*\gamma_1\| =
\|q_g - q_h*\gamma_2\|$ **by the isometry** of $*\gamma_1$. So the right side $\to
d_a(f,g) + d_a(g,h)$, and $\inf$ over the composite warping gives $d_a(f,h) \le d_a(f,g)
+ d_a(g,h)$. The isometry was used to collapse the middle term. $\blacksquare$

**Exercise 4.** By definition $d_a(f,g) = \inf_{\gamma}\|q_f - q_g*\gamma\| =
\inf_{p\in[q_g]}\|q_f - p\| = \operatorname{dist}(q_f, [q_g])$, the distance from $q_f$
to the orbit. By Theorem 2.1 the infimum is attained at $\gamma^\star$, so $q_g*
\gamma^\star$ is the point of the closed orbit $[q_g]$ nearest $q_f$ — the orthogonal-
projection picture of Chapter 3 onto a closed (non-convex) orbit. $\blacksquare$

**Exercise 5.** Aligning $f\circ\beta$: $\arg\min_\gamma\|q_\mu - q_{f\circ\beta}*\gamma
\| = \arg\min_\gamma\|q_\mu - q_f*(\beta\circ\gamma)\|$. Substituting $\eta = \beta
\circ\gamma$, the optimal $\eta$ is $\gamma_f^\star$ (the optimum for $f$), so the
optimal $\gamma$ for $f\circ\beta$ is $\beta^{-1}\circ\gamma_f^\star$. The aligned
curve is $(f\circ\beta)\circ(\beta^{-1}\circ\gamma_f^\star) = f\circ\gamma_f^\star =
\tilde f$, unchanged; the phase composes by $\beta^{-1}$. $\blacksquare$

**Exercise 6.** From the definition $\tilde f = f\circ\gamma_f^\star$ with $\gamma_f
^\star\in\overline\Gamma$ invertible (generically), compose with the inverse: $\tilde f
\circ(\gamma_f^\star)^{-1} = f\circ\gamma_f^\star\circ(\gamma_f^\star)^{-1} = f$. So the
amplitude $\tilde f$ and phase $\gamma_f^\star$ together reconstruct the original $f$ —
the decomposition is lossless (up to the degenerate case of non-invertible optimal
warpings, handled by the closure $\overline\Gamma$). $\blacksquare$

**Exercise 7.** The phase cost is the Fisher–Rao distance of $\gamma_i^\star$ from the
identity: $d_{\mathrm{FR}}(\gamma_{\mathrm{id}}, \gamma_i^\star) = \arccos\langle 1,
\psi_i\rangle = \arccos\int_0^1\sqrt{(\gamma_i^\star)'}\,dt$ (Chapter 15, with $\psi_i
= \sqrt{(\gamma_i^\star)'}$, $\psi_{\mathrm{id}}\equiv1$). It is $0$ iff $\langle1,
\psi_i\rangle = 1 = \|1\|\|\psi_i\|$, i.e. (Cauchy–Schwarz equality) $\psi_i\equiv1$,
i.e. $\gamma_i^\star = \gamma_{\mathrm{id}}$ — no re-timing needed. $\blacksquare$

**Exercise 8.** $\|q_f - q_g*\gamma\|^2 = \int_0^1 (q_f - (q_g\circ\gamma)\sqrt{\gamma
'})^2\,dt = \sum_{k=1}^N \int_{t_{k-1}}^{t_k}(\cdots)^2\,dt$ by additivity of the
integral over a partition. Each summand depends only on $\gamma$ restricted to
$[t_{k-1},t_k]$ (through $\gamma$ and $\gamma'$ there), so the total cost is a sum of
local costs — the additive structure DP requires. $\blacksquare$

**Exercise 9.** With $g$ a copy of $f$'s bump shifted by $\delta$, the optimal warping
$\gamma^\star$ re-times $g$ to slide the bump back to $\tfrac12$, i.e. $\gamma^\star
\approx$ the shift undoing $\delta$ (a warping near the identity for small $\delta$).
After alignment $q_g*\gamma^\star \approx q_f$, so $d_a(f,g) = \|q_f - q_g*\gamma^\star
\| \approx 0$: the curves are the *same shape*, differing only in phase, and the
amplitude distance correctly reports $\approx 0$ (whereas the unregistered $L^2$
distance $\|f - g\|$ would be large). $\blacksquare$

**Exercise 10.** The objective $\gamma\mapsto\|q_f - q_g*\gamma\|^2$ is **non-convex** in
$\gamma$ (the orbit is a curved, non-convex subset of $L^2$), so gradient descent can
stall at a local minimum or saddle. Dynamic programming instead exploits **additivity
over the domain**: the global optimum decomposes into optimal sub-alignments, found by
the Bellman recursion, which provably returns the global minimum over the (discretized)
warping paths — no local-minimum trap. Convexity is not needed; additive/optimal-
substructure is. $\blacksquare$

---

← [Chapter 16: The square-root velocity transform](16_srvf_transform.md) · [README](README.md) · → [Chapter 18: Statistics in the elastic framework](18_elastic_statistics.md)


\newpage

# Chapter 18 — Statistics in the Elastic Framework

*Everything is now in place to do statistics on the shapes of curves. Chapter 17 gave
us the amplitude metric (flat $L^2$ on aligned SRVFs) and the phase metric (the
sphere of half-densities), and a well-defined split of each curve into amplitude and
phase. This chapter carries out inference in each geometry. The **elastic mean** is
the Fréchet mean under the amplitude distance, computed by an **align–average–invert**
iteration — and, unlike the cross-sectional mean of Part II, it preserves shape (one
crisp feature, not two blurred bumps). **Amplitude PCA** is ordinary functional PCA
(Chapter 10) on the aligned SRVFs, in flat $L^2$. **Phase PCA** is PCA on the
warpings, which live on a sphere, so it is done in the tangent space via the
exponential and logarithm maps — principal geodesic analysis. Together they
disentangle the size-and-shape variation from the timing variation, answering the
scientific questions Part II could only blur. The growth-curve example, carried since
the Prologue, reaches its resolution here.*

**Prerequisites.** [Chapter 10](10_karhunen_loeve_fpca.md) (fPCA, Karhunen–Loève),
[Chapter 13](13_warping_group_actions.md)/[Chapter 15](15_fisher_rao_metric.md) (the
half-density sphere, Fisher–Rao geodesics), [Chapter 16](16_srvf_transform.md) (SRVF
bijection, $Q^{-1}$), [Chapter 17](17_amplitude_phase.md) (amplitude distance,
alignment, the amplitude/phase split). Undergraduate multivariable calculus (tangent
spaces, the idea of a geodesic).

> **The spine of the chapter.** The **elastic mean** (Definition 1.1) is computed by
> **align–average–invert** (Algorithm 1.3), which decreases the Fréchet objective
> each step (Theorem 1.4) and preserves shape. **Amplitude PCA** (§2) is Chapter 10
> on aligned SRVFs — flat. **Phase PCA** (§3) is Chapter 10 on the **tangent space**
> of the sphere via the **exp/log maps** (Theorem 3.1). Curves $\to$ (amplitude
> scores, phase scores): a complete generative model (§5).

---

## 0. Orientation

Statistics needs a mean and a notion of variation. In Part II both were taken in the
$L^2$ geometry, and Chapter 12 showed both are corrupted by phase variation: the mean
blurs, the PCA spectrum inflates. The elastic framework fixes this by working in the
right geometries — but those geometries differ for the two pieces. **Amplitude** lives
in flat $L^2$ (SRVF space, Chapter 16), so amplitude statistics is *linear*: means are
averages, PCA is eigen-decomposition, exactly Chapter 10. **Phase** lives on a *sphere*
(half-densities, Chapter 13), so phase statistics is *intrinsic Riemannian* statistics:
the mean is a Fréchet mean on the sphere, and PCA is done after flattening the sphere
to its tangent space. This chapter develops both, then combines them.

Throughout, $f_1,\dots,f_n$ are observed curves with SRVFs $q_i = q_{f_i}$, and
$\gamma_i^\star$ are the warpings aligning them to a template (Chapter 17).

---

## 1. The elastic mean

### Definition 1.1 (elastic / Karcher–Fréchet mean)
The **elastic mean** of curves $f_1,\dots,f_n$ is a minimizer of the sum of squared
amplitude distances,
$$
\mu = \arg\min_{f}\ \sum_{i=1}^n d_a(f, f_i)^2 = \arg\min_{f}\ \sum_{i=1}^n \inf_{\gamma_i}\big\|q_f - q_i*\gamma_i\big\|^2 .
$$
A local minimizer is a **Karcher mean**; the global one a **Fréchet mean**.

The key is that for *fixed* alignments the inner problem is linear (flat $L^2$), so the
mean has a closed form, and alternating between aligning and averaging solves it.

### Proposition 1.2 (mean of aligned SRVFs is the $L^2$ average)
For fixed warpings $\gamma_i$, the curve minimizing $\sum_i\|q_f - q_i*\gamma_i\|^2$
over $f$ has SRVF the arithmetic mean of the aligned SRVFs,
$$
\bar q = \frac1n\sum_{i=1}^n q_i*\gamma_i, \qquad \mu = Q^{-1}(\bar q) .
$$

*Proof.* In flat $L^2$, $\sum_i\|q - q_i*\gamma_i\|^2$ is minimized over $q$ by the
average $\bar q$ — the bias–variance expansion $\sum_i\|q - p_i\|^2 = n\|q - \bar
p\|^2 + \sum_i\|p_i - \bar p\|^2$ proved in Proposition 3.1 of Chapter 16 — and
$Q^{-1}$ inverts the SRVF (Theorem 1.2 of Chapter 16). $\blacksquare$

### Algorithm 1.3 (align–average–invert)
1. Initialize a template $\mu$ (e.g. $Q^{-1}$ of the average of the raw $q_i$, or a
   medioid curve).
2. **Align:** for each $i$, find $\gamma_i^\star = \arg\min_\gamma\|q_\mu - q_i*\gamma\|$
   by dynamic programming (Chapter 17, Algorithm 5.1); set the aligned SRVF $q_i^\star =
   q_i*\gamma_i^\star$.
3. **Average:** $\bar q = \frac1n\sum_i q_i^\star$.
4. **Invert and update:** $\mu \leftarrow Q^{-1}(\bar q)$.
5. Repeat steps 2–4 until convergence; **center the phases** so their mean is the
   identity (§3), removing the gauge freedom.

### Theorem 1.4 (monotone decrease and convergence)
Each pass of Algorithm 1.3 does not increase the Fréchet objective $F(\mu) = \sum_i
d_a(\mu, f_i)^2$, which is bounded below by $0$; hence the objective values converge,
and any limit point of the iteration is a fixed point of align–average–invert — a
Karcher mean.

*Proof.* Step 2 (re-aligning to the current $\mu$) can only *decrease* each $\inf_\gamma
\|q_\mu - q_i*\gamma\|^2$ relative to the previous alignment, so $F$ does not increase.
Steps 3–4 replace $\mu$ by the exact $L^2$-minimizer for the current alignments
(Proposition 1.2), again not increasing $F$. A monotone sequence bounded below
converges, so the objective values converge; at any limit point neither re-alignment
nor re-averaging can improve $F$, which is the stationarity defining a Karcher mean.
$\blacksquare$

> **Reading (the mean that keeps its shape).** Algorithm 1.3 is the elastic answer to
> the blurred-mean catastrophe of Chapter 12. Because the curves are *aligned before
> averaging*, their shared feature — the growth spurt, the spectral peak — lines up and
> reinforces, producing a template with **one crisp feature** rather than the smeared
> double bump of the cross-sectional mean (Chapter 12, Proposition 5.1). Formally, the
> elastic mean is the Fréchet mean under the *warping-invariant* amplitude metric, so
> it is a property of the *shapes*, not of an arbitrary common time frame. The
> align–average–invert loop is the workhorse of elastic FDA — gradient descent on the
> Fréchet functional, made concrete by the SRVF (averaging is linear) and DP (alignment
> is global). It is to elastic statistics what the sample mean is to ordinary
> statistics.

> **Exercise 1.** Prove Proposition 1.2: for fixed alignments the elastic mean's SRVF is
> the arithmetic mean $\bar q$ of the aligned SRVFs.
>
> **Exercise 2.** Show each step of Algorithm 1.3 does not increase the Fréchet
> objective, and conclude convergence to a Karcher mean.
>
> **Exercise 3.** For a pure shift family $\{g(\cdot - \tau_i)\}$, argue the elastic mean
> is (a re-timing of) the template $g$ — a single bump — whereas the cross-sectional
> mean is the blurred $g * p$ (Chapter 12). The elastic mean recovers the shape; the
> cross-sectional mean destroys it.

---

## 2. Amplitude PCA

After alignment to the elastic mean, the aligned SRVFs $q_i^\star = q_i*\gamma_i^\star$
are points of flat $L^2$. Amplitude variation is the variation among them, analyzed by
ordinary functional PCA (Chapter 10) — *verbatim*, because the geometry is flat.

### Procedure 2.1 (amplitude PCA)
1. Center: $\bar q = \frac1n\sum_i q_i^\star$, residuals $r_i = q_i^\star - \bar q$.
2. Sample covariance operator $\widehat{\mathcal C}^{\mathrm{amp}} = \frac1n\sum_i
   \langle r_i, \cdot\rangle r_i$ on $L^2$; eigen-decompose: eigen-SRVFs $e_k$,
   amplitude eigenvalues $\lambda_k^{\mathrm{amp}}$ (Chapter 7, 10).
3. **Amplitude scores** $a_{ik} = \langle r_i, e_k\rangle$; **modes of variation** as
   curves $Q^{-1}(\bar q \pm c\sqrt{\lambda_k^{\mathrm{amp}}}\,e_k)$.

### Proposition 2.2 (amplitude PCA inherits all of Chapter 10)
Amplitude PCA is functional PCA on the aligned SRVFs: the eigen-SRVFs are the optimal
orthonormal basis for the aligned shapes (Chapter 10, Theorem 2.1), the truncation
error is $\sum_{k>K}\lambda_k^{\mathrm{amp}}$, the scores are uncorrelated, and (under
the i.i.d. model) the empirical version is consistent (Chapter 10, Theorem 4.2).

*Proof.* The aligned SRVFs live in flat $L^2$ (Chapter 16), so every theorem of Chapter
10 applies with $q_i^\star$ in place of $X_i$. $\blacksquare$

> **Reading (shape variation, cleanly).** Amplitude PCA captures *how the aligned shapes
> differ* — for growth curves, the **intensity** of the spurt (a tall vs. short spurt),
> the **sharpness** of features, overall **size**. Crucially, because the curves are
> aligned first, these components are **not contaminated by timing**: the spectrum is
> not inflated by phase (contrast Chapter 10, §7), so a few amplitude components
> genuinely suffice. The modes of variation $Q^{-1}(\bar q \pm c\sqrt{\lambda_k}e_k)$ are
> honest curves (via $Q^{-1}$), interpretable as "the mean shape, made taller/sharper."
> This is functional PCA doing what it was meant to do, now that the geometry is right.

> **Exercise 4.** Write the amplitude modes of variation as curves and compute them for a
> one-component model $q_i^\star = \bar q + a_i e_1$; show the modes are $Q^{-1}(\bar q
> \pm c\sqrt{\lambda_1^{\mathrm{amp}}}e_1)$.

---

## 3. Phase PCA on the sphere

The warpings $\gamma_i^\star$ carry timing variation. They map to half-densities $\psi_i
= \sqrt{(\gamma_i^\star)'}$ on the unit sphere $\mathcal S_+$ (Chapter 13), which is
**curved**, so linear PCA does not directly apply. The remedy — standard for statistics
on a Riemannian manifold — is to flatten the sphere to its **tangent space** at the
mean (or at the identity), do linear PCA there, and map back. The tools are the
exponential and logarithm maps.

### Theorem 3.1 (exp and log maps on the unit sphere)
At the base point $\mathbf 1$ (the identity warping, $\psi\equiv1$), the tangent space is
$T_{\mathbf 1} = \{v\in L^2 : \langle v, \mathbf 1\rangle = 0\}$, and:
$$
\exp_{\mathbf 1}(v) = \cos\|v\|\,\mathbf 1 + \sin\|v\|\,\frac{v}{\|v\|}, \qquad
\log_{\mathbf 1}(\psi) = \frac{\theta}{\sin\theta}\big(\psi - \cos\theta\,\mathbf 1\big),\ \ \theta = \arccos\langle\mathbf 1,\psi\rangle .
$$
These are mutually inverse, $\langle\log_{\mathbf 1}\psi, \mathbf 1\rangle = 0$, and
$\|\log_{\mathbf 1}\psi\| = \theta = d_{\mathrm{FR}}(\gamma_{\mathrm{id}}, \gamma)$.

*Proof.* The geodesic from $\mathbf 1$ with unit initial velocity $u$ ($\langle u,\mathbf
1\rangle=0$) is the great circle $s\mapsto\cos s\,\mathbf 1 + \sin s\,u$ (Chapter 15,
Theorem 2.1 and Proposition 6.2, where great-circle minimality is cited);
$\exp_{\mathbf
1}(v)$ travels this for time $\|v\|$ in direction $v/\|v\|$, giving the formula. For
$\log$: with $\theta = \arccos\langle\mathbf 1,\psi\rangle$, the vector $u = \psi -
\cos\theta\,\mathbf 1$ is orthogonal to $\mathbf 1$ with $\|u\| = \sqrt{1-\cos^2\theta} =
\sin\theta$, so $\log_{\mathbf 1}\psi = \theta\,u/\|u\| = \frac{\theta}{\sin\theta}u$;
and then $\exp_{\mathbf 1}(\log_{\mathbf 1}\psi) = \cos\theta\,\mathbf 1 + \sin\theta\,
u/\sin\theta = \psi$ (Exercise 6 completes the two-sided verification). $\blacksquare$

### Procedure 3.2 (phase PCA / principal geodesic analysis)
1. Map each warping to the tangent space at the identity: $v_i = \log_{\mathbf 1}(\psi_i)$
   (so $v_i \in T_{\mathbf 1}$, a flat space).
2. **Center** so the phase mean is the identity: ensure $\frac1n\sum_i v_i = 0$ (achieved
   by the gauge-centering of Algorithm 1.3, step 5 — see Proposition 3.3).
3. Linear PCA on $\{v_i\}$ in $T_{\mathbf 1}$: phase eigen-directions $w_k$, phase
   eigenvalues $\lambda_k^{\mathrm{ph}}$, **phase scores** $b_{ik} = \langle v_i, w_k
   \rangle$.
4. **Phase modes of variation** as warpings: $\exp_{\mathbf 1}(\pm c\sqrt{\lambda_k
   ^{\mathrm{ph}}}\,w_k)$, then integrate the half-density to a warping.

### Proposition 3.3 (identity-centering removes the gauge)
Alignment has a gauge freedom: applying a common warping $\gamma_0$ to all aligned
curves and to the template leaves amplitudes unchanged but shifts every phase by
$\gamma_0$. Requiring the phase mean (Fréchet mean of $\{\gamma_i^\star\}$ on the sphere)
to be the identity fixes the gauge, and to first order is the linear centering
$\frac1n\sum_i v_i = 0$ in $T_{\mathbf 1}$.

*Proof.* Re-timing the template by $\gamma_0$ sends each phase to $\gamma_i^\star\circ
\gamma_0$ (the aligned curves become $\tilde f_i\circ\gamma_0$, the same shapes on the
new time frame), which translates the $\psi_i$ by the isometry $*\gamma_0$, while the
amplitudes — as shapes — are unchanged (Chapter 17, Proposition 3.2). Choosing $\gamma_0$ so that the resulting phase mean is
$\mathbf 1$ pins the representative; linearizing the Fréchet-mean condition at $\mathbf 1$
gives $\sum_i\log_{\mathbf 1}\psi_i = \sum_i v_i = 0$. $\blacksquare$

> **Reading (timing variation, quantified).** Phase PCA is the analysis Part II could not
> even formulate: a principled decomposition of *timing* variation. The first phase
> component $w_1$ is typically the **"early vs. late" axis** — for growth curves, the
> dominant direction is whether a child's spurt comes sooner or later than average — and
> the phase score $b_{i1}$ places each individual on that axis. Because warpings are
> curved (a sphere), the PCA is done after the $\log$ map flattens them to the tangent
> space (this is **principal geodesic analysis**, the manifold version of PCA); the
> $\exp$ map turns the resulting components back into honest warpings to visualize. The
> identity-centering (Proposition 3.3) ensures the phase mean is "no warping," so the
> template carries the common shape and the phases carry only deviations in timing.

> **Exercise 5.** Derive $\log_{\mathbf 1}(\psi) = \frac{\theta}{\sin\theta}(\psi -
> \cos\theta\,\mathbf 1)$ and verify $\langle\log_{\mathbf 1}\psi,\mathbf 1\rangle = 0$
> and $\|\log_{\mathbf 1}\psi\| = \theta$.
>
> **Exercise 6.** Verify $\exp_{\mathbf 1}(v) = \cos\|v\|\,\mathbf 1 + \sin\|v\|\,v/\|v\|$
> lies on the unit sphere and is the inverse of $\log_{\mathbf 1}$.
>
> **Exercise 7.** Outline phase PCA end-to-end: $\psi_i \to v_i = \log_{\mathbf 1}\psi_i
> \to$ center $\to$ linear PCA $\to$ phase modes $\exp_{\mathbf 1}(\pm c\sqrt{\lambda_k
> ^{\mathrm{ph}}}w_k)$.
>
> **Exercise 8.** Show identity-centering: if the tangent vectors are centered
> ($\frac1n\sum v_i = 0$), the (first-order) phase mean is $\mathbf 1$, i.e. the
> identity warping.

---

## 4. The full picture: a generative model of curves

The two analyses combine into a complete description of a sample of curves.

### Model 4.1 (amplitude–phase generative model)
Each curve is reconstructed from its amplitude and phase scores:
$$
f_i = \underbrace{Q^{-1}\!\Big(\bar q + \sum_k a_{ik} e_k\Big)}_{\text{amplitude: aligned shape}} \ \circ\ \underbrace{\big(\gamma_i^\star\big)^{-1}}_{\text{phase: re-timing}}, \qquad
\gamma_i^\star(t) = \int_0^t \Big[\exp_{\mathbf 1}\!\Big(\sum_k b_{ik} w_k\Big)\Big]^2(s)\,ds
$$
To **simulate** a new curve: draw amplitude scores $(a_k)$ and phase scores $(b_k)$ from
their fitted distributions, build the aligned shape via $Q^{-1}$ and the warping via
$\exp_{\mathbf 1}$, and compose. The **amplitude variance** $\sum_k\lambda_k^{\mathrm
{amp}}$ and **phase variance** $\sum_k\lambda_k^{\mathrm{ph}}$ quantify the two sources
of variability separately.

> **Reading (separated, and jointly modelable).** The elastic framework turns a sample of
> curves into two coordinate sets — amplitude scores $a_{ik}$ (flat) and phase scores
> $b_{ik}$ (tangent-space) — each a finite vector. Everything downstream is ordinary
> multivariate statistics on these scores: **regression** (does a covariate predict spurt
> *timing*, i.e. phase scores, or spurt *size*, i.e. amplitude scores?), **classification**,
> **clustering**, **hypothesis tests**. And the *joint* distribution of $(a, b)$ is now a
> well-posed object: one can ask whether amplitude and phase **co-vary** — e.g. whether
> children with larger spurts tend to mature earlier — a scientific question that the
> $L^2$ analysis of Part II could not even pose, because it never separated the two.
> This is the ultimate payoff of the whole construction: not just a better mean or a
> tidier PCA, but the ability to *ask and answer* questions about shape and timing
> independently.

> **Exercise 9.** Write the reconstruction of $f_i$ from its amplitude scores $(a_{ik})$
> and phase $\gamma_i^\star$ (Model 4.1), and explain how to simulate a new curve.
>
> **Exercise 10.** Argue that total variability splits into an amplitude part
> $\sum_k\lambda_k^{\mathrm{amp}}$ and a phase part $\sum_k\lambda_k^{\mathrm{ph}}$, and
> contrast with the single inflated spectrum of an unregistered $L^2$ PCA (Chapter 10,
> §7).

---

## 5. The growth curves resolved

We close the loop on the example carried since the Prologue.

### Case study 5.1 (pubertal growth)
Consider growth-*velocity* curves (rate of height gain vs. age) for a sample of children
— the classic Berkeley growth data. Each has a pubertal **spurt**, but its timing varies
(early vs. late maturers) and its magnitude varies (intense vs. mild spurts).

- **Cross-sectional mean (Part II):** the spurts, occurring at different ages, average to
  a **low, wide bump** — or, with a bimodal timing distribution, *two* half-height bumps —
  a mean velocity curve that *no child exhibits* (Chapter 12, Proposition 5.1).
- **Elastic mean (this chapter):** after alignment, the spurts coincide and reinforce,
  giving a template with **one sharp, correctly-sized spurt** — the genuine common shape.
- **Amplitude PC1:** the **intensity** of the spurt (tall vs. short), free of timing.
- **Phase PC1:** the **timing** of the spurt (early vs. late) — the maturational-tempo
  axis, the single most important descriptor of pubertal growth, *invisible* to $L^2$
  analysis and *central* to the elastic one.

This separation — one crisp mean, intensity and timing quantified independently — is the
result that established elastic FDA as the right framework for growth and, by extension,
for any data with phase variation. It is the Prologue's promise, delivered. $\square$

---

## 6. What we built, and the bridge to Chapter 19

We did statistics on shapes, in the two correct geometries:

- the **elastic (Karcher/Fréchet) mean** (Definition 1.1), computed by **align–average–
  invert** (Algorithm 1.3), which decreases the Fréchet objective each step (Theorem 1.4)
  and **preserves shape** — the cure for the blurred cross-sectional mean;
- **amplitude PCA** (§2): functional PCA (Chapter 10) on aligned SRVFs in flat $L^2$,
  inheriting optimality and consistency, capturing *shape* variation uncontaminated by
  timing;
- **phase PCA** (§3): principal geodesic analysis on the warping sphere via the **exp/log
  maps** (Theorem 3.1), with identity-centering (Proposition 3.3), capturing *timing*
  variation;
- the **joint generative model** (§4): curves $\leftrightarrow$ (amplitude scores, phase
  scores), enabling regression, testing, simulation, and the study of amplitude–phase
  **covariation**;
- the **growth-curve resolution** (§5): one crisp mean spurt, intensity and timing as
  separate principal components.

**One generalization remains.** Everything so far concerned **scalar** functions $f :
[0,1]\to\mathbb{R}$. Chapter 19 lifts the entire theory to **curves and shapes in
$\mathbb{R}^n$** — trajectories $\beta : [0,1]\to\mathbb{R}^n$ (a moving pen tip, a
protein backbone, an outline). The SRVF becomes **vector-valued**, $q_\beta = \beta'/
\sqrt{|\beta'|} \in L^2([0,1],\mathbb{R}^n)$, and the same Fisher–Rao/SRVF machinery
applies — but now additional groups join the warping quotient: **rotation** (a shape is
the same under rigid rotation), **scaling**, and **translation**, and for closed curves a
**closure** constraint. The result is a metric on the **shape space of curves**, on which
elastic means, geodesics (morphing one shape into another), and PCA all live — the
modern geometry of shape, and the natural endpoint of this book. The square-root velocity
idea, which began as a trick to align scalar curves, turns out to be the organizing
principle of shape analysis itself.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** For fixed warpings $\gamma_i$, $\sum_i\|q - q_i*\gamma_i\|^2$ is a sum of
squared $L^2$ distances from $q$ to fixed points; its unique minimizer over $q\in
L^2$ is the centroid $\bar q = \frac1n\sum_i q_i*\gamma_i$, by the expansion
$\sum_i\|q - q_i*\gamma_i\|^2 = n\|q - \bar q\|^2 + \sum_i\|q_i*\gamma_i - \bar
q\|^2$ (the cross terms cancel; this is the identity displayed in the proof of
Proposition 3.1 of Ch. 16). The elastic mean is then $\mu = Q^{-1}(\bar q)$.
$\blacksquare$

**Exercise 2.** Let $F(\mu) = \sum_i\inf_\gamma\|q_\mu - q_i*\gamma\|^2$. *Align:* choosing
$\gamma_i^\star$ optimal for the current $\mu$ makes each summand $\le$ its previous value
(the previous $\gamma_i$ is a feasible competitor), so $F$ does not increase. *Average +
invert:* for the fixed new alignments, replacing $q_\mu$ by $\bar q$ minimizes $\sum_i\|q
- q_i^\star\|^2$ (Exercise 1), again not increasing $F$. So $F$ is non-increasing and
bounded below by $0$; it converges, and the iteration reaches a stationary (Karcher)
point. $\blacksquare$

**Exercise 3.** For $f_i = g(\cdot - \tau_i)$, the optimal alignment to a template $\approx
g$ undoes the shift ($\gamma_i^\star$ re-times $f_i$ back to $g$), so the aligned SRVFs all
$\approx q_g$ and their average is $\approx q_g$: the elastic mean is (a re-timing of)
$g$, a single bump. The cross-sectional mean $\frac1n\sum_i g(\cdot-\tau_i) \to g*p$ is the
blurred convolution (Chapter 12, Proposition 5.1) — two bumps for bimodal $p$, never the
true shape. $\blacksquare$

**Exercise 4.** One-component model $q_i^\star = \bar q + a_i e_1$, $\|e_1\| = 1$,
$\operatorname{Var}(a_i) = \lambda_1^{\mathrm{amp}}$. Modes of variation are $\bar q \pm c
\sqrt{\lambda_1^{\mathrm{amp}}}\,e_1$ in SRVF space; as **curves**, $Q^{-1}(\bar q \pm c
\sqrt{\lambda_1^{\mathrm{amp}}}\,e_1)$, i.e. integrate $(\bar q \pm c\sqrt{\lambda_1}e_1)
|\bar q \pm c\sqrt{\lambda_1}e_1|$. For $c = 1,2$ these show "$\pm$ one/two SD" amplitude
deformations of the mean shape. $\blacksquare$

**Exercise 5.** $\theta = \arccos\langle\mathbf 1,\psi\rangle$; $u = \psi - \cos\theta\,
\mathbf 1$ satisfies $\langle u,\mathbf 1\rangle = \langle\psi,\mathbf 1\rangle -
\cos\theta\|\mathbf 1\|^2 = \cos\theta - \cos\theta = 0$ and $\|u\|^2 = \|\psi\|^2 -
2\cos\theta\langle\psi,\mathbf 1\rangle + \cos^2\theta = 1 - 2\cos^2\theta + \cos^2\theta =
\sin^2\theta$. So $\log_{\mathbf 1}\psi = \theta\,u/\|u\| = \frac{\theta}{\sin\theta}u$,
orthogonal to $\mathbf 1$ with norm $\theta$. $\blacksquare$

**Exercise 6.** For $v\in T_{\mathbf 1}$ ($\langle v,\mathbf 1\rangle = 0$, $\|\mathbf 1\|
= 1$): $\|\exp_{\mathbf 1}(v)\|^2 = \cos^2\|v\|\|\mathbf 1\|^2 + \sin^2\|v\|\|v/\|v\|\|^2 +
2\cos\|v\|\sin\|v\|\langle\mathbf 1, v\rangle/\|v\| = \cos^2\|v\| + \sin^2\|v\| = 1$ — on
the sphere. Inverse: $\exp_{\mathbf 1}(\log_{\mathbf 1}\psi) = \cos\theta\,\mathbf 1 +
\sin\theta\cdot\frac{\log_{\mathbf 1}\psi}{\theta} = \cos\theta\,\mathbf 1 + \sin\theta
\cdot\frac{u}{\sin\theta} = \cos\theta\,\mathbf 1 + u = \psi$ (Exercise 5). $\blacksquare$

**Exercise 7.** (i) $\psi_i = \sqrt{(\gamma_i^\star)'}$ (half-densities). (ii) $v_i =
\log_{\mathbf 1}\psi_i \in T_{\mathbf 1}$ (Theorem 3.1) — flatten to the tangent space.
(iii) Center: subtract $\bar v = \frac1n\sum v_i$ (or use identity-centering, Proposition
3.3). (iv) Linear PCA on $\{v_i - \bar v\}$: directions $w_k$, variances $\lambda_k
^{\mathrm{ph}}$, scores $b_{ik} = \langle v_i - \bar v, w_k\rangle$. (v) Phase modes:
$\exp_{\mathbf 1}(\bar v \pm c\sqrt{\lambda_k^{\mathrm{ph}}}w_k)$, then integrate the
half-density to a warping. $\blacksquare$

**Exercise 8.** The Fréchet-mean condition on the sphere is $\sum_i\log_{\bar\psi}\psi_i =
0$ at the mean $\bar\psi$. Linearizing at $\bar\psi = \mathbf 1$ (small warpings),
$\log_{\mathbf 1}\psi_i \approx v_i$, so the condition becomes $\sum_i v_i = 0$. Thus
centering the tangent vectors makes the (first-order) phase mean the identity $\mathbf 1
\leftrightarrow\gamma_{\mathrm{id}}$ — no net warping, and the gauge is pinned. $\blacksquare$

**Exercise 9.** Reconstruction (Model 4.1): build the aligned shape $\tilde f_i =
Q^{-1}(\bar q + \sum_k a_{ik}e_k)$ and the warping $\gamma_i^\star$ from its half-density
$\exp_{\mathbf 1}(\sum_k b_{ik}w_k)$ (integrated); then $f_i = \tilde f_i \circ(\gamma_i
^\star)^{-1}$. To **simulate**: draw $(a_k)\sim$ fitted amplitude-score law and $(b_k)\sim$
fitted phase-score law (independently or jointly), form $\tilde f, \gamma^\star$, compose.
$\blacksquare$

**Exercise 10.** After separation, amplitude variation is $\sum_k\lambda_k^{\mathrm{amp}}$
(variance of aligned SRVFs) and phase variation is $\sum_k\lambda_k^{\mathrm{ph}}$
(variance of tangent-space warpings) — two distinct, separately interpretable totals. An
unregistered $L^2$ PCA (Chapter 10, §7) conflates them into a single spectrum that is
*inflated* by phase (a one-parameter shift needs many components), so it neither isolates
amplitude nor measures phase. The elastic decomposition replaces one misleading number
with two meaningful ones. $\blacksquare$

---

← [Chapter 17: Amplitude & phase separation](17_amplitude_phase.md) · [README](README.md) · → [Chapter 19: Curves & shapes in $\mathbb{R}^n$](19_curves_shapes.md) *(final installment)*


\newpage

# Chapter 19 — Curves and Shapes in $\mathbb{R}^n$

> **⏭️ SKIPPABLE CHAPTER (capstone).** Nothing in the book depends on it; it is the
> final extension of the scalar elastic theory (Ch16–18) to curves/shapes in
> $\mathbb{R}^n$. Read it only if you need **multivariate trajectories**. If you do,
> the load-bearing parts are the **vector SRVF (§1)** and the means/PCA (§6); you
> can skip the rotation-Procrustes (§3), preshape sphere (§2), and closure (§5)
> *unless* you genuinely intend to quotient out rotation, scaling, or closedness
> (often you do not — that information is usually signal, not nuisance).

*The final chapter lifts everything from scalar functions $f:[0,1]\to\mathbb{R}$ to
**curves** $\beta:[0,1]\to\mathbb{R}^n$ — a moving point in space: a pen tip tracing a
signature, a protein backbone, the outline of a bone. The square-root velocity
transform generalizes seamlessly to a **vector-valued** SRVF $q_\beta = \beta'/\sqrt
{|\beta'|}$, and the entire Fisher–Rao machinery follows. What is new is that the
**shape** of a curve is invariant under more than re-timing: also under **translation,
scaling, and rotation**, and for closed curves a **closure** constraint. Quotienting
by all of these yields the **shape space** of curves, on which elastic distances,
geodesics (morphing one shape into another), means, and PCA all live — the modern
geometry of shape. We arrive at the natural endpoint of the book: the square-root
velocity idea, born as a trick to align scalar curves, revealed as the organizing
principle of shape analysis itself. A retrospective and pointers forward close the
text.*

**Prerequisites.** All of Part III, especially [Chapter 16](16_srvf_transform.md)
(scalar SRVF, bijection, inverse), [Chapter 17](17_amplitude_phase.md) (amplitude
distance, alignment), [Chapter 18](18_elastic_statistics.md) (elastic mean, PCA,
exp/log maps). Linear algebra: orthogonal/rotation matrices, the SVD.

> **The spine of the chapter.** The **vector SRVF** $q_\beta = \beta'/\sqrt{|\beta'|}$
> (Definition 1.1) has norm $=$ curve length and the same isometric warping action.
> **Translation/scaling** removed gives the **preshape sphere** (§2); **rotation
> $SO(n)$** acts by isometries, optimized by **Procrustes/SVD** (Theorem 3.2); the
> **shape distance** $\inf_{O,\gamma}\|q_1 - O(q_2*\gamma)\|$ is a genuine metric on
> the **shape space** (§4); **closure** carves out closed curves (§5). Statistics
> lifts from Chapter 18 (§6).

---

## 0. Orientation

A scalar function records *one* quantity over time. A curve in $\mathbb{R}^n$ records a
*position* over time — and most "shape" data are of this kind: handwriting and
signatures ($n=2$), anatomical outlines and boundaries ($n=2,3$), protein and DNA
backbones ($n=3$), motion-capture and gait trajectories. For these, the object of
interest is the **shape** of the curve — its form, irrespective of where it sits, how
big it is, how it is rotated, or how it is parameterized. The elastic framework, built
for scalar curves through Chapters 13–18, generalizes to exactly this setting, and in
doing so reveals its true scope: it is not a method for aligning growth curves but the
geometry of shape.

We proceed: the vector SRVF and its properties (§1); removing translation and scale to
reach the preshape sphere (§2); rotation and its Procrustes optimization (§3); the
shape space as the full quotient, with its metric (§4); the closure constraint for
closed curves (§5); statistics — geodesics, means, PCA — on shape space (§6); and a
retrospective on the whole book with directions beyond it (§7).

---

## 1. The vector-valued SRVF

### Definition 1.1 (SRVF of a curve)
For an absolutely continuous curve $\beta:[0,1]\to\mathbb{R}^n$ (so $\beta' \in
L^1([0,1],\mathbb{R}^n)$ and $\beta(t) = \beta(0) + \int_0^t\beta'$ — the same
regularity as in Chapter 16), the **square-root velocity function** is
$$
q_\beta(t) = \frac{\beta'(t)}{\sqrt{|\beta'(t)|}} \in \mathbb{R}^n, \qquad q_\beta(t) = 0 \text{ where } \beta'(t) = 0,
$$
where $|\cdot|$ is the Euclidean norm on $\mathbb{R}^n$. For $n=1$ this is $q_f = f'/
\sqrt{|f'|} = \operatorname{sgn}(f')\sqrt{|f'|}$ — the scalar SRVF of Chapter 16. So the
vector SRVF *is* the scalar transform, read componentwise through the velocity.

### Proposition 1.2 (norm is length; bijection; isometric warping)
1. $\|q_\beta\|^2_{L^2([0,1],\mathbb{R}^n)} = \int_0^1 |q_\beta|^2 = \int_0^1 |\beta'| =$ the **length** of $\beta$.
2. The map $\beta\mapsto q_\beta$ is a **bijection** from curves modulo translation onto
   $L^2([0,1],\mathbb{R}^n)$, with inverse $\beta(t) = \beta(0) + \int_0^t q\,|q|$ (where
   $q|q| = q\cdot|q| \in\mathbb{R}^n$).
3. Warping acts isometrically: $q_{\beta\circ\gamma} = (q_\beta\circ\gamma)\sqrt{\gamma'}$
   and $\|q_{\beta\circ\gamma}\| = \|q_\beta\|$.

*Proof.* (1) $|q_\beta|^2 = |\beta'|^2/|\beta'| = |\beta'|$; integrate. (2) As in Chapter
16: $\int_0^t q|q|$ has velocity $q|q|$, and $q|q| = (\beta'/\sqrt{|\beta'|})\sqrt{|\beta'|}
= \beta'$, recovering $\beta$ up to $\beta(0)$. (3) The chain rule $(\beta\circ\gamma)' =
(\beta'\circ\gamma)\gamma'$ gives $q_{\beta\circ\gamma} = (\beta'\circ\gamma)\gamma'/
\sqrt{|\beta'\circ\gamma|\gamma'} = (\beta'\circ\gamma)/\sqrt{|\beta'\circ\gamma|}\cdot
\sqrt{\gamma'} = (q_\beta\circ\gamma)\sqrt{\gamma'}$; norm preservation is the change of
variables (Chapter 14). $\blacksquare$

> **Reading (everything generalizes).** Proposition 1.2 says the three pillars of the
> scalar theory — *norm = a geometric quantity* (here length, before total variation),
> *invertibility* (no information lost but the trivial translation), and *isometric
> warping* — all hold verbatim for curves in $\mathbb{R}^n$. So the Fisher–Rao metric
> $d(\beta_1,\beta_2) = \|q_{\beta_1} - q_{\beta_2}\|$, the warping-invariance, the
> closed orbits, the dynamic-programming alignment, and the amplitude/phase split of
> Chapters 14–18 transfer with no change. The vector SRVF is the same idea, and the
> only genuinely new content of this chapter is the **additional symmetries** that
> "shape" demands — which we now add.

### Example 1.3 (the SRVF of the unit circle)
Take the circle traversed at constant speed, $\beta(t) = \tfrac{1}{2\pi}(\cos
2\pi t,\ \sin 2\pi t)$, so that $\beta' = (-\sin 2\pi t,\ \cos 2\pi t)$ has
$|\beta'| \equiv 1$ and $\operatorname{length}(\beta) = 1$. Its SRVF is
$$
q_\beta(t) = \frac{\beta'(t)}{\sqrt{|\beta'(t)|}} = \beta'(t)
= (-\sin 2\pi t,\ \cos 2\pi t) ,
$$
the unit tangent itself — for any *constant-speed* curve, $q_\beta = \beta'
/\sqrt{|\beta'|} = \beta'\,|\beta'|^{-1/2}$ just rescales the tangent, and at
unit speed does nothing. Here $\|q_\beta\|^2 = \int_0^1 1 = 1 =
\operatorname{length}(\beta)$, so $q_\beta$ already lies on the preshape sphere
of §2; and $\int_0^1 q_\beta|q_\beta| = \int_0^1 \beta' = \beta(1) - \beta(0) =
0$ — the closure constraint of §5, satisfied as it must be for a loop. If the
same circle is traversed non-uniformly, $\beta_\gamma = \beta\circ\gamma$, the
SRVF picks up the factor $\sqrt{\gamma'}$ (Proposition 1.2(3)) — same shape,
different point of the same orbit. $\square$

> **Exercise 1.** Verify $\|q_\beta\|^2 = \int|\beta'| = \operatorname{length}(\beta)$,
> and that the vector SRVF reduces to the scalar one when $n=1$.
>
> **Exercise 2.** Prove the inverse formula $\beta(t) = \beta(0) + \int_0^t q|q|$
> recovers $\beta$, so $\beta\mapsto q_\beta$ is a bijection modulo translation.

---

## 2. Translation and scaling: the preshape sphere

Shape is invariant under where the curve sits and how big it is. The SRVF handles both
cleanly.

### Proposition 2.1 (translation and scaling)
1. **Translation:** $q_{\beta + c} = q_\beta$ for constant $c\in\mathbb{R}^n$ (the SRVF
   depends only on $\beta'$).
2. **Scaling:** $q_{a\beta} = \sqrt a\,q_\beta$ for $a > 0$; normalizing $\|q_\beta\| = 1$
   fixes the scale (unit-length curves).

*Proof.* (1) $(\beta+c)' = \beta'$. (2) $(a\beta)' = a\beta'$, so $q_{a\beta} = a\beta'/
\sqrt{|a\beta'|} = \sqrt a\,\beta'/\sqrt{|\beta'|} = \sqrt a\,q_\beta$. $\blacksquare$

### Definition 2.2 (preshape sphere)
After removing translation (automatic) and scale (normalize), curves are represented by
unit-norm SRVFs — the **preshape space**, the unit sphere
$$
\mathcal S = \big\{ q \in L^2([0,1],\mathbb{R}^n) : \|q\| = 1\big\} .
$$
Each unit-length curve modulo translation is a point of $\mathcal S$.

> **Reading.** Translation is removed for free (the SRVF never saw it). Scaling becomes
> a radius, removed by projecting to the unit sphere — exactly as in Chapter 16, §5, now
> mandatory because absolute size is not part of shape. The preshape sphere $\mathcal S$
> is the round, fully-understood geometry of Chapter 3 (the unit sphere of a Hilbert
> space), and shape will be a *further* quotient of it by rotation and warping. Note the
> pattern: each symmetry we quotient is implemented by a group acting on the SRVFs **by
> isometries** (translation trivially, scaling radially, and — next — rotation
> linearly), so the quotient metric construction of Chapter 17 applies to each.

> **Exercise 3.** Verify $q_{a\beta} = \sqrt a\,q_\beta$ and explain why unit-norm
> normalization places shapes on the preshape sphere $\mathcal S$; what does $\|q\|$
> represent before normalization?

---

## 3. Rotation: the Procrustes problem

A curve and its rigid rotation are the same shape. Rotation acts on SRVFs linearly and
isometrically, and the optimal rotation between two curves has a closed form.

### Proposition 3.1 (rotation acts by isometries)
For $O\in SO(n)$, $q_{O\beta} = O\,q_\beta$ (apply $O$ pointwise), and $\|O q_\beta\| =
\|q_\beta\|$, so $SO(n)$ acts on the preshape sphere $\mathcal S$ by isometries.

*Proof.* $(O\beta)' = O\beta'$ and $|O\beta'| = |\beta'|$ ($O$ orthogonal), so $q_{O\beta}
= O\beta'/\sqrt{|\beta'|} = O q_\beta$; and $\|Oq\|^2 = \int|Oq|^2 = \int|q|^2 = \|q\|^2$.
$\blacksquare$

### Theorem 3.2 (optimal rotation by SVD — Procrustes)
For SRVFs $q_1, q_2$, the rotation minimizing $\|q_1 - O q_2\|$ over $O\in SO(n)$ is
$$
O^\star = V U^\top, \qquad \text{where } M = \int_0^1 q_2(t)\,q_1(t)^\top\,dt = U\Sigma V^\top \ (\text{SVD}),
$$
adjusted (replace the last column sign) so that $\det O^\star = +1$.

*Proof.* $\|q_1 - Oq_2\|^2 = \|q_1\|^2 + \|q_2\|^2 - 2\langle q_1, Oq_2\rangle$, so we
maximize $\langle q_1, Oq_2\rangle = \int q_1^\top O q_2 = \int\operatorname{tr}(O q_2
q_1^\top) = \operatorname{tr}(OM)$. With $M = U\Sigma V^\top$, $\operatorname{tr}(OM) =
\operatorname{tr}(V^\top O U\,\Sigma) = \operatorname{tr}(R\Sigma)$ where $R = V^\top OU$
is orthogonal; since $\Sigma$ is diagonal with $\sigma_i\ge0$ and $|R_{ii}| \le 1$,
$\operatorname{tr}(R\Sigma) = \sum_i R_{ii}\sigma_i \le \sum_i\sigma_i$, with equality at
$R = I$, i.e. $O = VU^\top$ — admissible when $\det(VU^\top) = +1$; otherwise the
constrained maximum over $SO(n)$ flips the sign of $V$'s last column (costing the
smallest $\sigma_n$). $\blacksquare$

> **Reading (alignment over two groups).** Rotation is to space what warping is to time:
> a symmetry of shape, handled by optimizing over the group. The two optimizations have
> complementary tools — **Procrustes/SVD** for rotation (closed form, Theorem 3.2),
> **dynamic programming** for warping (Chapter 17) — and registering two curves means
> minimizing over *both*: alternate "rotate optimally (SVD), then warp optimally (DP)"
> until convergence. This joint alignment is the computational core of elastic shape
> analysis, and each sub-step is global, so the alternation is stable.

> **Exercise 4.** Prove $q_{O\beta} = O q_\beta$ and that $SO(n)$ acts isometrically on
> $\mathcal S$.
>
> **Exercise 5.** Derive the Procrustes solution $O^\star = VU^\top$ from the SVD of $M =
> \int q_2 q_1^\top$, including why the maximum of $\operatorname{tr}(R\Sigma)$ over
> rotations $R$ is $\sum_i\sigma_i$.
>
> **Exercise 6.** Describe the joint alignment of two curves over $SO(n)\times\Gamma$ as
> an alternation of Procrustes (SVD) and dynamic programming; why is each step globally
> optimal in its variable?

---

## 4. The shape space and the elastic shape distance

Putting the symmetries together gives the object of shape analysis.

### Definition 4.1 (shape space and shape distance)
The **shape** of a curve is its equivalence class under translation, scaling, rotation
$SO(n)$, and warping $\Gamma$. On the preshape sphere $\mathcal S$ (translation and scale
already removed), the **shape space** is the quotient $\mathcal S / (SO(n)\times\Gamma)$,
and the **elastic shape distance** between two shapes is
$$
d_{\mathrm{shape}}([q_1], [q_2]) = \inf_{O\in SO(n),\ \gamma\in\Gamma} \big\|\,q_1 - O\,(q_2*\gamma)\,\big\| .
$$

### Theorem 4.2 ($d_{\mathrm{shape}}$ is a metric)
$d_{\mathrm{shape}}$ is a genuine metric on the shape space, with no pinching: the
joint $SO(n)\times\Gamma$ action is by isometries with closed orbits, so the quotient
distance is symmetric, satisfies the triangle inequality, and separates distinct shapes.

*Proof.* Both $SO(n)$ (Proposition 3.1) and $\Gamma$ (Proposition 1.2) act by isometries,
hence so does the product group, and every orbit lies on the sphere $\mathcal S$.
Orbits are closed: $SO(n)$ is compact (a closed bounded subset of
$\mathbb{R}^{n\times n}$, Heine–Borel), so each $SO(n)$-orbit $\{Oq : O \in
SO(n)\}$ is a continuous image of a compact set, hence compact and closed
(Chapter 1, Theorem 7.10 and Exercise 11); closedness of the joint
$SO(n)\times\overline\Gamma$-orbit then follows as in Chapter 17, Theorem 2.1 —
via the **Fact** stated in §2 of that chapter, the one imported analytic step,
which this chapter inherits. The metric axioms follow exactly
as in Chapter 17, Theorem 1.3 (symmetry
and triangle from isometry; definiteness from closed orbits; no pinching because the
action preserves the norm $\|q\| = 1$ on $\mathcal S$). $\blacksquare$

> **Reading (the geometry of shape).** Theorem 4.2 is Chapter 17 with a bigger group, and
> it works for the same reason: **every symmetry acts by isometries on the SRVFs.** The
> shape space $\mathcal S/(SO(n)\times\Gamma)$ is a genuine metric space — curved, but
> built from the round preshape sphere by quotienting nice group actions — on which
> "distance between shapes" is meaningful, computable (alternate SVD and DP), and
> invariant to all the nuisance transformations. This is the destination: a space whose
> points *are* shapes and whose metric measures shape difference, with no pinching, no
> non-invariance, no blurred means. Everything the $L^2$ approach could not do, the SRVF
> geometry does.

> **Exercise 7.** Prove $d_{\mathrm{shape}}$ is a metric (lift Chapter 17, Theorem 1.3),
> identifying where each isometric action is used.

---

## 5. Closed curves and the closure constraint

Many shapes are **closed**: $\beta(0) = \beta(1)$ (outlines, loops, rings). Closure
imposes one extra constraint on the SRVF.

### Proposition 5.1 (the closure constraint)
A curve $\beta$ with SRVF $q$ is closed ($\beta(1) = \beta(0)$) **iff**
$$
\int_0^1 q(t)\,|q(t)|\,dt = 0 \in \mathbb{R}^n .
$$
Hence the **closed-curve preshape space** is $\mathcal S_c = \{q\in\mathcal S : \int q|q|
= 0\}$, a nonlinear submanifold of the sphere (codimension $n$, the closure equations),
and the **closed shape space** is $\mathcal S_c/(SO(n)\times\Gamma)$.

*Proof.* $\beta(1) - \beta(0) = \int_0^1\beta' = \int_0^1 q|q|$ (inverse SRVF), which is
$0$ iff $\beta$ is closed. The constraint $\int q|q| = 0$ is $n$ nonlinear equations;
that they cut out a genuine submanifold $\mathcal S_c\subset\mathcal S$ — the
constraint map is a submersion away from degenerate $q$ — is cited from the
shape-analysis literature (see the Reading below). $\blacksquare$

> **Reading (where the theory gets harder, and richer).** The closure constraint is the
> one place the geometry stops being a plain sphere: $\mathcal S_c$ is a nonlinear
> submanifold, so geodesics between closed shapes are no longer great circles but must be
> computed by **path-straightening** or gradient methods that stay on $\mathcal S_c$
> (projecting the closure constraint at each step). This is the technical heart of
> *statistical shape analysis of closed curves* — the framework behind shape models of
> bones, organs, and cells in medical imaging, and of molecular conformations. The
> principle is unchanged (SRVF + quotient by symmetry groups); only the manifold is more
> intricate. We state the setup and direct the reader to the computational-anatomy and
> shape-analysis literature (Srivastava–Klassen, *Functional and Shape Data Analysis*)
> for the algorithms.

> **Exercise 8.** Prove the closure constraint $\int_0^1 q|q| = 0$ characterizes closed
> curves, and explain why it makes the closed-curve preshape space a (nonlinear)
> submanifold of the sphere.

---

## 6. Statistics on shape space

Every statistical construction of Chapter 18 lifts to shapes, with the larger group and
(for closed curves) the constrained manifold.

- **Geodesics (morphing).** The shortest path between two shapes — a continuous
  deformation of one curve's form into another's — is the projected geodesic in SRVF
  space: a straight line on the sphere (open curves) or a path-straightened geodesic on
  $\mathcal S_c$ (closed), after optimal rotation and warping. This is how one *animates*
  one shape into another, the visual signature of shape analysis.
- **Mean shape (Karcher).** Align every curve to a template over $SO(n)\times\Gamma$
  (Procrustes + DP), average the aligned SRVFs, project to $\mathcal S$ (or $\mathcal
  S_c$), and iterate (Chapter 18, Algorithm 1.3, lifted). The result is the **mean
  shape** — for a sample of bone outlines, the average bone; for signatures, the
  prototype signature.
- **Tangent PCA on shapes.** At the mean shape, the $\log$ map flattens the shape space
  to a tangent space; linear PCA there gives **principal modes of shape variation**
  (Chapter 18, §3, with the sphere's exp/log maps, plus quotient projections). The
  leading modes describe the dominant ways shapes in the sample differ — bending,
  elongation, asymmetry.

> **In practice.** This is the working toolkit of modern shape statistics. Applications:
> handwriting and **signature verification** ($n=2$ curves), **medical imaging** (mean
> and variation of anatomical boundaries; detecting disease-related shape change),
> **structural biology** (protein backbone shapes), **biometrics and motion** (gait,
> gesture). In each, the elastic shape distance gives a registration-invariant
> similarity, the Karcher mean a prototype, and tangent PCA an interpretable
> low-dimensional model — exactly the functional-data pipeline of Part II, now on the
> shapes of curves, where it is valid because the geometry is right.

> **Exercise 9.** Outline the Karcher mean-shape algorithm: align over $SO(n)\times
> \Gamma$, average aligned SRVFs, project to $\mathcal S$ (or $\mathcal S_c$), iterate.
> How does it differ from the scalar elastic mean of Chapter 18?
>
> **Exercise 10.** For two simple planar shapes — a circle and an ellipse of the same
> length — argue qualitatively that the elastic shape distance is small but nonzero, and
> that the optimal alignment uses rotation and warping but no scaling (lengths matched).

---

## 7. Retrospective: the arc of the book, and beyond

We have arrived. It is worth seeing the whole journey at once.

### The single idea, unfolded
The book was the patient unfolding of one sentence: *to do statistics on functions, give
the set of functions a geometry, then make sure the geometry respects what you care
about.*

- **Part I (Chapters 1–8)** built the geometry: from a bare notion of distance (metric
  spaces) to length (normed/Banach), to angle and projection (Hilbert), to coordinates
  (orthonormal bases, $L^2\cong\ell^2$), to the rigorous $L^2$ (Lebesgue), to the maps
  between spaces (operators, Riesz), to the diagonalization that powers everything
  (compact self-adjoint spectral theorem), to spaces of genuine functions (RKHS). The
  keystone was the **projection theorem** and its consequence the **spectral theorem** —
  *convexity and compactness, recovered where infinite dimensions had taken them away.*
- **Part II (Chapters 9–12)** did statistics in that geometry: random functions, the
  **covariance operator** (compact, positive, self-adjoint), the **Karhunen–Loève
  expansion / functional PCA** as the spectral theorem doing statistics, estimation by
  smoothing, and the discovery — at the end — that the $L^2$ geometry *misrepresents
  timing*.
- **Part III (Chapters 13–19)** repaired the geometry: the warping group, the proof that
  $L^2$ is the wrong ruler (no invariant inner product on values), the **Fisher–Rao
  metric** (forced, by Čencov, as the unique invariant geometry), the **square-root
  velocity transform** that flattens it to computable $L^2$, the clean **amplitude/phase
  separation**, elastic **statistics**, and finally the **shape space** of curves.

The recurring motif — the square root of a derivative, $\sqrt{\gamma'}$ then $\beta'/
\sqrt{|\beta'|}$ — was the half-density of information geometry all along, the one object
that turns warping from a distortion into an isometry. That is why elastic FDA works, and
why it is not one method among many but the *forced* consequence of demanding invariance.

### What we did not do, and where it goes
Honesty requires naming the horizons left open:

- **Higher-dimensional domains.** We aligned functions of *one* variable. Functions on
  2D/3D domains — **images and surfaces** — require elastic analysis over the
  diffeomorphism group of the domain, far harder; this is **computational anatomy** and
  the **LDDMM** framework, where the warping group is infinite-dimensional and curved in
  earnest.
- **Statistical theory on manifolds.** We computed Fréchet means and tangent PCA but did
  not prove their consistency, asymptotic normality, or uniqueness conditions — an active
  area (Fréchet-mean asymptotics, smeariness, central limit theorems on manifolds).
- **Other invariant geometries.** Fisher–Rao is the invariant *Riemannian* metric;
  **optimal transport** (the Wasserstein geometry) is a different, also-invariant geometry
  of distributions, with its own registration interpretation — the relationship between
  the two is deep and not fully settled.
- **Infinite-dimensional subtleties.** The closure manifold, the boundary of $\Gamma$
  (degenerate warpings), and existence/uniqueness of optimal alignments in full
  generality involve functional-analytic care we sketched but did not exhaust.

These are not gaps in the story so much as the places the story continues. The reader who
has followed from metric spaces to shape spaces now has the geometry, the analysis, and
the statistical instincts to enter any of them.

### Coda
We began with a child's growth curve and the worry that averaging such curves blurs the
very feature — the pubertal spurt — we wished to study. We end with a metric space whose
points are shapes, on which that average is sharp, that feature is preserved, and its
timing and intensity are separate, measurable principal components. Between the two lies
the whole of functional analysis and the whole of elastic functional data analysis,
each step deduced from the last. The function became a point; the points acquired a
geometry; the geometry was made to respect what we care about. That is the subject, and
that is the book.

$\blacksquare$

---

## Appendix A — Solutions to the exercises

**Exercise 1.** $|q_\beta(t)|^2 = |\beta'(t)|^2/|\beta'(t)| = |\beta'(t)|$, so $\|q_\beta
\|^2 = \int_0^1|\beta'| = \operatorname{length}(\beta)$. For $n=1$, $\beta' = f'$ is a
scalar, $|\beta'| = |f'|$, and $q = f'/\sqrt{|f'|} = \operatorname{sgn}(f')\sqrt{|f'|}$ —
the scalar SRVF. $\blacksquare$

**Exercise 2.** For $q\in L^2([0,1],\mathbb{R}^n)$, $\beta(t) = \beta(0) + \int_0^t q|q|$
has $\beta' = q|q|$; since $q|q| = (\beta'/\sqrt{|\beta'|})\sqrt{|\beta'|} = \beta'$ when
$q = q_\beta$, the inverse recovers $\beta$ up to $\beta(0)$. The integrand is in $L^1$
($\int|q|q|| = \int|q|^2 < \infty$), so $\beta\in\mathrm{AC}$. Hence $\beta\mapsto q_\beta$
is a bijection modulo translation. $\blacksquare$

**Exercise 3.** $(a\beta)' = a\beta'$ ($a>0$), so $q_{a\beta} = a\beta'/\sqrt{a|\beta'|} =
\sqrt a\,\beta'/\sqrt{|\beta'|} = \sqrt a\,q_\beta$ — scaling the curve scales the SRVF
radially. Normalizing $\|q\| = 1$ removes this radius, placing every (unit-length) curve
on the preshape sphere $\mathcal S$. Before normalization, $\|q_\beta\| = \sqrt
{\operatorname{length}(\beta)}$, so $\|q\|^2$ is the curve's length. $\blacksquare$

**Exercise 4.** $(O\beta)' = O\beta'$, $|O\beta'| = |\beta'|$ ($O$ orthogonal), so
$q_{O\beta} = O\beta'/\sqrt{|\beta'|} = Oq_\beta$. $\|Oq_\beta\|^2 = \int|Oq_\beta|^2 =
\int|q_\beta|^2 = \|q_\beta\|^2$, so $SO(n)$ acts by isometries on $\mathcal S$.
$\blacksquare$

**Exercise 5.** $\|q_1 - Oq_2\|^2 = \|q_1\|^2 + \|q_2\|^2 - 2\langle q_1, Oq_2\rangle$;
minimizing means maximizing $\langle q_1, Oq_2\rangle = \operatorname{tr}(OM)$, $M = \int
q_2 q_1^\top$. With $M = U\Sigma V^\top$, $\operatorname{tr}(OM) = \operatorname{tr}(V^\top
OU\Sigma) = \operatorname{tr}(R\Sigma)$, $R = V^\top OU\in SO(n)$. Since $\Sigma =
\operatorname{diag}(\sigma_i)$, $\sigma_i\ge0$, and $R$ orthogonal has $|R_{ii}|\le1$,
$\operatorname{tr}(R\Sigma) = \sum_i R_{ii}\sigma_i \le \sum_i\sigma_i$, attained at $R =
I$, i.e. $O = VU^\top$ (sign-correct the last column if $\det = -1$). $\blacksquare$

**Exercise 6.** Joint alignment minimizes $\|q_1 - O(q_2*\gamma)\|$ over $(O,\gamma)$.
Alternate: (i) with $\gamma$ held, solve for $O$ by Procrustes/SVD (Theorem 3.2 — global in
$O$); (ii) with $O$ held, solve for $\gamma$ by dynamic programming (Chapter 17 — global in
$\gamma$). Each step decreases the objective and is globally optimal *in its variable*; the
alternation converges to a (local) joint optimum. (Global jointness is not guaranteed, but
each sub-step is exact, which makes the procedure stable and standard.) $\blacksquare$

**Exercise 7.** The product group $SO(n)\times\Gamma$ acts on SRVFs by $(O,\gamma):q
\mapsto O(q*\gamma)$, each factor an isometry (Propositions 1.2, 3.1), so the action is by
isometries with closed orbits on the (preshape) sphere. Then, exactly as in Chapter 17,
Theorem 1.3: symmetry (move $(O,\gamma)$ to the other argument using inverses), triangle
(compose group elements without changing norm), definiteness (closed orbits ⇒ distance-0
implies same orbit), and no pinching ($\|O(q*\gamma)\| = \|q\| = 1$ fixed). $\blacksquare$

**Exercise 8.** $\beta(1) - \beta(0) = \int_0^1\beta' = \int_0^1 q|q|$ (inverse SRVF), so
$\beta$ is closed iff $\int_0^1 q|q| = 0$. These are $n$ scalar equations (one per
coordinate), nonlinear in $q$ (because of $|q|$); they define $\mathcal S_c = \{q\in
\mathcal S : \int q|q| = 0\}$, a codimension-$n$ submanifold of the sphere. $\blacksquare$

**Exercise 9.** Karcher mean shape: (1) initialize template $\mu$; (2) align each curve to
$\mu$ over $SO(n)\times\Gamma$ (Procrustes + DP), giving aligned SRVFs $\tilde q_i$; (3)
average $\bar q = \frac1n\sum\tilde q_i$ and **project to the (pre)shape sphere** $\mathcal
S$ (normalize) — or to $\mathcal S_c$ for closed curves; (4) update $\mu = Q^{-1}(\bar q)$;
iterate. It differs from the scalar elastic mean (Chapter 18) by (a) the larger alignment
group (rotation added), and (b) the projection onto the sphere/closed-curve manifold after
averaging (scale/closure constraints), absent in the flat scalar amplitude space.
$\blacksquare$

**Exercise 10.** A circle and an equal-length ellipse have the *same length* (so no scaling
is used — both already on $\mathcal S$ with matched norm) but *different curvature
profiles* (the ellipse's curvature varies; the circle's is constant). Optimal alignment
rotates the ellipse to match orientation and warps to best match the curvature pattern, but
no warping can equate a varying curvature with a constant one, so a positive residual
remains: $d_{\mathrm{shape}} > 0$, yet small for a nearly-circular ellipse (curvatures
close) and growing with eccentricity. Scaling is unused because lengths already match.
$\blacksquare$

---

← [Chapter 18: Statistics in the elastic framework](18_elastic_statistics.md) · [README](README.md)

*— End of the book. —*
