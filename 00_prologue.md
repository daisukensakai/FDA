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
