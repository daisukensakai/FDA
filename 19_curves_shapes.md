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
