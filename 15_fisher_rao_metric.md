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
