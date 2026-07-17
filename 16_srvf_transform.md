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
