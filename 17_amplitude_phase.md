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
