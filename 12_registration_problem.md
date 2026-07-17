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
