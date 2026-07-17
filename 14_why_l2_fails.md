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
