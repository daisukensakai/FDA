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
