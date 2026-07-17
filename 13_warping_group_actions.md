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
