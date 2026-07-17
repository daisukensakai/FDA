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
