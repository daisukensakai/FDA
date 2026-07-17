# Chapter 1 — Metric Spaces

*The first and most primitive structure: a notion of distance. From it alone we
get "close," "limit," "continuous," "complete," and "compact" — the four words on
which all of analysis, and all of functional data analysis, ultimately rests. We
develop each one, prove the facts we will reuse for the rest of the book, and meet
the two phenomena that make infinite dimensions different from $\mathbb{R}^n$:
metrics that genuinely disagree, and spaces with holes in them.*

**Prerequisites.** The [Prologue](00_prologue.md); undergraduate real analysis
(sequences, $\varepsilon$–$\delta$ limits, the completeness of $\mathbb{R}$,
uniform convergence, the Riemann integral). §8 additionally uses the arithmetic
of complex numbers and the basic trigonometric facts (the Pythagorean identity,
angle addition, the derivatives of $\sin$ and $\cos$, and that $\cos t = 1$
exactly when $t \in 2\pi\mathbb{Z}$). Nothing else.

> **The spine of the chapter.** Three results carry the weight. **Completeness**
> (§5) is the property that limits of our approximations stay inside the space —
> without it, estimators and series may converge to nothing. The **incompleteness
> of $(C[a,b],d_1)$** (Theorem 5.8) is the single fact that forces the Lebesgue
> spaces of Chapter 5 upon us. And the **failure of compactness in infinite
> dimensions** (Theorem 7.8) is why existence of best fits and mean shapes must
> be re-earned later, by compact operators (Chapter 7). Watch for these three.

---

## 0. Orientation

Every statistical statement about functions is, at bottom, a statement about
*nearness*: an estimate is *near* the truth, a residual is *small*, a sequence of
approximations *converges*. Before we can add functions, measure their angle, or
diagonalize an operator, we must be able to say how far apart two of them are.

The astonishing economy of analysis is that a single function — a *distance* —
suffices to define all four of the foundational notions we need:

$$
\text{distance} \;\Longrightarrow\;
\underbrace{\text{convergence}}_{\S2}
\;\Longrightarrow\;
\underbrace{\text{open/closed, topology}}_{\S3}
\;\Longrightarrow\;
\underbrace{\text{continuity}}_{\S4},
\qquad
\underbrace{\text{completeness}}_{\S5,6},
\quad
\underbrace{\text{compactness}}_{\S7}.
$$

We will need no vector-space structure in this chapter — only a set and a way to
measure distance on it. (We add the vector structure in Chapter 2.) This is
deliberate: it shows exactly how much of analysis is "free," requiring only
distance, and isolates what genuinely needs linearity for later. The chapter
closes (§8) by recording, once and for all, the short list of facts about
complex scalars that Chapters 2 onward will cite.

---

## 1. Metrics and metric spaces

### Definition 1.1 (metric, metric space)
Let $M$ be a non-empty set. A **metric** on $M$ is a function
$d : M \times M \to \mathbb{R}$ such that for all $x,y,z \in M$:

- **(M1) Non-negativity:** $d(x,y) \ge 0$.
- **(M2) Identity of indiscernibles:** $d(x,y) = 0 \iff x = y$.
- **(M3) Symmetry:** $d(x,y) = d(y,x)$.
- **(M4) Triangle inequality:** $d(x,z) \le d(x,y) + d(y,z)$.

The pair $(M,d)$ is a **metric space**. We call the elements of $M$ **points**,
even when — as for us — they are functions.

> **Reading (what each axiom is for).** (M2) says distance separates points:
> distinct objects are genuinely apart, and only an object is at distance $0$ from
> itself. (M3) says distance has no direction. (M4) is the workhorse — it is the
> abstract content of "a detour is never shorter than going straight," and almost
> every estimate in this book is, in the end, an application of it. (M1) is
> actually *implied* by the others (Proposition 1.2), but we keep it for emphasis.

### Proposition 1.2 (non-negativity is automatic)
(M2), (M3), (M4) together imply (M1).

*Proof.* Fix $x,y$. By (M4) with $z = x$: $d(x,x) \le d(x,y) + d(y,x)$. By (M2),
$d(x,x) = 0$; by (M3), $d(y,x) = d(x,y)$. Hence $0 \le 2\,d(x,y)$, i.e.
$d(x,y) \ge 0$. $\blacksquare$

We now meet the metrics that will recur throughout the book — our **running cast**
of spaces.

### Example 1.3 (the real line)
$M = \mathbb{R}$, $d(x,y) = |x-y|$. Axioms (M1)–(M3) are immediate; (M4) is the
ordinary triangle inequality for absolute value, $|a+b|\le|a|+|b|$, applied to
$a = x-y$, $b = y-z$. $\square$

### Example 1.4 (the discrete metric)
On *any* non-empty set $M$, define
$$
d(x,y) = \begin{cases} 0 & x = y,\\ 1 & x \ne y.\end{cases}
$$
(M1)–(M3) are clear. For (M4): if $x = z$ the left side is $0$; if $x \ne z$ the
left side is $1$, and then $x,y,z$ cannot all be equal, so at least one of
$d(x,y), d(y,z)$ is $1$, making the right side $\ge 1$. This shows *every* set
carries a metric — distance is a very weak requirement. $\square$

### Example 1.5 (Euclidean space $\mathbb{R}^n$)
$M = \mathbb{R}^n$, with $x = (x_1,\dots,x_n)$, and
$$
d_2(x,y) = \Big(\textstyle\sum_{i=1}^n (x_i - y_i)^2\Big)^{1/2}.
$$
This is our **finite-dimensional anchor** — the space whose geometry we will
imitate for functions. Axioms (M1)–(M3) are clear; (M4) requires work, which we
do now because the same computation seeds the inner-product geometry of Chapter 3.

### Lemma 1.6 (Cauchy–Schwarz in $\mathbb{R}^n$)
For all $a, b \in \mathbb{R}^n$,
$$
\Big(\sum_{i=1}^n a_i b_i\Big)^2 \;\le\; \Big(\sum_{i=1}^n a_i^2\Big)\Big(\sum_{i=1}^n b_i^2\Big).
$$

*Proof.* The quadratic $q(\lambda) = \sum_{i}(a_i + \lambda b_i)^2 \ge 0$ for all
$\lambda \in \mathbb{R}$. Expanding,
$q(\lambda) = \big(\sum b_i^2\big)\lambda^2 + 2\big(\sum a_i b_i\big)\lambda + \big(\sum a_i^2\big)$.
A real quadratic $A\lambda^2 + B\lambda + C$ with $A \ge 0$ that is non-negative
for all $\lambda$ has discriminant $B^2 - 4AC \le 0$ (if $A>0$; if $A=0$ then all
$b_i=0$ and the claim is $0\le 0$). Thus
$4\big(\sum a_i b_i\big)^2 - 4\big(\sum b_i^2\big)\big(\sum a_i^2\big) \le 0$,
which is the claim. $\blacksquare$

### Proposition 1.7 (triangle inequality in $\mathbb{R}^n$; Minkowski)
Writing $\|x\|_2 = (\sum_i x_i^2)^{1/2}$, we have $\|a + b\|_2 \le \|a\|_2 + \|b\|_2$,
and consequently $d_2$ satisfies (M4).

*Proof.* Expand and apply Lemma 1.6:
$$
\|a+b\|_2^2 = \sum (a_i + b_i)^2 = \|a\|_2^2 + 2\sum a_i b_i + \|b\|_2^2
\le \|a\|_2^2 + 2\|a\|_2\|b\|_2 + \|b\|_2^2 = (\|a\|_2 + \|b\|_2)^2.
$$
Take square roots. For (M4), put $a = x - y$, $b = y - z$, so $a + b = x - z$:
$d_2(x,z) = \|x-z\|_2 \le \|x-y\|_2 + \|y-z\|_2 = d_2(x,y) + d_2(y,z)$. $\blacksquare$

> **Reading.** Two other natural distances on $\mathbb{R}^n$ are
> $d_1(x,y) = \sum_i |x_i - y_i|$ (the "taxicab" distance) and
> $d_\infty(x,y) = \max_i |x_i - y_i|$. Their triangle inequalities follow at once
> from the scalar inequality $|a+b|\le|a|+|b|$ (Exercise 2). All three will
> reappear as the $p$-norms in Chapter 2.

Now the spaces that this book is really about: spaces whose points are functions.

### Example 1.8 (continuous functions, the supremum metric)
Let $C[a,b]$ be the set of continuous functions $f : [a,b] \to \mathbb{R}$.
Because a continuous function on a closed bounded interval is bounded and attains
its bounds (a fact from real analysis we will re-derive as Theorem 7.10), the
quantity
$$
d_\infty(f,g) \;=\; \sup_{t \in [a,b]} |f(t) - g(t)| \;=\; \max_{t\in[a,b]}|f(t)-g(t)|
$$
is a finite real number. (M1)–(M3) are clear. For (M4), fix $t$; then
$|f(t)-h(t)| \le |f(t)-g(t)| + |g(t)-h(t)| \le d_\infty(f,g) + d_\infty(g,h)$.
The right side is an upper bound for $|f(t)-h(t)|$ valid for every $t$, hence it
bounds the supremum: $d_\infty(f,h) \le d_\infty(f,g) + d_\infty(g,h)$. $\square$

> **Reading.** $d_\infty(f,g)$ small means the graphs of $f$ and $g$ are
> *uniformly* close — nowhere do they differ by much. This is the strictest
> everyday notion of "two functions are alike."

### Example 1.9 (continuous functions, the $L^1$ metric)

> **Proof-essential.** Cited in the proof of **Theorem 5.8** ($(C[0,1], d_1)$ is not
> complete).

On the *same* set $C[a,b]$, define instead
$$
d_1(f,g) \;=\; \int_a^b |f(t) - g(t)|\,dt .
$$
The integrand is continuous, hence Riemann-integrable, so $d_1$ is well defined.
(M1) and (M3) are clear. (M4) follows by integrating the pointwise inequality
$|f(t)-h(t)| \le |f(t)-g(t)| + |g(t)-h(t)|$ and using monotonicity and additivity
of the integral. For (M2) we need: if $\int_a^b |f - g| = 0$ with $f-g$
continuous, then $f = g$. Indeed if $f(t_0) \ne g(t_0)$ then $|f-g|$ is continuous
and positive near $t_0$, contributing positive area — so the integral is positive,
a contradiction. (This last step *uses continuity essentially*; drop it and (M2)
fails — a fact that returns to haunt us in Chapter 5.) $\square$

> **Reading.** $d_1(f,g)$ small means $f$ and $g$ are close *on average*: the
> total area between their graphs is small. Crucially, this tolerates large
> disagreements on tiny sets. **Examples 1.8 and 1.9 put two different metrics on
> the very same set of functions.** Whether they define the same notion of
> "convergent sequence" is the question of §2 — and the answer, *no*, is the first
> deep fact of the subject.

### Proposition 1.10 (subspaces; the reverse triangle inequality)
Let $(M,d)$ be a metric space.

1. **(Subspace metric.)** If $S \subseteq M$ is non-empty, then $d$ restricted to
   $S \times S$ is a metric on $S$. Thus *every subset of a metric space is again
   a metric space.*
2. **(Reverse triangle inequality.)** For all $x,y,z$,
   $|\,d(x,z) - d(y,z)\,| \le d(x,y)$.

*Proof.* (1) Axioms (M1)–(M4) hold for all points of $M$, in particular for all
points of $S$. (2) By (M4), $d(x,z) \le d(x,y) + d(y,z)$, so
$d(x,z) - d(y,z) \le d(x,y)$. Swapping $x,y$ (using (M3)) gives
$d(y,z) - d(x,z) \le d(x,y)$. Together these bound the absolute value.
$\blacksquare$

> **Exercise 1.** Verify directly that the discrete metric (Example 1.4) satisfies
> (M1)–(M3), completing the check begun there.
>
> **Exercise 2 (\*necessary).** Show $d_1(x,y) = \sum_i|x_i-y_i|$ and
> $d_\infty(x,y) = \max_i|x_i-y_i|$ are metrics on $\mathbb{R}^n$.
>
> **Exercise 3.** On $C[a,b]$, is $\rho(f,g) = \big|\int_a^b (f-g)\,dt\big|$ a
> metric? Which axiom fails?

---

## 2. Convergence and limits

With distance in hand, "tends to" needs no new idea: a sequence converges if its
distance to the limit shrinks to $0$.

### Definition 2.1 (convergence)
A sequence $(x_n)_{n\ge1}$ in a metric space $(M,d)$ **converges** to $x \in M$,
written $x_n \to x$ or $\lim_n x_n = x$, if $d(x_n, x) \to 0$ as $n \to \infty$ in
$\mathbb{R}$; that is, for every $\varepsilon > 0$ there is $N$ with
$d(x_n, x) < \varepsilon$ for all $n \ge N$. A sequence is **convergent** if it
converges to some point of $M$.

> **Note.** The limit must lie in $M$. Completeness — every Cauchy sequence
> converging in $M$ — is not automatic; see §5.

> **Reading.** Convergence in $(M,d)$ is *defined by reduction* to convergence of
> the real sequence $d(x_n,x) \to 0$, which you already understand. Every theorem
> about limits in $M$ is thus, secretly, a theorem about real sequences. This is
> the recurring trick of metric-space analysis.

### Proposition 2.2 (uniqueness of limits)
A sequence in a metric space has at most one limit.

*Proof.* Suppose $x_n \to x$ and $x_n \to x'$. By (M4) and (M3),
$0 \le d(x,x') \le d(x,x_n) + d(x_n,x') \to 0 + 0 = 0$.
So $d(x,x') = 0$, and by (M2), $x = x'$. $\blacksquare$

> **Reading (for the theorist).** Proposition 2.2 is exactly the place axiom (M2)
> earns its keep: without "$d(x,x')=0 \Rightarrow x=x'$," limits could fail to be
> unique. This is the metric-space shadow of the *Hausdorff* separation property
> in general topology.

### Example 2.3 (convergence in $\mathbb{R}^n$ is coordinatewise)

> **Proof-essential.** Cited in the proof of **Theorem 5.6** ($\mathbb{R}^n$ is
> complete).

In $(\mathbb{R}^n, d_2)$, $x^{(k)} \to x$ iff $x^{(k)}_j \to x_j$ for every
coordinate $j \in \{1,\dots,n\}$.

*Proof.* Write $\delta_j^{(k)} = |x_j^{(k)} - x_j|$ and
$M^{(k)} = \max_{1\le j\le n} \delta_j^{(k)}$.

*($\Rightarrow$)* Fix any coordinate index $i$. Then $\delta_i^{(k)}$ is one
nonnegative term in $d_2(x^{(k)}, x)^2 = \sum_{j=1}^n (\delta_j^{(k)})^2$, so
$\delta_i^{(k)} \le d_2(x^{(k)}, x)$. If $d_2(x^{(k)}, x) \to 0$, then
$\delta_i^{(k)} \to 0$; since $i$ was arbitrary, $x_j^{(k)} \to x_j$ for every
$j$.

*($\Leftarrow$)* Each squared gap is at most $(M^{(k)})^2$, so
$d_2(x^{(k)}, x)^2 = \sum_{j=1}^n (\delta_j^{(k)})^2 \le n(M^{(k)})^2$, hence
$d_2(x^{(k)}, x) \le \sqrt{n}\,M^{(k)}$. If $x_j^{(k)} \to x_j$ for each $j$, then
$M^{(k)} \to 0$, so $d_2(x^{(k)}, x) \to 0$. $\square$

### Example 2.4 (convergence in $d_\infty$ is uniform convergence)

> **Proof-essential.** Cited in the proof of **Theorem 5.7** ($(C[a,b], d_\infty)$ is
> complete).

In $(C[a,b], d_\infty)$, $f_n \to f$ means $\sup_t |f_n(t) - f(t)| \to 0$ — which
is precisely the definition of **uniform convergence** $f_n \rightrightarrows f$
from real analysis. So the sup-metric *is* uniform convergence, repackaged as
distance. $\square$

### Example 2.5 (convergence in $d_1$ is convergence in mean)
In $(C[a,b], d_1)$, $f_n \to f$ means $\int_a^b |f_n - f|\,dt \to 0$: the area
between the graphs vanishes. This is **convergence in mean** (the $L^1$ sense).
$\square$

We now reach the crucial demonstration promised in the Prologue: the choice of
metric is not cosmetic. The same sequence of functions can converge under one
metric and *fail to converge* under another.

### Theorem 2.6 (different metrics genuinely disagree)
On $C[0,1]$ there is a sequence that converges to $0$ in $d_1$ but does not
converge to $0$ in $d_\infty$. Hence convergence in $d_1$ does not imply
convergence in $d_\infty$.

*Proof.* Define the **moving spike** $f_n$ (a tent of height $1$ and base width
$2/n$ pushed against the origin):
$$
f_n(t) = \begin{cases}
1 - n t, & 0 \le t \le 1/n,\\
0, & 1/n \le t \le 1.
\end{cases}
$$
Each $f_n$ is continuous, with a peak of height $1$ at $t=0$ falling linearly to
$0$ at $t = 1/n$. Then
$$
d_1(f_n, 0) = \int_0^1 |f_n| \,dt = \int_0^{1/n}(1 - nt)\,dt = \frac{1}{2n} \xrightarrow[n\to\infty]{} 0,
$$
so $f_n \to 0$ in $d_1$. But $d_\infty(f_n, 0) = \sup_t |f_n(t)| = f_n(0) = 1$ for
**every** $n$, so $f_n \not\to 0$ in $d_\infty$ — indeed it stays at distance $1$.
$\blacksquare$

> **Reading (the seed of Part III).** The spike has small *area* but full
> *height*. "Close on average" and "close everywhere" are different demands, and a
> sequence can satisfy one while flouting the other. The data-analytic moral:
> **the metric is a modeling choice.** If your science cares about peaks
> (a contaminant spike in a spectrum, a momentary surge in a signal), $d_1$ will
> declare two curves close that $d_\infty$ — and your science — call far apart.
> Choosing the geometry to match what you care about is the whole program of this
> book, and reaches its climax when we discover that *even $d_\infty$ and $d_1$
> are the wrong rulers for curves that differ in timing* (Chapter 14).
>
> **Exercise 4.** Theorem 2.6 shows $d_1$-convergence does not imply
> $d_\infty$-convergence. Check the reverse: does $f_n \to f$ in $d_\infty$ imply
> $f_n \to f$ in $d_1$ on $C[0,1]$? (Hint: bound $\int_0^1 |f_n - f|\,dt$ by
> $d_\infty(f_n,f)$.) One direction is automatic — which? Conclude that on
> $C[0,1]$, $d_\infty$-convergence is *strictly stronger* than $d_1$-convergence.

---

## 3. Topology and the metric topology

Convergence already lets us do analysis, but a cleaner language — *topology* —
organizes "nearness" into sets. We first give the **general** definition: a topology
is an axiomatic notion of "open set," with no metric in sight. We then show that
every metric *induces* one (Theorem 3.5). The payoff is immediate in §4, where
continuity acquires its most flexible characterization.

### Definition 3.1 (topology, topological space)
A **topology** on a set $X$ is a collection $\tau$ of subsets of $X$ — called the
**open sets** — satisfying:

- **(T1)** $\varnothing \in \tau$ and $X \in \tau$;
- **(T2) arbitrary unions:** if $U_i \in \tau$ for all $i$ in any index set $I$,
  then $\bigcup_{i\in I} U_i \in \tau$;
- **(T3) finite intersections:** if $U_1,\dots,U_k \in \tau$, then
  $U_1 \cap \dots \cap U_k \in \tau$.

The pair $(X,\tau)$ is a **topological space**, and a set $F \subseteq X$ is
**closed** if its complement $X \setminus F$ is open. Nothing here mentions
distance: open sets are merely a distinguished family closed under the operations
(T2)–(T3). The power of the abstraction is that the notions to come — continuity
(§4), compactness (§7), and others such as connectedness — can be phrased through
$\tau$ alone, never mentioning a metric.

> **Reading (why these three axioms).** The asymmetry between (T2) and (T3) —
> *arbitrary* unions but only *finite* intersections — is essential, not a blemish;
> we see concretely why just after Theorem 3.5 ("Why 'finite' in (3)?"). Dually, by
> De Morgan, the closed sets are closed under *arbitrary* intersections and *finite*
> unions.

We now exhibit the source of open sets we actually use — a metric — and show it
induces a topology in the sense of Definition 3.1.

### Definition 3.2 (open ball)
For $x \in M$ and $r > 0$, the **open ball** of radius $r$ about $x$ is
$$
B(x, r) = \{\, y \in M : d(x,y) < r \,\}.
$$
The **closed ball** is $\bar B(x,r) = \{ y : d(x,y) \le r\}$.

### Definition 3.3 (open set, closed set in a metric space)
A set $U \subseteq M$ is **open** if every point of $U$ is the center of some open
ball contained in $U$: for each $x \in U$ there is $r>0$ with $B(x,r) \subseteq U$.
A set $F \subseteq M$ is **closed** if its complement $M \setminus F$ is open.

### Proposition 3.4 (open balls are open)
For every $x$ and $r>0$, the set $B(x,r)$ is open.

*Proof.* Let $y \in B(x,r)$, so $d(x,y) < r$. Put $\rho = r - d(x,y) > 0$. If
$z \in B(y,\rho)$ then, by (M4), $d(x,z) \le d(x,y) + d(y,z) < d(x,y) + \rho = r$,
so $z \in B(x,r)$. Thus $B(y,\rho) \subseteq B(x,r)$, proving openness.
$\blacksquare$

### Theorem 3.5 (a metric induces a topology — the metric topology)
Let $\tau$ be the collection of all open subsets of $(M,d)$ (Definition 3.3). Then
$\tau$ is a topology on $M$ in the sense of Definition 3.1 — the **metric topology**.
Concretely:

1. $\varnothing \in \tau$ and $M \in \tau$;
2. any union $\bigcup_{i \in I} U_i$ of sets in $\tau$ is in $\tau$;
3. any *finite* intersection $U_1 \cap \dots \cap U_k$ of sets in $\tau$ is in $\tau$.

*Proof.* (1) $\varnothing$ is open vacuously; $M$ is open since every ball lies in
$M$. (2) If $x \in \bigcup_i U_i$ then $x \in U_{i_0}$ for some $i_0$; openness of
$U_{i_0}$ gives a ball $B(x,r) \subseteq U_{i_0} \subseteq \bigcup_i U_i$. (3) If
$x \in \bigcap_{j=1}^k U_j$, choose $r_j>0$ with $B(x,r_j) \subseteq U_j$, and set
$r = \min(r_1,\dots,r_k) > 0$; then $B(x,r) \subseteq U_j$ for every $j$, hence
$B(x,r) \subseteq \bigcap_j U_j$. $\blacksquare$

> **Reading (for the theorist — metrizability).** Theorem 3.5 says *every metric
> space is a topological space*, so the metric notions of "open" and "closed" are
> instances of the abstract ones in Definition 3.1. The converse fails: not every
> topology arises from a metric. A topological space whose topology *does* come from
> some metric is called **metrizable**; some important spaces are not (the weak
> topologies of Chapter 6), which is exactly why the general language of Definition
> 3.1 is worth having. We will use topological language where it clarifies, but our
> spaces will almost always be metric.

### Why "finite" in (3)?
Infinite intersections of open sets need not be open: in $\mathbb{R}$,
$\bigcap_{n\ge1} (-\tfrac1n, \tfrac1n) = \{0\}$, which is not open. This is not a
defect; it is the reason closed sets (where the roles of finite/arbitrary swap by
De Morgan) are an independent and necessary notion.

### Definition 3.6 (interior, closure, limit point)
Let $A \subseteq M$.
- The **interior** $A^\circ$ is the union of all open subsets of $A$:
  $$
  A^\circ = \bigcup \{\, U : U \text{ open and } U \subseteq A \,\}.
  $$
- The **closure** $\bar A$ is the intersection of all closed sets containing $A$:
  $$
  \bar A = \bigcap \{\, F : F \text{ closed and } A \subseteq F \,\}.
  $$
- A point $x$ is a **limit point** (or accumulation point) of $A$ if every ball
  $B(x,r)$ contains a point of $A$ other than $x$.

From Definition 3.6, the extremal character of $A^\circ$ and $\bar A$ follows at
once — no ad hoc largest or smallest set is assumed.

### Corollary 3.7 (interior is the largest open subset)
$A^\circ$ is open, $A^\circ \subseteq A$, and is the largest open subset of $A$.

*Proof.* The union is non-empty ($\varnothing \subseteq A$) and open by
Theorem 3.5(2); every open $U \subseteq A$ lies in it. $\blacksquare$

### Corollary 3.8 (closure is the smallest closed superset)
$\bar A$ is closed, $A \subseteq \bar A$, and is the smallest closed set containing
$A$.

*Proof.* The intersection is non-empty ($A \subseteq M$ and $M$ is closed). Its
complement is a union of open sets $M\setminus F$, hence open. $\blacksquare$

### Corollary 3.9 (interior via balls)
$x \in A^\circ$ iff $B(x,r) \subseteq A$ for some $r>0$.

*Proof.* Open balls are open (Proposition 3.4); conversely, any open $U$ with
$x \in U \subseteq A$ contains some $B(x,r)$ (Definition 3.3). $\blacksquare$

In a metric space, closeness can always be detected by sequences — a convenience
not available in general topological spaces, and one we will lean on constantly.

### Proposition 3.10 (sequential description of closure and closedness)
Let $A \subseteq M$.
1. $A$ is closed if and only if it contains the limit of every convergent
   sequence of its points: $a_n \in A,\ a_n \to x \implies x \in A$.
2. $x \in \bar A$ if and only if there is a sequence $(a_n)$ in $A$ with
   $a_n \to x$.

*Proof.* (1) ($\Rightarrow$) Let $A$ be closed, $a_n \in A$, $a_n \to x$. If $x \notin A$,
then $x$ lies in the open set $M\setminus A$, so some $B(x,r) \subseteq M\setminus
A$; but $a_n \to x$ forces $a_n \in B(x,r)$ for large $n$, contradicting
$a_n \in A$. Hence $x \in A$. ($\Leftarrow$) Suppose $A$ contains all such limits;
we show $M \setminus A$ is open. If not, some $x \in M\setminus A$ has every
$B(x,1/n)$ meeting $A$, giving $a_n \in A \cap B(x,1/n)$ with $a_n \to x$; by
hypothesis $x \in A$, contradiction. So $M\setminus A$ is open and $A$ is closed.

(2) ($\Leftarrow$) Suppose $a_n \in A$, $a_n \to x$. Any closed set
$F \supseteq A$ contains all the $a_n$ and, being closed, their limit $x$
(by part 1); since $\bar A$ is such an $F$,
$x \in \bar A$. ($\Rightarrow$) Suppose $x \in \bar A$. We claim every ball
$B(x,1/n)$ meets $A$. If some $B(x,1/n_0)$ missed $A$, then $A \subseteq M
\setminus B(x,1/n_0)$, which is closed (complement of an open ball) and excludes
$x$; this closed set would then contain $\bar A \ni x$ — contradiction. So pick
$a_n \in A \cap B(x,1/n)$; then $d(a_n,x) < 1/n \to 0$, i.e. $a_n \to x$.
$\blacksquare$

### Corollary 3.11 (closure via balls)
Let $A \subseteq M$ and $x \in M$. Then $x \in \bar A$ if and only if for every
$r>0$, the ball $B(x,r)$ contains a point of $A$.

*Proof.* ($\Rightarrow$) If $x \in \bar A$, the proof of Proposition 3.10(2) shows
that each $B(x,1/n)$ meets $A$; hence every $B(x,r)$ does. ($\Leftarrow$) If every
$B(x,r)$ meets $A$, pick $a_n \in A \cap B(x,1/n)$; then $a_n \to x$, so
Proposition 3.10(2) gives $x \in \bar A$. $\blacksquare$

### Definition 3.12 (dense subset)
A subset $D \subseteq X$ of a topological space $(X,\tau)$ is **dense** in $X$
if $\bar D = X$ (equivalently, $X \subseteq \bar D$). In a metric space, by
Corollary 3.11, $D$ is dense in $X$ if and only if every ball $B(x,r)$ contains a
point of $D$.

### Definition 3.13 (subspace topology)
Let $(X,\tau)$ be a topological space and $S \subseteq X$. The **subspace
topology** on $S$ is
$$
\tau_S = \{\, U \cap S : U \in \tau \,\}.
$$
A set $V \subseteq S$ is **open in $S$** (or open *relative to* $S$) if $V \in \tau_S$.

### Lemma 3.14 (equality of topologies)
Two topologies $\tau$ and $\sigma$ on the same set $X$ are equal if and only if
every $\tau$-open set is $\sigma$-open and every $\sigma$-open set is $\tau$-open.

*Proof.* By definition, $\tau = \sigma$ if and only if $\tau \subseteq \sigma$ and
$\sigma \subseteq \tau$, i.e. each open set of either topology is open in the
other. $\blacksquare$

### Proposition 3.15 (subspace topology in a metric space)
Let $(M,d)$ be a metric space and $S \subseteq M$ non-empty. Equip $S$ with the
restricted metric $d|_{S \times S}$ (Proposition 1.10). Then the metric topology
on $(S,d|_{S \times S})$ coincides with the subspace topology inherited from
$(M,d)$.

*Proof.* By Lemma 3.14, it suffices to show that every open set in one topology is
open in the other.

*Subspace-open $\Rightarrow$ metric-open on $S$.* Let $V \subseteq S$ be open in
the subspace topology. Then $V = U \cap S$ for some open $U \subseteq M$. Fix
$x \in V$; pick $r>0$ with $B(x,r) \subseteq U$. The set $B(x,r) \cap S$ is open
in the metric topology on $S$ (it is a metric ball in $S$), and
$x \in B(x,r) \cap S \subseteq U \cap S = V$. So $V$ is a union of sets open in
the metric topology on $S$, hence is metric-open on $S$.

*Metric-open on $S$ $\Rightarrow$ subspace-open.* Let $V \subseteq S$ be open in
the metric topology on $S$. For each $x \in V$ choose $r_x>0$ with
$B(x,r_x) \cap S \subseteq V$ (metric ball in $S$). Each $B(x,r_x)$ is open in
$M$, so $B(x,r_x) \cap S$ is open in the subspace topology; thus
$V = \bigcup_{x \in V} B(x,r_x) \cap S$ is subspace-open. $\blacksquare$

### Definition 3.16 (topological basis)
Let $(X,\tau)$ be a topological space. A family $\mathcal{B} \subseteq \tau$ is a
**basis** (or **base**) for $\tau$ if every open set is a union of members of
$\mathcal{B}$:
$$
U \in \tau \quad\Longrightarrow\quad U = \bigcup_{\substack{B \in \mathcal{B}\\ B \subseteq U}} B.
$$

### Lemma 3.17 (basis criterion)
A family $\mathcal{B} \subseteq \tau$ is a basis if and only if for every open $U$ with $x \in U$, there exists $B \in \mathcal{B}$ with
$x \in B \subseteq U$.

*Proof.* ($\Rightarrow$) If $U$ is open and $x \in U$, write
$U = \bigcup_{B \subseteq U} B$; some $B$ containing $x$ lies in the union.
($\Leftarrow$) If $U$ is open, for each $x \in U$ pick $B_x \in \mathcal{B}$ with
$x \in B_x \subseteq U$. Then $U = \bigcup_{x \in U} B_x$ is a union of basis
elements. $\blacksquare$

### Definition 3.18 (separable, second countable)
A topological space $(X,\tau)$ is **separable** if it has a countable dense
subset (Definition 3.12). It is **second countable** if it has a countable basis
for $\tau$.

### Proposition 3.19 (a dense set gives a countable basis in a metric space)
Let $(M,d)$ be a metric space and $D = \{q_j\}_{j \ge 1} \subseteq M$ a dense subset.
Then
$$
\mathcal{B} = \{\, B(q_j, 1/m) : j,m \ge 1 \,\}
$$
is a countable basis for the metric topology on $M$.

*Proof.* Countability is clear. For Lemma 3.17, fix open $U$ and $x \in U$, and
choose $r>0$ with $B(x,r) \subseteq U$. By the Archimedean property pick $m \ge 1$
with $1/m < r/2$, and then by density pick $q_j \in D$ with $d(x,q_j) < 1/m$. Then
$x \in B(q_j,1/m)$, and for any $y \in B(q_j,1/m)$,
$$
d(y,x) \le d(y,q_j) + d(q_j,x) < \tfrac1m + \tfrac1m = \tfrac2m < r,
$$
so $y \in B(x,r) \subseteq U$. Thus $x \in B(q_j,1/m) \subseteq U$. $\blacksquare$

### Corollary 3.20 (separable metric spaces are second countable)
A separable metric space is second countable.

*Proof.* A dense countable subset yields the countable basis of Proposition 3.19.
$\blacksquare$

### Proposition 3.21 (Lindelöf: second countable spaces)
If $(X,\tau)$ is second countable, then every open cover of $X$ has a countable
subcover.

*Proof.* Let $\mathcal{B}=\{B_n\}_{n \ge 1}$ be a countable basis and
$\{U_\alpha\}_\alpha$ an open cover of $X$. Let
$$
N = \{\, n \ge 1 : B_n \subseteq U_\alpha \text{ for some } \alpha \,\},
$$
and for each $n \in N$ choose one index $\alpha(n)$ with $B_n \subseteq
U_{\alpha(n)}$. The family $\{U_{\alpha(n)}\}_{n \in N}$ is countable; it remains to
check it covers $X$. Given $x \in X$, pick $\alpha$ with $x \in U_\alpha$. Since
$U_\alpha$ is open, Lemma 3.17 supplies some $B_n$ with $x \in B_n \subseteq
U_\alpha$; this $n$ lies in $N$, and $x \in B_n \subseteq U_{\alpha(n)}$. Hence
$\{U_{\alpha(n)}\}_{n \in N}$ is a countable subcover. $\blacksquare$

> **Remark (countable choice).** Selecting one $\alpha(n)$ for each $n \in N$ is an
> instance of **countable choice** (AC$_\omega$), since $N$ is countable. In
> concrete arguments the cover is usually given with a countable index set, and one
> may then take, for each $n \in N$, the least index $\alpha$ with $B_n \subseteq
> U_\alpha$ — no choice axiom needed.

### Example 3.22 (closed balls are closed)

> **Proof-essential.** Cited in the proof of **Theorem 7.8** (the closed unit ball of
> $C[0,1]$ is not compact).

$\bar B(x,r)$ is closed: if
$a_n \in \bar B(x,r)$ and $a_n \to y$, then by continuity of distance
(Example 4.3 below, or directly via the reverse triangle inequality)
$d(x,y) = \lim_n d(x,a_n) \le r$, so $y \in \bar B(x,r)$. By Proposition 3.10(1),
it is closed. $\square$

> **Exercise 5.** In $\mathbb{R}$ with the usual metric, find $A^\circ$, $\bar A$,
> and the set of limit points for $A = (0,1] \cup \{2\}$.
>
> **Exercise 6.** Show that in the discrete metric (Example 1.4), *every* subset is
> both open and closed, and a sequence converges iff it is eventually constant.

---

## 4. Continuity

### Definition 4.1 (continuity)
Let $(M, d_M)$ and $(N, d_N)$ be metric spaces. A map $f : M \to N$ is
**continuous** if the preimage of every open set is open: for every open
$U \subseteq N$, the set $f^{-1}(U)$ is open in $M$.

> **Remark.** This definition never mentions $\delta$, $\varepsilon$, or even the
> metrics — it depends only on which sets are open. It is therefore the definition
> of continuity for maps between arbitrary *topological spaces*; metric spaces are
> a special case. That continuity is ultimately a statement about open sets, not
> numbers, is one of the clarifying gifts of topology.

The $\varepsilon$–$\delta$ and sequential formulations familiar from analysis are
equivalent characterisations specific to the metric setting.

### Proposition 4.2 ($\varepsilon$–$\delta$ and sequential characterisations)
For $f : M \to N$ between metric spaces, the following are equivalent:
1. $f$ is continuous (Definition 4.1);
2. **($\varepsilon$–$\delta$)** for every $x_0 \in M$ and $\varepsilon > 0$ there
   is $\delta > 0$ such that $d_M(x, x_0) < \delta \implies d_N(f(x), f(x_0)) <
   \varepsilon$;
3. **(sequential)** $x_n \to x$ in $M$ implies $f(x_n) \to f(x)$ in $N$.

We say $f$ is **continuous at $x_0$** if condition (2) holds at that specific
point; thus $f$ is continuous iff it is continuous at every point.

*Proof.* **(1 $\Rightarrow$ 2).** Fix $x_0$ and $\varepsilon>0$. The ball
$B(f(x_0),\varepsilon)$ is open in $N$ (Proposition 3.4), so
$f^{-1}(B(f(x_0),\varepsilon))$ is open in $M$ and contains $x_0$; hence it
contains some $B(x_0,\delta)$, which says exactly $d_M(x,x_0)<\delta \Rightarrow
d_N(f(x),f(x_0))<\varepsilon$.

**(2 $\Rightarrow$ 1).** Let $U \subseteq N$ be open and $x \in f^{-1}(U)$, so
$f(x) \in U$; pick $\varepsilon>0$ with $B(f(x),\varepsilon) \subseteq U$.
Condition (2) at $x$ gives $\delta$ with $f(B(x,\delta)) \subseteq
B(f(x),\varepsilon) \subseteq U$, i.e. $B(x,\delta) \subseteq f^{-1}(U)$. So
$f^{-1}(U)$ is open.

**(2 $\Rightarrow$ 3).** Let $x_n \to x$ and $\varepsilon>0$. Choose $\delta$ from
(2) at $x$; since $x_n \to x$, eventually $d_M(x_n,x)<\delta$, hence
$d_N(f(x_n),f(x))<\varepsilon$. So $f(x_n)\to f(x)$.

**(3 $\Rightarrow$ 2).** Contrapositive: suppose (2) fails at some $x$. Then some
$\varepsilon>0$ resists every $\delta$; taking $\delta = 1/n$ gives points $x_n$
with $d_M(x_n,x)<1/n$ but $d_N(f(x_n),f(x)) \ge \varepsilon$. Then $x_n \to x$
while $f(x_n) \not\to f(x)$, contradicting (3). $\blacksquare$

### Example 4.3 (distance is continuous)

> **Proof-essential.** Cited in **Example 3.22** (closed balls are closed), which
> supports **Theorem 7.8**.

For fixed $a$, the map $x \mapsto d(a,x)$ from $M$ to $\mathbb{R}$ is continuous:
by the reverse triangle inequality (Proposition 1.10), $|d(a,x) - d(a,x')| \le
d(x,x')$, so $x_n \to x$ gives $d(a,x_n) \to d(a,x)$. (This justified the limit
step in Example 3.22.) $\square$

### Example 4.4 (evaluation: continuous in $d_\infty$, discontinuous in $d_1$)

> Cited in the solution of **Exercise 10** and in Chapter 5 (§5), where the
> discontinuity is traced to its source; the seed of Chapter 8 (RKHS).

Fix $t_0 \in [a,b]$ and consider the **evaluation functional**
$\operatorname{ev}_{t_0} : C[a,b] \to \mathbb{R}$, $\operatorname{ev}_{t_0}(f) =
f(t_0)$.
- On $(C[a,b], d_\infty)$ it is continuous. We verify the $\varepsilon$–$\delta$
  condition of Proposition 4.2(2) at an arbitrary $f \in C[a,b]$: for every
  $\varepsilon>0$, take $\delta = \varepsilon$. If $d_\infty(g,f) < \delta$, then
  $|\operatorname{ev}_{t_0}(g) - \operatorname{ev}_{t_0}(f)|
  = |g(t_0) - f(t_0)| \le \sup_t |g(t)-f(t)| = d_\infty(g,f) < \varepsilon$.
  In fact $\operatorname{ev}_{t_0}$ is **Lipschitz** with constant $1$, since the
  same inequality holds with $\varepsilon$ replaced by $d_\infty(g,f)$.
- On $(C[a,b], d_1)$ it is **discontinuous**. Using the moving spikes of
  Theorem 2.6 (with $t_0 = 0$): here $f_n \to 0$ means $d_1(f_n,0) \to 0$
  (Theorem 2.6 computes $\int|f_n| = 1/(2n) \to 0$), so the limit **in this
  space** is the continuous zero function. Pointwise the spikes suggest a step
  "$1$ at $t=0$, $0$ elsewhere," but that function is not in $C[a,b]$, and in
  $d_1$ it is indistinguishable from $0$ anyway (they differ only on a set of
  measure zero). Yet $\operatorname{ev}_0(f_n) = f_n(0) = 1 \not\to 0 =
  \operatorname{ev}_0(0)$: $d_1$ declares $f_n$ close to $0$, but evaluation at
  $t=0$ does not. By Proposition 4.2(3), $\operatorname{ev}_0$ is not continuous
  on $(C[a,b], d_1)$.

$\square$

> **Reading (a preview of the whole subject).** "Read off the value at a point"
> sounds like the most innocent operation imaginable, yet on $(C[a,b],d_1)$ it is
> discontinuous: two functions can be close in $d_1$ yet have wildly different
> values at $t_0$. This is impossible in $\mathbb{R}^n$, where every linear map is
> continuous, and it is our first real taste of infinite-dimensional life
> (developed systematically in Chapter 6). The desire for spaces in which
> evaluation *is* continuous singles out the **reproducing kernel Hilbert spaces**
> of Chapter 8.

### Definition 4.5 (isometry, homeomorphism, equivalent metrics)
A bijection $f : M \to N$ is:
- an **isometry** if $d_N(f(x),f(y)) = d_M(x,y)$ for all $x,y$ (it preserves
  distance exactly);
- a **homeomorphism** if $f$ and $f^{-1}$ are both continuous (it preserves the
  topology — open sets, convergence, continuity — but not necessarily distances).

Two metrics $d, d'$ on the *same* set $M$ are **topologically equivalent** if the
identity map $(M,d) \to (M,d')$ is a homeomorphism, i.e. they have the same open
sets (equivalently, the same convergent sequences).

### Example 4.6 (equivalent metrics need not be equal)
On any metric space, $d'(x,y) = \min(d(x,y), 1)$ is a metric (Exercise 7)
topologically equivalent to $d$: for $\varepsilon<1$, $d$-balls and $d'$-balls of
radius $\varepsilon$ coincide, so the same sequences converge. Yet $d'$ is bounded
and $d$ may not be — *distances differ, topology agrees.* By contrast, Theorem 2.6
shows $d_\infty$ and $d_1$ on $C[0,1]$ are **not** topologically equivalent: they
disagree about which sequences converge. $\square$

### Proposition 4.7 (homeomorphisms preserve open and closed sets)
Let $f : M \to N$ be a homeomorphism. For every $A \subseteq M$: $A$ is closed in
$M$ if and only if $f(A)$ is closed in $N$, and $A$ is open in $M$ if and only if
$f(A)$ is open in $N$.

*Proof.* We first show $f$ maps closed sets to closed sets. Suppose $C \subseteq M$
is closed; we verify $f(C)$ is closed by the sequential criterion (Proposition
3.10(1)). Suppose $(y_n) \subseteq f(C)$ with $y_n \to y$ in $N$, and write
$y_n = f(x_n)$ with $x_n \in C$. Since $f^{-1}$ is continuous, applying it to
$y_n \to y$ gives $x_n = f^{-1}(y_n) \to f^{-1}(y) =: x$ (sequential continuity,
Proposition 4.2). The points $x_n$ lie in the closed set $C$, so its limit
satisfies $x \in C$ (Proposition 3.10(1)); hence $y = f(x) \in f(C)$. By
Proposition 3.10(1), $f(C)$ is closed.

Applying this to the homeomorphism $f^{-1} : N \to M$ shows $f^{-1}$ likewise maps
closed sets to closed sets; so if $f(A)$ is closed then $A = f^{-1}(f(A))$ is
closed (using that $f$ is a bijection, Definition 4.5), which is the converse.
This proves the closed-set equivalence. For open sets, $f$ being a bijection gives
$f(M \setminus A) = N \setminus f(A)$: if $A$ is open then $M \setminus A$ is
closed (Definition 3.3), so $N \setminus f(A)$ is closed by the closed-set case,
i.e. $f(A)$ is open; the converse follows the same way through $f^{-1}$.
$\blacksquare$

### Corollary 4.8 (Lipschitz maps are continuous)
A map $f : M \to N$ between metric spaces is **Lipschitz** if there is a constant
$L \ge 0$ with $d_N(f(x), f(y)) \le L\, d_M(x, y)$ for all $x, y \in M$. Every
Lipschitz map is continuous.

*Proof.* We verify the $\varepsilon$–$\delta$ condition of Proposition 4.2(2) at an
arbitrary $x_0 \in M$. Suppose $\varepsilon > 0$. If $L = 0$ then
$d_N(f(x), f(x_0)) \le 0 < \varepsilon$ for every $x$, so any $\delta > 0$ works.
If $L > 0$, take $\delta = \varepsilon / L$: whenever $d_M(x, x_0) < \delta$,
$$
d_N(f(x), f(x_0)) \le L\, d_M(x, x_0) < L\delta = \varepsilon .
$$
In either case Proposition 4.2(2) holds at $x_0$; as $x_0$ was arbitrary, $f$ is
continuous (Proposition 4.2). $\blacksquare$

> **Exercise 7.** Verify $d' = \min(d,1)$ satisfies (M4). (Hint: consider cases
> according to whether the terms exceed $1$.)
>
> **Exercise 8.** Show that an isometry is automatically a homeomorphism, but a
> homeomorphism need not be an isometry (give an example on $\mathbb{R}$).

---

## 5. Completeness

We now reach the property that decides whether a space is fit for analysis at all.
The trouble is that Definition 2.1 of convergence *names the limit*: to say
$x_n \to x$ we must already possess $x$. But when constructing a function as a
limit of approximations — a Fourier series, a spline fit, an iterative estimate —
we typically do **not** have the limit in advance; we only know the terms are
bunching together. We need an *internal* test for convergence.

### Definition 5.1 (Cauchy sequence)
A sequence $(x_n)$ in $(M,d)$ is **Cauchy** if for every $\varepsilon>0$ there is
$N$ such that $d(x_m, x_n) < \varepsilon$ for all $m,n \ge N$. (The terms become
arbitrarily close *to each other* — no limit is named.)

### Proposition 5.2 (convergent $\Rightarrow$ Cauchy)
Every convergent sequence is Cauchy.

*Proof.* If $x_n \to x$, given $\varepsilon>0$ pick $N$ with $d(x_n,x) <
\varepsilon/2$ for $n \ge N$. Then for $m,n \ge N$, by (M4),
$d(x_m,x_n) \le d(x_m,x) + d(x,x_n) < \varepsilon$. $\blacksquare$

### Lemma 5.3 (Cauchy + convergent subsequence)
If $(x_n)$ is Cauchy in $(M,d)$ and a subsequence $x_{n_k} \to x$, then $x_n \to x$
(to the same limit).

> **Proof-essential.** Cited in the proof of **Theorem 7.6** (compact $\iff$
> sequentially compact) and **Ch. 2, Theorem 4.3** (absolute-convergence criterion
> for completeness).

*Proof.* Given $\varepsilon>0$, pick $N$ with $d(x_m,x_n)<\varepsilon/2$ for
$m,n\ge N$, and pick $k$ with $n_k\ge N$ and $d(x_{n_k},x)<\varepsilon/2$. Then for
$n\ge N$, by (M4), $d(x_n,x)\le d(x_n,x_{n_k})+d(x_{n_k},x)<\varepsilon$.
$\blacksquare$

The converse — that every Cauchy sequence converges — is **not** automatic, and
its truth is precisely the property we want.

### Definition 5.4 (complete metric space)
$(M,d)$ is **complete** if every Cauchy sequence in $M$ converges to a point of
$M$. Symbolically,
$$
(M,d) \text{ is complete}
\;\Longleftrightarrow\;
\forall\,(x_n) \subseteq M:\;
\Big(\forall\,\varepsilon>0\;\exists\,N\;\forall\,m,n\ge N:\; d(x_m,x_n)<\varepsilon\Big)
\Longrightarrow
\Big(\exists\,x\in M:\; d(x_n,x)\to 0\Big).
$$
(The hypothesis is “$(x_n)$ is Cauchy” (Definition 5.1); the conclusion is
“$x_n \to x$ in $M$” (Definition 2.1).)

> **Reading.** A complete space has "no holes": any sequence that *deserves* to
> converge (its terms cluster) actually does, and lands inside the space.
> Incompleteness means a sequence can aim at a target that is missing — the limit
> exists in some larger world but not here.

### Example 5.5 ($\mathbb{Q}$ is incomplete; $\mathbb{R}$ is complete)

> **Proof-essential.** Cited in the proof of **Theorem 5.7** ($(C[a,b], d_\infty)$ is
> complete).

In $\mathbb{Q}$ with $d(x,y)=|x-y|$, the decimal truncations of $\sqrt 2$,
$x_n = 1.41421\ldots$ ($n$ digits), are Cauchy but converge to $\sqrt 2 \notin
\mathbb{Q}$: a hole. That $\mathbb{R}$ *is* complete is the defining property of
the reals from your analysis course (equivalent to the least-upper-bound axiom);
we take it as known. $\square$

### Theorem 5.6 ($\mathbb{R}^n$ is complete)
$(\mathbb{R}^n, d_2)$ is complete.

*Proof.* Let $(x^{(k)})$ be Cauchy in $\mathbb{R}^n$. For each coordinate $i$,
$|x^{(k)}_i - x^{(\ell)}_i| \le d_2(x^{(k)}, x^{(\ell)})$, so $(x^{(k)}_i)_k$ is
Cauchy in $\mathbb{R}$, hence converges to some $x_i$ (completeness of
$\mathbb{R}$). Let $x = (x_1,\dots,x_n)$. By Example 2.3, coordinatewise
convergence is convergence in $d_2$, so $x^{(k)} \to x \in \mathbb{R}^n$.
$\blacksquare$

The pattern of Theorem 5.6 — Cauchy in the space forces Cauchy in a known
complete space, then reassemble the limit and check it lives in the space — is the
template for every completeness proof below.

### Theorem 5.7 ($(C[a,b], d_\infty)$ is complete)
The space of continuous functions with the supremum metric is complete.

*Proof.* By Definition 5.4 we must show: every $d_\infty$-Cauchy sequence
$(f_n)$ in $C[a,b]$ converges in $d_\infty$ to some $f \in C[a,b]$ (Definition
2.1: $d_\infty(f_n,f) \to 0$).

Let $(f_n)$ be $d_\infty$-Cauchy. We build a limit function $f$, prove $f_n \to f$
in $d_\infty$, and verify $f \in C[a,b]$.

**Step 1 (define a candidate limit pointwise).** Fix $t \in [a,b]$. For all
$m,n$, $|f_n(t) - f_m(t)| \le d_\infty(f_n,f_m)$ (as in Example 2.4: one value is
bounded by the sup). Since $(f_n)$ is Cauchy, $(f_n(t))_n$ is Cauchy in
$\mathbb{R}$, hence convergent (completeness of $\mathbb{R}$, Example 5.5). Define
$$
f(t) := \lim_{n\to\infty} f_n(t).
$$
This defines a function $f : [a,b] \to \mathbb{R}$ (not yet known to be
continuous or to be the $d_\infty$-limit).

**Step 2 ($f_n \to f$ in $d_\infty$).** Let $\varepsilon > 0$. Because
$(f_n)$ is Cauchy, choose $N$ with $d_\infty(f_n,f_m) < \varepsilon$ for all
$m,n \ge N$ (Definition 5.1). Fix $n \ge N$ and $t \in [a,b]$. Suppose $\eta>0$.
By the definition of $f(t)$ choose $m \ge N$ large enough that
$|f_m(t) - f(t)| < \eta$. Then, by the triangle inequality in $\mathbb{R}$,
$$
|f_n(t) - f(t)|
\le |f_n(t) - f_m(t)| + |f_m(t) - f(t)|
< \varepsilon + \eta.
$$
Since $\eta$ was arbitrary, $|f_n(t) - f(t)| \le \varepsilon$. Because $t$ was
arbitrary, $\sup_{t \in [a,b]} |f_n(t) - f(t)| \le \varepsilon$, i.e.
$d_\infty(f_n,f) \le \varepsilon$, for all $n \ge N$. Hence $d_\infty(f_n,f) \to
0$ (Definition 2.1), so $f_n \to f$ in $d_\infty$ — uniform convergence, in the
sense of Example 2.4.

**Step 3 ($f \in C[a,b]$).**

*What is to be shown.* By Proposition 4.2(2) (with $M = [a,b]$ carrying $|y-x|$,
$N = \mathbb{R}$ carrying $|s-t|$), $f \in C[a,b]$ exactly when $f$ is continuous
at each $x_0 \in [a,b]$, i.e. when
$$
\forall\, x_0 \in [a,b]\;\forall\,\varepsilon>0\;\exists\,\delta>0:\quad
|y - x_0| < \delta \implies |f(y) - f(x_0)| < \varepsilon.
\tag{$\ast$}
$$
We prove $(\ast)$.

*Deduction.* Fix $x_0 \in [a,b]$ and $\varepsilon > 0$. Since $d_\infty(f_n,f) \to
0$ by Step 2, choose $n$ with $d_\infty(f_n,f) < \varepsilon/3$; then
$|f_n(t) - f(t)| < \varepsilon/3$ for every $t \in [a,b]$. This $f_n$ is
continuous at $x_0$, so by Proposition 4.2(2) there is $\delta > 0$ with
$$
|y - x_0| < \delta \implies |f_n(y) - f_n(x_0)| < \varepsilon/3.
$$
Now suppose $|y - x_0| < \delta$. Inserting $f_n$ and applying the triangle
inequality in $\mathbb{R}$,
$$
|f(y) - f(x_0)|
\le \underbrace{|f(y) - f_n(y)|}_{<\,\varepsilon/3}
 + \underbrace{|f_n(y) - f_n(x_0)|}_{<\,\varepsilon/3}
 + \underbrace{|f_n(x_0) - f(x_0)|}_{<\,\varepsilon/3}
< \varepsilon,
$$
the first and third terms bounded by $d_\infty(f_n,f) < \varepsilon/3$ and the
middle by the choice of $\delta$.

*Conclusion.* The displayed $\delta$ witnesses the implication in $(\ast)$ at
$x_0$ for the given $\varepsilon$. Since $\varepsilon>0$ and $x_0 \in [a,b]$ were
arbitrary, $(\ast)$ holds, so $f$ is continuous on $[a,b]$; that is, $f \in
C[a,b]$, as was to be shown.

**Conclusion.** The Cauchy sequence $(f_n)$ converges in $d_\infty$ to a point
$f \in C[a,b]$. Therefore $(C[a,b], d_\infty)$ is complete (Definition 5.4).
$\blacksquare$

> **Reading.** Step 3 is the crux: the limit *stays continuous*, so it remains in
> $C[a,b]$. The sup-metric and continuity are compatible. The next theorem shows
> the $L^1$-metric and continuity are **not** — and that single incompatibility
> reshapes the whole book.

### The decisive negative result

### Theorem 5.8 ($(C[0,1], d_1)$ is **not** complete)
Recall (Example 1.9) that on $C[0,1]$,
$$
d_1(f,g) = \int_0^1 |f(t) - g(t)|\,dt .
$$
There is a $d_1$-Cauchy sequence of continuous functions on $[0,1]$ with no limit
in $C[0,1]$.

*Proof.* Define continuous "ramps" climbing from $0$ to $1$ ever more steeply
across the midpoint:
$$
f_n(t) = \begin{cases}
0, & 0 \le t \le \tfrac12,\\[2pt]
n\big(t - \tfrac12\big), & \tfrac12 \le t \le \tfrac12 + \tfrac1n,\\[2pt]
1, & \tfrac12 + \tfrac1n \le t \le 1.
\end{cases}
$$
Let $s$ be the step function $s(t) = 0$ on $[0,\tfrac12]$ and $s(t)=1$ on
$(\tfrac12, 1]$ (note $s \notin C[0,1]$, but $s$ is integrable). The functions
$f_n$ and $s$ agree except on $[\tfrac12, \tfrac12 + \tfrac1n]$, where both lie in
$[0,1]$, so
$$
\int_0^1 |f_n - s|\,dt \le \int_{1/2}^{1/2 + 1/n} 1 \,dt = \frac1n.
$$
*Cauchy:* $d_1(f_n,f_m) \le \int|f_n - s| + \int|s - f_m| \le \tfrac1n + \tfrac1m
\to 0$. So $(f_n)$ is $d_1$-Cauchy. *No continuous limit:* suppose $g \in C[0,1]$
with $d_1(f_n, g) \to 0$. Then
$\int_0^1 |g - s| \le \int|g - f_n| + \int|f_n - s| \to 0$, so $\int_0^1 |g - s| =
0$. On $[0,\tfrac12)$ this forces $\int_0^{1/2}|g| = 0$ with $g$ continuous, hence
$g \equiv 0$ there (by the Example 1.9 argument), and by continuity $g(\tfrac12) =
0$. On $(\tfrac12, 1]$ likewise $g \equiv 1$, and by continuity $g(\tfrac12) = 1$.
Thus $g(\tfrac12) = 0$ and $g(\tfrac12) = 1$ — impossible. So no such $g$ exists.
$\blacksquare$

> **Reading (for the theorist — completeness is a property of the *metric*).**
> The *same set* $C[0,1]$ is complete under $d_\infty$ (Theorem 5.7) and
> incomplete under $d_1$ (Theorem 5.8). Completeness is not a property of a set of
> functions; it is a property of the set *together with its metric*. The
> Cauchy ramps "want" to converge to the step function $s$, but $s$ is the wrong
> kind of object for $C[0,1]$: it is discontinuous. The space is too small for its
> own Cauchy sequences.
>
> **In practice.** This is exactly why the integral-based ($L^2$, $L^1$) function
> spaces that dominate FDA cannot be built from continuous functions alone. To get
> a *complete* space under an integral metric we must (a) enlarge the class of
> functions beyond continuous ones, and (b) upgrade the integral so that limits
> behave — these are the **Lebesgue measurable functions** and the **Lebesgue
> integral** of Chapter 5. The single theorem you have just read is the reason
> measure theory enters this book at all.

> **Exercise 9.** Show $(0,1]$ with the usual metric is incomplete by exhibiting a
> Cauchy sequence with no limit in $(0,1]$. Then show $[0,1]$ *is* complete (use
> that it is closed in the complete space $\mathbb{R}$ — see Proposition 5.9).
>
> **Exercise 10.** Where does the proof of Theorem 5.7 break down if we try to run
> it for $d_1$ in place of $d_\infty$? (Pin the failure to a specific step.)

### Proposition 5.9 (completeness passes to closed subspaces)
Let $(M,d)$ be complete and $S \subseteq M$. Then $(S, d)$ is complete if and only
if $S$ is closed in $M$.

*Proof.* ($\Leftarrow$) Let $S$ be closed and $(x_n)$ Cauchy in $S$. It is Cauchy
in the complete space $M$, so $x_n \to x \in M$; closedness of $S$ and
Proposition 3.10(1) give $x \in S$. ($\Rightarrow$) Let $S$ be complete and
$x \in \bar S$; by Proposition 3.10(2) there are $x_n \in S$ with $x_n \to x$. A
convergent sequence is Cauchy (Proposition 5.2), so by completeness of $S$ it
converges *in $S$*, and by uniqueness of limits (Proposition 2.2) its limit is
$x$; hence $x \in S$. So $\bar S \subseteq S$, i.e. $S$ is closed. $\blacksquare$

---

## 6. Completion: filling the holes

Theorem 5.8 leaves a constructive question: given an incomplete space, can we
always *add* the missing limits to obtain a complete one — without disturbing the
points we already have? Yes, and the construction is the abstract version of
building $\mathbb{R}$ from $\mathbb{Q}$.

### Theorem 6.1 (existence and uniqueness of the completion)

> **⏭️ Proof skippable (statement is load-bearing — keep it).** Later chapters cite
> only the *statement and uniqueness* of the completion (Ch2 §6; Ch5 Cor 7.2, where
> $L^p$ is identified as *the* completion of $C[a,b]$), and $L^p$ is built
> concretely in Ch5 regardless. You may skip the abstract construction proof below,
> but do **not** cut the statement.

For every metric space $(M,d)$ there is a complete metric space
$(\widehat M, \widehat d)$ and an isometry $\iota : M \to \widehat M$ whose image
$\iota(M)$ is **dense** in $\widehat M$ (Definition 3.12).
Moreover, if $(\widehat M', \widehat d')$ is another complete metric space with an
isometry $\iota' : M \to \widehat M'$ and dense image, then there is a **unique
isometry** $\xi : \widehat M \to \widehat M'$ making the diagram commute:
$$
\begin{CD}
M @>\iota>> \widehat M \\
@V{\iota'}VV @VV{\xi}V \\
\widehat M' @= \widehat M'
\end{CD}
\qquad\text{i.e.}\quad \xi \circ \iota = \iota'.
$$
We call $\widehat M$ the **completion** of $M$.

*Proof (sketch — the idea matters more than the bookkeeping).* Call two Cauchy
sequences $(x_n), (y_n)$ in $M$ *equivalent* if $d(x_n,y_n) \to 0$; this is an
equivalence relation (uses (M4)). Let $\widehat M$ be the set of equivalence
classes, and define
$$
\widehat d\big([(x_n)], [(y_n)]\big) = \lim_{n} d(x_n, y_n),
$$
the limit existing because $\big(d(x_n,y_n)\big)$ is Cauchy in $\mathbb{R}$ (by the
reverse triangle inequality) and independent of representatives. One checks
$\widehat d$ is a metric, that $\iota(x) = [(x,x,x,\dots)]$ (constant sequences) is
an isometry, that $\iota(M)$ is dense in $\widehat M$ (Definition 3.12; a class
$[(x_n)]$ is the limit of the constants $\iota(x_n)$), and that $\widehat M$ is complete (a Cauchy sequence of
classes is approximated by constants, which assemble into a representing Cauchy
sequence).

*Uniqueness (categorical view).* Any two completions $(\widehat M,\iota)$ and
$(\widehat M',\iota')$ as above are isometric via a map $\xi$ commuting with the
embeddings of $M$. On the dense subset $\iota(M) \subset \widehat M$, define
$\xi(\iota(x)) := \iota'(x)$; this is a well-defined isometry. A uniformly
continuous map on a dense subset of a complete space extends uniquely to the whole
space, giving $\xi : \widehat M \to \widehat M'$; the extension is still an
isometry, and any other $\xi'$ with $\xi' \circ \iota = \iota'$ must agree with
$\xi$ on $\iota(M)$, hence everywhere. So the completion is **unique up to a
unique** commuting isometry — the usual universal-property formulation: $\widehat
M$ is the "smallest" complete metric space receiving $M$ isometrically, and any
other complete extension of $M$ factors through it. $\blacksquare$

> **Reading (where $L^2$ comes from).** This is the official birth certificate of
> the spaces we will use. The completion of $C[a,b]$ under the $d_1$-metric is the
> Lebesgue space $L^1[a,b]$; under the analogous quadratic metric
> $d_2(f,g) = \big(\int_a^b |f-g|^2\big)^{1/2}$ it is **$L^2[a,b]$**, the central
> Hilbert space of this book (Chapters 3, 5). The "missing limits" we adjoin are
> the (equivalence classes of) Lebesgue-integrable functions. So $L^2$ is not an
> arbitrary definition handed down from on high; it is *forced* — it is the
> smallest complete space containing the continuous functions under the quadratic
> integral metric. (The precise properties we assume of $L^2[a,b]$ before its
> Chapter 5 construction are collected in Assumption 3.3 of Chapter 3.)

---

## 7. Compactness

The last great property. In $\mathbb{R}^n$, "closed and bounded" was the magic
phrase guaranteeing that sequences cluster and continuous functions attain their
extremes — the engine behind existence of solutions, estimators, and optima. We
isolate the property responsible, see that it survives to function spaces in
spirit, but discover it is *much rarer* there. This rarity is the third pillar of
the chapter and a recurring theme of the book.

### Definition 7.1 (open cover, compactness)
An **open cover** of $K \subseteq M$ is a family $\{U_i\}_{i\in I}$ of open sets
with $K \subseteq \bigcup_{i} U_i$. A **subcover** is a subfamily that still
covers $K$. The set $K$ is **compact** if every open cover of $K$ has a *finite*
subcover.

### Definition 7.2 (sequential compactness)
$K \subseteq M$ is **sequentially compact** if every sequence in $K$ has a
subsequence converging to a point of $K$.

These two formulations of "no room to escape" coincide for metric spaces — a
theorem we will use freely in both directions.

### Lemma 7.3 (subsequence vs. balls)
Let $(x_n)$ be a sequence in a metric space $(M,d)$ and $y \in M$. No subsequence
of $(x_n)$ converges to $y$ if and only if there exists $r>0$ such that $B(y,r)$
contains $x_n$ for only finitely many $n$.

*Proof.* ($\Rightarrow$) Suppose, for contradiction, that no such $r$ exists: for
every $k \ge 1$, the ball $B(y,1/k)$ contains $x_n$ for infinitely many $n$.
Choose $n_1$ with $d(x_{n_1},y)<1$. Having chosen $n_{k-1}$, the ball
$B(y,1/k)$ still contains infinitely many indices $n$ (only finitely many $n \le
n_{k-1}$ are excluded), so pick $n_k > n_{k-1}$ with $d(x_{n_k},y)<1/k$.
Inductively $(n_k)$ is strictly increasing and $d(x_{n_k},y)<1/k \to 0$, so
$x_{n_k} \to y$ — a subsequence converging to $y$, contradicting the hypothesis.
($\Leftarrow$) If $B(y,r)$ contains $x_n$ for only finitely many $n$, then every
tail of $(x_n)$ eventually lies outside $B(y,r)$, so no subsequence can converge
to $y$. $\blacksquare$

### Definition 7.4 (bounded set, diameter)
A subset $A \subseteq M$ is **bounded** if it is contained in some open ball:
$A \subseteq B(x_0, R)$ for some $x_0 \in M$ and $R>0$. Its **diameter** is
$$
\operatorname{diam} A = \sup_{x,y \in A} d(x,y) \in [0,\infty].
$$
For non-empty $A$, boundedness is equivalent to $\operatorname{diam} A < \infty$:
if $A \subseteq B(x_0,R)$ then $\operatorname{diam} A \le 2R$ by (M4), and
conversely $A \subseteq B(a,\operatorname{diam} A + 1)$ for any $a \in A$.

### Definition 7.5 (totally bounded)
A subset $K$ of a metric space is **totally bounded** if for every $\varepsilon>0$
there are finitely many points $x_1,\dots,x_n \in K$ with
$K \subseteq \bigcup_{i=1}^n B(x_i,\varepsilon)$. (Such a finite family is an
**$\varepsilon$-net** for $K$.)

### Theorem 7.6 (compact $\iff$ sequentially compact, in metric spaces)
For a subset $K$ of a metric space, compactness and sequential compactness are
equivalent.

*Proof.*

**($\Rightarrow$) Compact $\Rightarrow$ sequentially compact.** Let $K$ be compact
and $(x_n) \subseteq K$. Suppose, for contradiction, that $(x_n)$ has no
subsequence converging to a point of $K$. Then for each $y \in K$ Lemma 7.3
provides $r_y>0$ with $d(x_n,y)<r_y$ for only finitely many $n$. The balls
$\{B(y,r_y):y\in K\}$ cover $K$, so compactness gives a finite subcover
$B(y_1,r_{y_1}),\dots,B(y_k,r_{y_k})$. These together contain $x_n$ for only
finitely many indices $n$ — impossible, since every $x_n$ lies in $K$ and the
sequence is infinite. Hence a convergent subsequence exists.

**($\Leftarrow$) Sequentially compact $\Rightarrow$ compact.** Let $K$ be
sequentially compact. We show $K$ is totally bounded and complete (as a subspace
of $M$), then that these force every open cover to have a finite subcover.

*Step 1 (total boundedness).* We must show that for every $\varepsilon>0$ there is
a finite $\varepsilon$-net for $K$. We argue by contradiction: assume there exists $\varepsilon>0$ where no finite family $\{x_1,\dots,x_n\}\subseteq K$ covers
$K$ by $\varepsilon$-balls.

*Building an $\varepsilon$-separated sequence.* We may assume $K\neq\varnothing$:
if $K=\varnothing$, total boundedness, sequential compactness, and compactness all
hold vacuously, so the theorem is automatic. Pick $x_1\in K$ arbitrarily.
Having chosen $x_1,\dots,x_{n-1}$, the finite set $\{x_1,\dots,x_{n-1}\}$ cannot
be an $\varepsilon$-net (it is finite, and we assumed no finite $\varepsilon$-net
exists), so some $y\in K$ lies outside $\bigcup_{m=1}^{n-1}B(x_m,\varepsilon)$.
Choose $x_n:=y$. Then $d(x_n,x_m)\ge\varepsilon$ for all $m<n$. Repeating this
gives a sequence $(x_n)\subseteq K$ in which any two distinct terms are at least
$\varepsilon$ apart.

*No subsequence can converge.* Let $(x_{n_k})$ be any subsequence. Its terms are
distinct and pairwise at distance $\ge\varepsilon$, so $(x_{n_k})$ is not Cauchy;
since every convergent sequence is Cauchy (Proposition 5.2), it does not converge.
Thus $(x_n)$ has no convergent subsequence, contradicting sequential compactness.
Therefore a finite $\varepsilon$-net exists, and $K$ is totally bounded.

*Step 2 (completeness).* Let $(x_n)$ be Cauchy in $K$. Sequential compactness
gives a subsequence $x_{n_k} \to x \in K$. By Lemma 5.3, $x_n \to x \in K$, so $K$ is complete.

*Step 3 (a countable subcover).* By total boundedness (Step 1), for each $k\ge1$ pick a
finite $(1/k)$-net $\mathcal{N}_k\subseteq K$ and set
$D:=\bigcup_{k\ge1}\mathcal{N}_k$. Then $D$ is countable (a countable union of
finite sets). To see $D$ is dense in $K$ (Definition 3.12), fix $x\in K$
and $r>0$. Choose $k>1/r$ and $q\in\mathcal{N}_k$ with $x\in B(q,1/k)$; then
$q\in D$ and $d(x,q)<1/k<r$, so $B(x,r)\cap D\neq\varnothing$. By Corollary 3.11,
$x\in\bar D$. So $K$ is separable (Definition 3.18).

Equip $K$ with the subspace topology from $(M,d)$ (Definition 3.13); by
Proposition 3.15 this agrees with the metric topology on $(K,d|_{K\times K})$.
Enumerate $D=\{q_j\}_{j\ge1}$. Proposition 3.19 applied to $(K,d|_{K\times K})$
with dense subset $D$ gives a countable basis
$\mathcal{B}=\{B(q_j,1/m): j,m\ge1\}$ for the topology on $K$; thus $K$ is second
countable. Now let $\{U_\alpha\}$ be an open cover of $K$ in $M$ (Definition 7.1).
Then $\{U_\alpha \cap K\}$ is an open cover of $K$ in the subspace topology, since
each $U_\alpha \cap K$ is open in $K$ and $\bigcup_\alpha (U_\alpha \cap K)
= (\bigcup_\alpha U_\alpha) \cap K = K$. By Proposition 3.21 (Lindelöf), there is a
countable subfamily $\{U_{\alpha_n} \cap K\}_{n\ge1}$ still covering $K$. Then
$\{U_{\alpha_n}\}_{n\ge1}$ is a **countable** subcover of the original cover
(renaming $U_{\alpha_n}=:U_n$).

*Step 4 (finite subcover).* Suppose $\{U_n\}_{n\ge1}$ covers $K$ but no finite
subfamily does. Then for each $n$ the set $K\setminus(U_1\cup\cdots\cup U_n)$ is
nonempty; pick $x_n$ there. Sequential compactness gives $x_{n_k}\to x\in K$.
Choose $m$ with $x\in U_m$. Since $U_m$ is open, $B(x,r)\subseteq U_m$ for some
$r>0$. For large $k$, $x_{n_k}\in B(x,r)\subseteq U_m$. But $n_k\ge m$ forces
$x_{n_k}\notin U_m$, contradiction. Hence $U_1,\dots,U_N$ cover $K$ for some
$N$, and $K$ is compact. $\blacksquare$

> **Reading.** The forward direction uses open covers; the converse uses
> sequences until the last step, where total boundedness yields a countable dense
> set, hence a countable basis (Proposition 3.19) and a countable subcover via
> Lindelöf (Proposition 3.21), reducing the problem to a diagonal sequence
> argument. We will use the equivalence as a black box later; the sequential
> formulation is the one that survives in infinite dimensions.

### Theorem 7.7 (Bolzano–Weierstrass / Heine–Borel in $\mathbb{R}^n$)
A subset of $\mathbb{R}^n$ is compact if and only if it is closed and bounded.

*Proof.* ($\Rightarrow$) A compact set is sequentially compact (Theorem 7.6),
hence bounded (else a sequence with $d(x_n, x_0) \to \infty$ has no convergent
subsequence) and closed (a limit of points of $K$ is the limit of a convergent
subsequence, which lies in $K$). ($\Leftarrow$) This is the Bolzano–Weierstrass
theorem from analysis: a bounded sequence in $\mathbb{R}^n$ has a convergent
subsequence (bisect a box containing the sequence repeatedly; one half always
holds infinitely many terms), and if $K$ is closed the limit lies in $K$. So $K$
is sequentially compact, hence compact. $\blacksquare$

Now the surprise the Prologue promised. In infinite dimensions, "closed and
bounded" is **no longer enough** for compactness.

### Theorem 7.8 (the closed unit ball of $C[0,1]$ is not compact)
In $(C[0,1], d_\infty)$, the closed ball $\bar B(0,1) = \{f : d_\infty(f,0) \le 1\}$
is closed and bounded but **not** compact.

*Proof.* Closed (Example 3.22) and bounded (by definition, diameter $\le 2$). For
non-compactness we exhibit a sequence in $\bar B(0,1)$ with no convergent
subsequence. Let $g_n$ be the tent of height $1$ supported on
$[\tfrac{1}{n+1}, \tfrac1n]$:
$$
g_n(t) = \max\!\Big(0,\; 1 - 2(n+1)n\,\big|\,t - c_n\,\big|\Big),
\qquad c_n = \tfrac12\big(\tfrac{1}{n+1} + \tfrac1n\big),
$$
a continuous bump peaking at $1$ at the midpoint $c_n$ of its interval and $0$
outside it. Distinct supports $[\tfrac{1}{n+1},\tfrac1n]$ overlap at most in a
shared endpoint, where both bumps vanish; so for
$n \ne m$ the peak of $g_n$ sits where $g_m = 0$ (and vice versa), giving
$$
d_\infty(g_n, g_m) = \sup_t |g_n(t) - g_m(t)| = 1.
$$
Every $g_n \in \bar B(0,1)$. But any subsequence has all pairwise distances equal
to $1$, so it is not Cauchy, hence (Proposition 5.2) not convergent. Thus no
convergent subsequence exists, and $\bar B(0,1)$ fails sequential compactness;
by Theorem 7.6 it is not compact. $\blacksquare$

> **Reading (for the theorist — why infinite dimension is different).** The
> bumps $g_n$ march off to "different directions" forever without piling up: there
> is endless room to spread out. This is impossible in $\mathbb{R}^n$, where only
> finitely many directions exist and a bounded sequence must crowd together. In
> fact this failure is *characteristic*: a normed space has compact closed unit
> ball **if and only if** it is finite-dimensional (Riesz's lemma, Chapter 2). The
> moral for the rest of the book: in infinite dimensions, boundedness no longer
> buys you a convergent subsequence, so the existence of optima — a best
> approximation, a maximum-likelihood fit, a mean shape — is a theorem to be
> proved, not a reflex. The two repairs we will use are **convexity + completeness**
> (the projection theorem, Chapter 3) and **compact operators** (Chapter 7).

What property *does* characterize compact sets of functions? Boundedness must be
supplemented by a uniform control on oscillation.

### Theorem 7.9 (Arzelà–Ascoli)

> **Skippable (fast-track to FDA/EFDA).** Not cited in any later proof, and its
> proof is already omitted here. The compactness fact the rest of the book uses is
> the *failure* of compactness in infinite dimensions (Thm 7.8), not this positive
> criterion. Keep Thm 7.6–7.8: they feed Heine–Borel (Thm 7.7) and Riesz's lemma,
> which are cited in Ch2 and Ch7.

A subset $K \subseteq (C[a,b], d_\infty)$ has compact closure if and only if it is
**(i) bounded** ($\sup_{f\in K} d_\infty(f,0) < \infty$) and **(ii)
equicontinuous**: for every $\varepsilon>0$ there is $\delta>0$ such that
$|s - t| < \delta \implies |f(s) - f(t)| < \varepsilon$ for *all* $f \in K$
simultaneously.

*Proof.* Omitted (a diagonal-subsequence argument; see any analysis text). We
state it because it is *the* compactness criterion in function spaces and we will
invoke its spirit later. The bumps $g_n$ of Theorem 7.8 violate (ii): near their
peaks they oscillate by $1$ over intervals shrinking to $0$, so no single $\delta$
works for all $n$ — which is exactly why they failed to cluster. $\blacksquare$

> **Reading.** Compactness in $C[a,b]$ = bounded **plus** "uniformly wiggle-free."
> Equicontinuity is the missing ingredient, and it is precisely the kind of
> smoothness control that regularization and smoothing impose on estimated curves
> in Chapter 11 — one reason those methods restore the good behavior that raw
> infinite-dimensional spaces lack.

Finally, the payoff that makes compactness worth all this: continuous functions on
compact sets attain their extremes. This is the existence guarantee behind every
optimization in Parts II and III.

### Theorem 7.10 (continuous image of a compact set; extreme value theorem)
Let $K \subseteq M$ be compact and $f : K \to N$ continuous. Then $f(K)$ is
compact. In particular, if $N = \mathbb{R}$, then $f$ is bounded on $K$ and
**attains** its supremum and infimum.

*Proof.* Let $\{V_\alpha\}$ be an open cover of $f(K)$ in $N$. By continuity of
$f : K \to N$ (Definition 4.1, with $K$ carrying the subspace topology from
Proposition 3.15), each $f^{-1}(V_\alpha)$ is open in $K$. If $x \in K$, then
$f(x) \in f(K) \subseteq \bigcup_\alpha V_\alpha$, so $x \in \bigcup_\alpha
f^{-1}(V_\alpha)$; thus $\{f^{-1}(V_\alpha)\}$ is an open cover of $K$. Since
$K$ is compact (Definition 7.1), finitely many suffice:
$K \subseteq f^{-1}(V_{\alpha_1}) \cup \cdots \cup f^{-1}(V_{\alpha_k})$. Applying
$f$ gives $f(K) \subseteq V_{\alpha_1} \cup \cdots \cup V_{\alpha_k}$, so $f(K)$ is
compact.

For $N = \mathbb{R}$: $f(K)$ is a compact subset of $\mathbb{R}$, hence closed and
bounded (Theorem 7.7). Being non-empty and bounded above, $f(K)$ has a finite
supremum $S = \sup f(K)$; every interval $(S-\varepsilon, S+\varepsilon)$ contains
a point of $f(K)$ — otherwise $S-\varepsilon$ would be a smaller upper bound — so
$S \in \overline{f(K)}$ by the Corollary 3.11. As $f(K)$ is closed,
$\overline{f(K)} = f(K)$, whence $S = f(x^\star)$ for some $x^\star \in K$.
Likewise for the infimum. $\blacksquare$

> **Reading (this is why we cared).** Theorem 7.10 (with $K = [a,b]$) is the source
> of the "$\max$/$\sup$ is attained" facts we used freely in Examples 1.8 and 4.4.
> More importantly, it is the prototype of every *existence-of-optimizer* argument
> to come: to know a best alignment, a Karcher mean, or a least-squares fit
> *exists*, we will find a compact set on which a continuous objective lives and
> invoke this theorem. Theorem 7.8 is the warning that in infinite dimensions we
> cannot get that compact set for free.

> **Exercise 11 (\*necessary).** Prove that a compact subset of any metric space is closed and
> bounded (the easy half of Heine–Borel, valid in general).
>
> **Exercise 12.** Use Theorem 7.10 to prove that a continuous function
> $f : [a,b] \to \mathbb{R}$ is uniformly continuous. (Hint: if not, produce
> $x_n, y_n$ with $|x_n - y_n| \to 0$ but $|f(x_n)-f(y_n)| \ge \varepsilon$, then
> extract a convergent subsequence of $(x_n)$.)

### Proposition 7.11 (isometries preserve boundedness)
Let $f : M \to N$ be an isometry. Then $f$ maps bounded sets to bounded sets, and
so does its inverse $f^{-1}$.

*Proof.* Suppose $A \subseteq M$ is bounded, say $A \subseteq B(x_0, R)$ for some
$x_0 \in M$ and $R > 0$ (Definition 7.4). For each $x \in A$, distance
preservation gives $d_N(f(x), f(x_0)) = d_M(x, x_0) < R$ (Definition 4.5), so
$f(A) \subseteq B(f(x_0), R)$; hence $f(A)$ is bounded. Being a bijection that
preserves distance, $f$ has inverse $f^{-1} : N \to M$ which is again an isometry,
so the same argument shows $f^{-1}$ maps bounded sets to bounded sets.
$\blacksquare$

---

## 8. The complex scalars

Everything so far concerned arbitrary metric spaces, so nothing in this chapter
needs revisiting; but our concrete examples — $\mathbb{R}^n$, $C[a,b]$ — were
built over the *real* numbers. From Chapter 2 onward every space carries a field
of **scalars** $\mathbb{F}$, which is either $\mathbb{R}$ or $\mathbb{C}$, and
the complex case is not a luxury: the Fourier basis of Chapter 4 and the
spectral theory of Chapter 7 live naturally over $\mathbb{C}$. This section
records, with proofs, **every fact about $\mathbb{C}$ that the remainder of the
book uses**. The four propositions below are necessary — each is cited later —
and they are sufficient: no later argument will need anything more about complex
numbers. A reader who prefers to work over $\mathbb{R}$ may read
$\overline{z} = z$ throughout the book, and every statement collapses to a
known real one.

Recall the notation: a complex number is $z = a + bi$ with $a, b \in \mathbb{R}$;
its **real and imaginary parts** are $\mathrm{Re}\,z = a$ and
$\mathrm{Im}\,z = b$, its **conjugate** is $\overline{z} = a - bi$, and its
**modulus** is $|z| = \sqrt{a^2 + b^2}$. For real $z$ the modulus is the
absolute value, so the notation $|\cdot|$ is unambiguous over $\mathbb{F}$.

### Proposition 8.1 (arithmetic of conjugate and modulus)
For all $z, w \in \mathbb{C}$:

1. **(Conjugation respects the operations.)** $\overline{z + w} = \overline{z} +
   \overline{w}$, $\overline{zw} = \overline{z}\,\overline{w}$,
   $\overline{\overline{z}} = z$, and $\mathrm{Re}\,z = \tfrac12(z +
   \overline{z})$, $\mathrm{Im}\,z = \tfrac1{2i}(z - \overline{z})$.
2. **(Modulus via conjugate; multiplicativity.)** $z\overline{z} = |z|^2$,
   $|\overline{z}| = |z|$, and $|zw| = |z|\,|w|$.
3. **(Component bounds.)** $|\mathrm{Re}\,z| \le |z|$ and $|\mathrm{Im}\,z| \le
   |z|$; in particular $\mathrm{Re}\,z \le |z|$.
4. **(Triangle inequality.)** $|z + w| \le |z| + |w|$; iterating,
   $\big|\sum_{i=1}^k z_i\big| \le \sum_{i=1}^k |z_i|$; and the reverse form
   $\big|\,|z| - |w|\,\big| \le |z - w|$.

*Proof.* We must verify (1)–(4) for arbitrary $z = a + bi$ and $w = c + di$
with $a, b, c, d \in \mathbb{R}$.

(1) $\overline{z+w} = (a+c) - (b+d)i = \overline{z} + \overline{w}$. Since
$zw = (ac - bd) + (ad + bc)i$, both $\overline{zw}$ and
$\overline{z}\,\overline{w} = (a - bi)(c - di)$ equal $(ac - bd) - (ad + bc)i$.
Next, $\overline{\overline{z}} = a + bi = z$; and $\tfrac12(z + \overline{z}) =
a = \mathrm{Re}\,z$, $\tfrac1{2i}(z - \overline{z}) = \tfrac{2bi}{2i} = b =
\mathrm{Im}\,z$.

(2) $z\overline{z} = (a+bi)(a-bi) = a^2 + b^2 = |z|^2$, and $|\overline{z}| =
\sqrt{a^2 + (-b)^2} = |z|$. For multiplicativity: by (1) and the identity just
proved, $|zw|^2 = zw\,\overline{zw} = (z\overline{z})(w\overline{w}) =
|z|^2|w|^2$; taking square roots of non-negative reals gives $|zw| = |z||w|$.

(3) $|\mathrm{Re}\,z| = \sqrt{a^2} \le \sqrt{a^2 + b^2} = |z|$, and likewise for
$\mathrm{Im}\,z$; finally $\mathrm{Re}\,z \le |\mathrm{Re}\,z| \le |z|$.

(4) By (1) and (2),
$$
|z+w|^2 = (z+w)(\overline{z} + \overline{w})
= z\overline{z} + z\overline{w} + w\overline{z} + w\overline{w}
= |z|^2 + 2\,\mathrm{Re}(z\overline{w}) + |w|^2 ,
$$
since $w\overline{z} = \overline{z\overline{w}}$ by (1), and $u + \overline{u}
= 2\,\mathrm{Re}\,u$ by (1). By (3) and (2), $\mathrm{Re}(z\overline{w}) \le
|z\overline{w}| = |z||w|$, so $|z+w|^2 \le (|z| + |w|)^2$; take square roots.
The iterate follows by induction on $k$. For the reverse form, $|z| =
|(z-w) + w| \le |z-w| + |w|$ gives $|z| - |w| \le |z-w|$; exchanging $z$ and $w$
gives the other bound, exactly as in Proposition 1.10(2). $\blacksquare$

### Proposition 8.2 ($\mathbb{C}$ is $\mathbb{R}^2$ as a metric space; completeness and Heine–Borel)
On $\mathbb{F}^n$ define $d_2(z,w) = \big(\sum_{j=1}^n |z_j - w_j|^2\big)^{1/2}$
(for $\mathbb{F} = \mathbb{R}$ this is Example 1.5). The map $\iota(z) =
(\mathrm{Re}\,z,\ \mathrm{Im}\,z)$ is a bijection of $\mathbb{C}$ onto
$\mathbb{R}^2$ with
$$
|z - w| = d_2\big(\iota(z), \iota(w)\big) \qquad (z, w \in \mathbb{C}),
$$
so $d_2$ is a metric on $\mathbb{C}$ and $\iota$ is an isometry (Definition
4.5); applying $\iota$ in each coordinate makes $(\mathbb{C}^n, d_2)$ isometric
to $(\mathbb{R}^{2n}, d_2)$ (Exercise 13). Consequently:

1. a sequence converges in $\mathbb{C}$ iff its real and imaginary parts
   converge in $\mathbb{R}$;
2. $\mathbb{C}$ is complete; more generally $(\mathbb{F}^n, d_2)$ is complete;
3. **(Heine–Borel over $\mathbb{F}$.)** A subset of $(\mathbb{F}^n, d_2)$ is
   compact iff it is closed and bounded.

*Proof.* $\iota$ is a bijection, with inverse $(a,b) \mapsto a + bi$. Suppose
$z = a + bi$ and $w = c + di$. Then, by the definition of the modulus,
$$
|z - w|^2 = (a-c)^2 + (b-d)^2 = d_2\big(\iota(z), \iota(w)\big)^2 .
$$
This identity transports the metric axioms, which $d_2$ satisfies on
$\mathbb{R}^2$ (Example 1.5), back to $\mathbb{C}$; and it says precisely that
the bijection $\iota$ preserves distances, i.e. is an isometry (Definition 4.5).
The same computation in each coordinate handles $\mathbb{C}^n$ (Exercise 13).
By Exercise 8, these isometries and their inverses are homeomorphisms.

(1) By Exercise 8, $z_n \to z$ in $\mathbb{C}$ iff $\iota(z_n) \to \iota(z)$ in
$\mathbb{R}^2$, which by Example 2.3 holds iff both coordinates converge — that
is, iff $\mathrm{Re}\,z_n \to \mathrm{Re}\,z$ and $\mathrm{Im}\,z_n \to
\mathrm{Im}\,z$.

(2) We must show every Cauchy sequence in $(\mathbb{F}^n, d_2)$ converges. For
$\mathbb{F} = \mathbb{R}$ this is Theorem 5.6. Suppose $(z^{(k)})$ is Cauchy in
$(\mathbb{C}^n, d_2)$. Its image under the isometry above is Cauchy in
$\mathbb{R}^{2n}$ (the distances are equal, Definition 5.1), hence converges to
some $x \in \mathbb{R}^{2n}$ (Theorem 5.6); applying the inverse isometry,
$z^{(k)}$ converges to the point corresponding to $x$ (Exercise 8). The case
$n = 1$ is the completeness of $\mathbb{C}$.

(3) For $\mathbb{F} = \mathbb{R}$ this is Theorem 7.7. Over $\mathbb{C}$: the
isometry $\iota$ and its inverse preserve closed sets (they are homeomorphisms —
Proposition 4.7), bounded sets (Proposition 7.8), and compact sets (continuous
images of compact sets are compact, Theorem 7.10). Hence $A \subseteq
\mathbb{C}^n$ is compact iff $\iota(A) \subseteq \mathbb{R}^{2n}$ is compact,
and is closed and bounded iff $\iota(A)$ is; Theorem 7.7 in $\mathbb{R}^{2n}$
completes the equivalence. $\blacksquare$

> **Reading.** This is why the complex case costs nothing new: *metrically*,
> $\mathbb{C}$ **is** the Euclidean plane, and every theorem of this chapter
> applies to it as such. What the plane does not have is the multiplication and
> conjugation — the algebra that Proposition 8.1 supplied.

### Proposition 8.3 (spaces of $\mathbb{F}$-valued continuous functions)
Let $C([a,b], \mathbb{F})$ denote the set of continuous functions $f : [a,b]
\to \mathbb{F}$ (Definition 4.1, with $\mathbb{F}$ carrying the metric of
Proposition 8.2; for $\mathbb{F} = \mathbb{R}$ this is the $C[a,b]$ of Example
1.8). Then:

1. if $f \in C([a,b], \mathbb{F})$, then $|f| : [a,b] \to \mathbb{R}$ is
   continuous, and $\sup_{t}|f(t)|$ is finite and attained;
2. $d_\infty(f,g) = \max_{t}|f(t) - g(t)|$ is a metric on $C([a,b],
   \mathbb{F})$, and $\big(C([a,b], \mathbb{F}),\ d_\infty\big)$ is
   **complete**;
3. $d_1(f,g) = \int_a^b |f - g|$ is a metric on $C([a,b], \mathbb{F})$.

*Proof.* (1) We verify the sequential criterion (Proposition 4.2(3)) for $|f|$.
Suppose $t_n \to t$ in $[a,b]$. Then $f(t_n) \to f(t)$ (Proposition 4.2(3) for
$f$), and by the reverse form of the triangle inequality (Proposition 8.1(4)),
$\big|\,|f(t_n)| - |f(t)|\,\big| \le |f(t_n) - f(t)| \to 0$; so $|f|(t_n) \to
|f|(t)$, and $|f|$ is continuous. The interval $[a,b]$ is closed and bounded in
$\mathbb{R}$, hence compact (Theorem 7.7), so the continuous real-valued $|f|$
attains its supremum (Theorem 7.10).

(2) The difference of two continuous $\mathbb{F}$-valued functions is
continuous: $|(f-g)(t_n) - (f-g)(t)| \le |f(t_n) - f(t)| + |g(t_n) - g(t)| \to
0$ by Proposition 8.1(4) and Proposition 4.2(3). So by (1) the maximum defining
$d_\infty(f,g)$ is finite and attained. The metric axioms follow exactly as in
Example 1.8, with the pointwise triangle inequality now Proposition 8.1(4):
for each $t$, $|f(t) - h(t)| \le |f(t) - g(t)| + |g(t) - h(t)| \le d_\infty(f,g)
+ d_\infty(g,h)$, and taking the supremum over $t$ gives (M4); (M1)–(M3) are
immediate ((M2) because $|z| = 0$ forces $z = 0$).

For completeness we must show every $d_\infty$-Cauchy sequence converges in the
space (Definition 5.4). The proof of Theorem 5.7 applies with exactly two
substitutions. In Step 1, the pointwise values $(f_n(t))_n$ are Cauchy in
$\mathbb{F}$ by the same estimate, and converge because $\mathbb{F}$ is
complete — Proposition 8.2(2) in place of Example 5.5. In Steps 2 and 3, every
appeal to the triangle inequality in $\mathbb{R}$ becomes Proposition 8.1(4).
No other property of the codomain enters that proof, so the Cauchy sequence
converges in $d_\infty$ to a limit in $C([a,b], \mathbb{F})$.

(3) By (1) applied to $f - g$ (continuous, as shown in (2)), the integrand
$|f - g|$ is a continuous real-valued function, hence Riemann integrable, and
$d_1$ is well defined. The axioms follow as in Example 1.9: (M4) by
integrating the pointwise inequality of Proposition 8.1(4); (M2) because
$\int_a^b |f-g| = 0$ with $|f-g|$ continuous and non-negative forces $|f-g|
\equiv 0$ (the Example 1.9 argument), i.e. $f = g$. $\blacksquare$

### Proposition 8.4 (the complex exponential)
For an $\mathbb{F}$-valued function of a real variable we take derivative and
integral **componentwise**: if $f = u + iv$ with $u, v : [a,b] \to \mathbb{R}$,
then $f' := u' + iv'$ (when $u, v$ are differentiable) and $\int_a^b f :=
\int_a^b u + i\int_a^b v$ (when $u, v$ are Riemann integrable). With these
conventions the fundamental theorem of calculus holds for $\mathbb{F}$-valued
functions — if $F' = f$ on $[a,b]$ with $f$ continuous, then $\int_a^b f =
F(b) - F(a)$ — by applying the real fundamental theorem to each component.
Define, for $t \in \mathbb{R}$,
$$
e^{it} := \cos t + i\sin t .
$$
Then for all $s, t, \omega \in \mathbb{R}$ and $n \in \mathbb{Z}$:

1. $|e^{it}| = 1$, $\overline{e^{it}} = e^{-it}$, and $(e^{it})^{-1} = e^{-it}$;
2. $e^{i(s+t)} = e^{is}e^{it}$, and $(e^{it})^n = e^{int}$;
3. $\frac{d}{dt}e^{i\omega t} = i\omega\, e^{i\omega t}$; hence for $\omega \ne
   0$, the function $t \mapsto e^{i\omega t}/(i\omega)$ is an antiderivative of
   $e^{i\omega t}$;
4. $e^{it} = 1$ if and only if $t \in 2\pi\mathbb{Z}$; in particular
   $e^{2\pi i k} = 1$ for all $k \in \mathbb{Z}$, and $t \mapsto e^{2\pi i n t}$
   is $1$-periodic.

*Proof.* (1) $|e^{it}|^2 = \cos^2 t + \sin^2 t = 1$ by the Pythagorean
identity. $\overline{e^{it}} = \cos t - i\sin t = \cos(-t) + i\sin(-t) =
e^{-it}$, since cosine is even and sine is odd. By Proposition 8.1(2),
$e^{it}\,\overline{e^{it}} = |e^{it}|^2 = 1$, so $e^{-it} = \overline{e^{it}}$
is the multiplicative inverse of $e^{it}$.

(2) By the angle-addition formulas,
$$
e^{is}e^{it} = (\cos s\cos t - \sin s\sin t) + i(\sin s\cos t + \cos s\sin t)
= \cos(s+t) + i\sin(s+t) = e^{i(s+t)} .
$$
For $n \ge 0$, $(e^{it})^n = e^{int}$ follows by induction (the case $n = 0$
reads $1 = 1$); for $n < 0$, combine the positive case with the inverse formula
of (1).

(3) Componentwise, $\frac{d}{dt}\cos\omega t = -\omega\sin\omega t$ and
$\frac{d}{dt}\sin\omega t = \omega\cos\omega t$, so
$$
\frac{d}{dt}e^{i\omega t} = -\omega\sin\omega t + i\,\omega\cos\omega t
= i\omega\,(\cos\omega t + i\sin\omega t) = i\omega\, e^{i\omega t},
$$
using $i \cdot i = -1$. Dividing by the non-zero constant $i\omega$ gives the
antiderivative claim.

(4) $e^{it} = 1$ means $\cos t = 1$ and $\sin t = 0$; from real analysis,
$\cos t = 1$ exactly when $t \in 2\pi\mathbb{Z}$, and then $\sin t = 0$
automatically. Periodicity: $e^{2\pi i n(t+1)} = e^{2\pi i n t}\,e^{2\pi i n} =
e^{2\pi i n t}$ by (2) and $e^{2\pi i n} = 1$. $\blacksquare$

> **Reading (this section is the book's entire complex toolkit).** Propositions
> 8.1–8.4 are *all* the book ever uses about $\mathbb{C}$: later chapters cite
> them and nothing else. Each earns its keep: 8.1 powers the norm axioms and
> the Hölder–Minkowski inequalities of Chapter 2 and the inner-product algebra
> of Chapter 3; 8.2 — the completeness of $\mathbb{F}$ and Heine–Borel — is
> what the finite-dimensional theory of Chapter 2 (equivalence of norms,
> Riesz's theorem) stands on; 8.3 makes $C([a,b], \mathbb{F})$ a complete
> metric space, hence (Chapter 2) a Banach space; and 8.4 is exactly what the
> Fourier basis $e^{2\pi i n t}$ of Chapter 4 requires. Nothing here involves
> complex *analysis* proper — no holomorphy, no contour integrals: for this
> book, $\mathbb{C}$ is just $\mathbb{R}^2$ with a multiplication.

> **Exercise 13 (\*necessary).** Write out the coordinatewise computation
> behind Proposition 8.2: under $(z_1,\dots,z_n) \mapsto (\mathrm{Re}\,z_1,\
> \mathrm{Im}\,z_1,\ \dots,\ \mathrm{Re}\,z_n,\ \mathrm{Im}\,z_n)$, the quantity
> $\big(\sum_{j=1}^n |z_j - w_j|^2\big)^{1/2}$ on $\mathbb{C}^n$ equals the
> Euclidean distance $d_2$ on $\mathbb{R}^{2n}$, and the map is a bijection.
>
> **Exercise 14 (the integral triangle inequality over $\mathbb{C}$).** For
> continuous $f : [a,b] \to \mathbb{C}$, prove $\big|\int_a^b f\big| \le
> \int_a^b |f|$. (Hint: the case $\int f = 0$ is trivial; otherwise set $c =
> \overline{\int f}\,/\,\big|\int f\big|$, check $|c| = 1$ and $c\int f =
> \big|\int f\big|$, and use the $\mathbb{C}$-linearity of the componentwise
> integral together with Proposition 8.1(3).)

---

## 9. What we built, and the bridge to Chapter 2

From a single function $d$ obeying four axioms we obtained the entire vocabulary
of nearness:

- **convergence** and the uniqueness of limits (§2);
- **open/closed sets** and the **topology** a metric induces, with the
  topological view of continuity as "preimages of open sets are open" (§3–4);
- **completeness** — the no-holes property that lets limits of approximations live
  inside the space — and the pivotal discovery that $C[a,b]$ is complete under
  $d_\infty$ but **not** under $d_1$, which forces the Lebesgue spaces upon us
  (§5), reachable abstractly by **completion** (§6);
- **compactness**, its equivalence with sequential compactness, the Heine–Borel
  theorem, the **failure** of "closed + bounded $\Rightarrow$ compact" in infinite
  dimensions, its repair by Arzelà–Ascoli, and the extreme value theorem that
  underwrites existence of optima (§7);
- the **complex scalar toolkit** (§8): metrically $\mathbb{C}$ is $\mathbb{R}^2$,
  so all of the above applies to it verbatim; the modulus arithmetic,
  completeness and Heine–Borel for $\mathbb{F}^n$, the spaces
  $C([a,b],\mathbb{F})$, and the complex exponential — everything the rest of
  the book uses about $\mathbb{C}$.

Two of these — Theorems 5.8 and 7.5 — are not technicalities but signposts: they
mark exactly where infinite-dimensional function spaces depart from $\mathbb{R}^n$,
and they name the two repairs (Lebesgue completion; compact operators) that the
rest of Part I will build.

**What is still missing.** Throughout, we measured distance but never used the
fact that functions can be *added and scaled*. Yet the very first demand of
statistics (Prologue §2) was the sample mean $\frac1n\sum f_i$ — pure linear
algebra. The next chapter fuses the two: it puts a *length* $\|\cdot\|$ on a
vector space so that distance $d(x,y) = \|x-y\|$ is **compatible with the linear
structure**. Complete normed spaces are **Banach spaces**, and they are the arena
in which adding data, scaling data, and taking limits of data all coexist. After
that, Chapter 3 adds the inner product — angle and orthogonality — and the
geometry of $\mathbb{R}^n$ will be ours again, now for functions.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** For the discrete metric: (M1) values are $0$ or $1$, both
$\ge 0$. (M2) $d(x,y)=0$ holds exactly when $x=y$ by definition. (M3)
$x=y \iff y=x$, so the two-valued rule is symmetric. (M4) was checked in
Example 1.4. $\blacksquare$

**Exercise 2.** For $d_\infty$: $\max_i|x_i-z_i| \le \max_i(|x_i-y_i|+|y_i-z_i|)
\le \max_i|x_i-y_i| + \max_i|y_i-z_i|$, using $|a+b|\le|a|+|b|$ coordinatewise and
$\max(a_i+b_i)\le\max a_i+\max b_i$. For $d_1$: sum the scalar inequalities
$|x_i-z_i|\le|x_i-y_i|+|y_i-z_i|$ over $i$. The other axioms are immediate.
$\blacksquare$

**Exercise 3.** $\rho$ is **not** a metric: (M2) fails. Take $f$ with
$\int_a^b f = 0$ but $f \not\equiv 0$ (e.g. on $[0,1]$, $f(t) = t - \tfrac12$).
Then $\rho(f, 0) = |\int_a^b f| = 0$ although $f \ne 0$. (It does satisfy (M1),
(M3), (M4) — it is a *pseudometric*.) $\blacksquare$

**Exercise 4.** The implication $d_\infty \to d_1$ **is** automatic: $\int_0^1
|f_n - f|\,dt \le \int_0^1 d_\infty(f_n,f)\,dt = d_\infty(f_n,f) \to 0$. The
reverse fails by Theorem 2.6. Hence on $C[0,1]$, $d_\infty$-convergence implies
$d_1$-convergence but not conversely: $d_\infty$ is strictly stronger.
$\blacksquare$

**Exercise 5.** For $A = (0,1] \cup \{2\}$ in $\mathbb{R}$: interior $A^\circ =
(0,1)$ (the isolated point $2$ and the endpoint $1$ have no surrounding interval in
$A$); closure $\bar A = [0,1] \cup \{2\}$ (adjoin the missing limit $0$); limit
points $= [0,1]$ (every point of $[0,1]$ is approached by points of $(0,1]$; the
point $2$ is isolated, hence not a limit point). $\blacksquare$

**Exercise 6.** In the discrete metric, $B(x,r) = \{x\}$ for $r \le 1$ and
$B(x,r) = M$ for $r>1$. Singletons are open (take $r = \tfrac12$), so every set is
a union of singletons, hence open; complements are then open too, so every set is
also closed ("clopen"). If $x_n \to x$ then eventually $d(x_n,x) < 1$, forcing
$d(x_n,x)=0$, i.e. $x_n = x$: convergence means eventual constancy. $\blacksquare$

**Exercise 7.** Let $d' = \min(d,1)$. (M1)–(M3) are inherited. (M4): we must show
$d'(x,z) \le d'(x,y) + d'(y,z)$. If either right-hand term equals $1$, the right
side is $\ge 1 \ge d'(x,z)$. Otherwise $d'(x,y) = d(x,y)$ and $d'(y,z) = d(y,z)$,
and $d'(x,z) \le d(x,z) \le d(x,y) + d(y,z) = d'(x,y) + d'(y,z)$. $\blacksquare$

**Exercise 8.** If $f$ is an isometry then $d_N(f(x_n),f(x)) = d_M(x_n,x)$, so
$x_n \to x \iff f(x_n) \to f(x)$; the same applies to $f^{-1}$, so both are
continuous and $f$ is a homeomorphism. Conversely $f : \mathbb{R} \to \mathbb{R}$,
$f(x) = 2x$, is a homeomorphism but not an isometry ($d(f(0),f(1)) = 2 \ne 1$).
$\blacksquare$

**Exercise 9.** In $(0,1]$, the sequence $x_n = 1/n$ is Cauchy (it converges to
$0$ in $\mathbb{R}$, hence is Cauchy) but its only candidate limit $0$ lies outside
$(0,1]$; by uniqueness of limits it has no limit in $(0,1]$. So $(0,1]$ is
incomplete. For $[0,1]$: it is closed in the complete space $\mathbb{R}$, so by
Proposition 5.9 it is complete. $\blacksquare$

**Exercise 10.** Step 1 (pointwise limit) still produces a function $f$, but
Step 2 breaks: $d_1$-Cauchyness, $\int|f_n - f_m| < \varepsilon$, does *not* give
pointwise control $|f_n(t)-f_m(t)| \le d_1(f_n,f_m)$ — there is no inequality
bounding a value by an integral. (Concretely, the ramps of Theorem 5.8 are
$d_1$-Cauchy but their pointwise limit is the discontinuous step $s$, so even when
a pointwise limit exists it can leave $C[0,1]$.) The failure is precisely the
absence of a "$\,\text{value} \le \text{integral}\,$" bound, i.e. evaluation is
$d_1$-discontinuous (Example 4.4). $\blacksquare$

**Exercise 11.** Let $K$ be compact. *Bounded:* fix $x_0$; the balls
$\{B(x_0,n)\}_{n\ge1}$ cover $K$, so finitely many do, hence $K \subseteq
B(x_0, N)$ for some $N$. *Closed:* let $x_n \in K$, $x_n \to x$. By sequential
compactness a subsequence converges to a point of $K$; by uniqueness of limits
that point is $x$, so $x \in K$. By Proposition 3.10(1), $K$ is closed.
$\blacksquare$

**Exercise 12.** Suppose $f:[a,b]\to\mathbb{R}$ continuous but not uniformly
continuous. Then for some $\varepsilon>0$ and every $n$ there are $x_n,y_n$ with
$|x_n - y_n| < 1/n$ yet $|f(x_n)-f(y_n)| \ge \varepsilon$. By Bolzano–Weierstrass
(Theorem 7.7) pass to $x_{n_k} \to c \in [a,b]$; then $y_{n_k} \to c$ too (since
$|x_{n_k}-y_{n_k}| \to 0$). Continuity gives $f(x_{n_k}) \to f(c)$ and
$f(y_{n_k}) \to f(c)$, so $|f(x_{n_k}) - f(y_{n_k})| \to 0$, contradicting
$\ge \varepsilon$. Hence $f$ is uniformly continuous. $\blacksquare$

**Exercise 13.** The map is a bijection, with inverse $(a_1, b_1, \dots, a_n,
b_n) \mapsto (a_1 + b_1 i, \dots, a_n + b_n i)$. Writing $z_j = a_j + b_j i$ and
$w_j = c_j + d_j i$, the definition of the modulus gives $|z_j - w_j|^2 =
(a_j - c_j)^2 + (b_j - d_j)^2$, so
$$
\sum_{j=1}^n |z_j - w_j|^2
= \sum_{j=1}^n \big[(a_j - c_j)^2 + (b_j - d_j)^2\big] ,
$$
which is the sum of the $2n$ squared coordinate differences of the image points
in $\mathbb{R}^{2n}$ — the square of their $d_2$-distance (Example 1.5). Taking
square roots gives the isometry identity. $\blacksquare$

**Exercise 14.** First, the componentwise integral is $\mathbb{C}$-linear: for
$\alpha = p + qi$ and $f = u + iv$, $\alpha f = (pu - qv) + i(qu + pv)$, so
$\int \alpha f = p\int u - q\int v + i\big(q\int u + p\int v\big) = (p + qi)
\big(\int u + i\int v\big) = \alpha \int f$, by linearity of the real integral.
If $\int f = 0$ the claim is trivial. Otherwise set $c = \overline{\int f}\,/\,
\big|\int f\big|$; then $|c| = 1$ and $c\int f = \big|\int f\big|^2 / \big|\int
f\big| = \big|\int f\big|$ by Proposition 8.1(2). The functions $cf$ and
$\mathrm{Re}(cf)$ are continuous ($|cf(t) - cf(s)| = |f(t) - f(s)|$ and
$|\mathrm{Re}(cf(t)) - \mathrm{Re}(cf(s))| \le |cf(t) - cf(s)|$, by Proposition
8.1(2),(3)), hence integrable. Therefore
$$
\Big|\int f\Big| = c\int f = \int cf = \int \mathrm{Re}(cf)
\le \int |cf| = \int |f| ,
$$
using in turn: $\mathbb{C}$-linearity; that $\int cf = \big|\int f\big|$ is
*real*, so it equals its real part, which is $\int \mathrm{Re}(cf)$ by the
componentwise definition; the pointwise bound $\mathrm{Re}(cf(t)) \le |cf(t)|$
(Proposition 8.1(3)) with monotonicity of the real integral; and $|cf| =
|c||f| = |f|$ (Proposition 8.1(2)). $\blacksquare$

---

← [Prologue](00_prologue.md) · [README](README.md) · → [Chapter 2: Normed & Banach spaces](02_normed_banach.md)
