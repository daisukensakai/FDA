# Chapter 7 — Compact Operators and the Spectral Theorem

*This is the summit of Part I. In finite dimensions the spectral theorem
diagonalizes every symmetric matrix into an orthonormal basis of eigenvectors with
real eigenvalues — and that single fact is the engine of principal component
analysis. We now build its infinite-dimensional version. The obstacle is real: a
bounded self-adjoint operator on $L^2$ can have **no eigenvalues at all**. The
resolution is to restrict to **compact** operators — the ones that squash the
(non-compact) unit ball back into a compact set — for which everything works
exactly as in finite dimensions. The covariance operator of Part II is compact,
self-adjoint, and positive, so the theorem we prove here is, almost word for word,
functional PCA.*

**Prerequisites.** [Chapter 2](02_normed_banach.md) (Riesz: unit ball compact
$\iff$ finite-dimensional), [Chapter 3](03_hilbert_spaces.md) (orthonormal bases,
projection), [Chapter 6](06_operators_riesz.md) (adjoints, self-adjoint/positive
operators, Hilbert–Schmidt).

> **The spine of the chapter.** **Hilbert–Schmidt $\Rightarrow$ compact**
> (Theorem 1.8) puts the covariance operator in range. The **norm-attainment
> lemma** $\|T\| = \sup_{\|x\|=1}|\langle Tx,x\rangle|$ (Lemma 3.1) plus
> **compactness** force a top eigenvalue $\pm\|T\|$ (Lemma 3.2); iterating gives the
> **spectral theorem** (Theorem 4.1): a complete orthonormal eigenbasis with real
> eigenvalues $\lambda_k \to 0$. Its **variational form** (Theorem 5.1) and
> **optimal truncation** (Theorem 5.2) *are* the defining and computational
> characterizations of PCA.

---

## 0. Orientation

Recall the finite-dimensional spectral theorem. Over $\mathbb{C}$, a self-adjoint
(Hermitian) operator $A$ on $\mathbb{C}^n$ has an orthonormal basis
$e_1,\dots,e_n$ of eigenvectors, $Ae_k = \lambda_k e_k$, with real $\lambda_k$, so
that
$$
Ax = \sum_{k=1}^n \lambda_k \langle x, e_k\rangle e_k .
$$
The same statement holds over $\mathbb{R}$: if $A$ is a real symmetric
$n\times n$ matrix ($A^\top = A$), then $\mathbb{R}^n$ has an orthonormal basis of
eigenvectors with real eigenvalues, and the same expansion holds with the
ordinary Euclidean inner product. Functional data analysis works in this real
setting — covariance operators act on real $L^2$ — so the real theorem is the
one we carry forward; the complex version is recorded for completeness and
because the proofs run the same way.

Principal component analysis is this theorem applied to a covariance matrix: the
$e_k$ are the principal directions, the $\lambda_k \ge 0$ the variances along them.
To do statistics on functions we need the same diagonalization for the covariance
*operator* on $L^2$. Two things can go wrong in infinite dimensions, and we must
handle both:

1. **Eigenvalues may not exist.** Multiplication by $t$ on $L^2[0,1]$ is bounded
   and self-adjoint but has *no eigenvectors* (Example 2.4). So "self-adjoint" alone
   is not enough.
2. **Even when they exist, they may not form a basis,** or may fail to accumulate
   sensibly.

Compactness fixes both. We define compact operators (§1), see that Hilbert–Schmidt
operators — hence covariance operators — are compact (§1), develop just enough
spectrum language (§2–§3), prove the spectral theorem (§4), and read off the
variational and approximation consequences that are PCA (§5).

---

## 1. Compact operators

### Definition 1.1 (compact operator)
A bounded operator $T : H \to H$ (more generally between Banach spaces) is
**compact** if the image $T(B)$ of the closed unit ball $B = \{x : \|x\|\le1\}$ has
compact closure.

> **Reading.** Riesz's theorem (Chapter 2, Theorem 7.3) said the unit ball is
> *never* compact in infinite dimensions — that was the whole obstruction. A
> compact operator is precisely one that *repairs* this: it carries the
> non-compact ball into a relatively compact set, behaving as if the target were
> finite-dimensional. Compact operators are the bridge over which finite-dimensional
> intuition crosses safely into infinite dimensions.

### Proposition 1.2 (sequential characterization of compactness)
A bounded operator $T$ is compact if and only if every bounded sequence $(x_n)$
has a subsequence $(x_{n_k})$ with $(Tx_{n_k})$ convergent.

*Proof.* ($\Rightarrow$) Suppose $T$ is compact and $(x_n)$ is bounded,
$\|x_n\|\le C$. If $C=0$ the claim is trivial; otherwise $y_n := x_n/C$ lies in
$B$, so $(Ty_n)$ has a subsequence converging in the compact set
$\overline{T(B)}$ (Theorem 7.6 of Ch. 1: compact $\Rightarrow$ sequentially
compact). Thus $Tx_{n_k} = C\,Ty_{n_k}$ converges.

($\Leftarrow$) Let $(z_n)$ be a sequence in $\overline{T(B)}$. For each $n$
choose $x_n \in B$ with $\|z_n - Tx_n\| < 1/n$. By hypothesis a subsequence
$(Tx_{n_k})$ converges to some $z\in H$; then $z_{n_k}\to z$ as well, and since
$\overline{T(B)}$ is closed we have $z\in\overline{T(B)}$. Thus
$\overline{T(B)}$ is sequentially compact, hence compact by Theorem 7.6 of
Ch. 1. $\blacksquare$

### Proposition 1.3 (finite-rank operators are compact)
If the **range** $\operatorname{ran}T = \{Tx : x \in H\}$ is finite-dimensional, $T$
is compact.

*Proof.* Since $T$ is bounded and $\|x\|\le 1$ for $x\in B$, we have
$\|Tx\|\le\|T\|$, so $T(B)$ is a bounded subset of the finite-dimensional space
$\operatorname{ran}T$, hence has compact closure by Heine–Borel (Corollary 6.4 of
Ch. 2). $\blacksquare$

> **Remark.** A continuous image of a *closed* set need not be closed (e.g.
> $x\mapsto e^x$ sends $\mathbb{R}$ to $(0,\infty)$). What *is* true is that a
> continuous image of a *compact* set is compact (Theorem 7.10 of Ch. 1). So we
> do not claim $T(B)$ itself is closed — only that it has compact closure — and
> that is enough for Definition 1.1.

> **Exercise 1 (\*necessary).** Show the identity operator $I$ on an infinite-dimensional Hilbert
> space is **not** compact. (This is Riesz's theorem restated: $I(B) = B$ is not
> compact.) Conclude compactness is a genuine restriction.
>
> **Exercise 2.** Show the integral operator with **degenerate kernel** $k(s,t) =
> \sum_{i=1}^n a_i(s)\overline{b_i(t)}$ (with $a_i, b_i \in L^2$) has rank $\le n$,
> hence is compact. (Hint: $(Tf)(s) = \sum_i a_i(s)\langle f, b_i\rangle$.)

### Definition 1.4 (ring)
A **ring** is a set $R$ with two binary operations $+$ (addition) and $\cdot$
(multiplication) such that:
1. $(R,+)$ is an abelian group;
2. multiplication is associative: $(ab)c = a(bc)$;
3. the distributive laws hold: $a(b+c) = ab + ac$ and $(a+b)c = ac + bc$.

If there is an element $1\in R$ with $1\cdot a = a\cdot 1 = a$ for all $a$, the ring
is **unital** (and $1$ is its **unit**).

### Proposition 1.5 ($B(H)$ is a unital ring)
The space $B(H)$ of bounded operators on $H$, with operator addition and
composition as multiplication, is a unital ring. The unit is the identity
operator $I$.

*Proof.* By Theorem 2.1 of Ch. 6, $(B(H),+)$ is an abelian group (indeed a vector
space). Composition is associative: $\bigl((ST)R\bigr)x = (ST)(Rx) = S\bigl(T(Rx)
\bigr) = \bigl(S(TR)\bigr)x$. Distributivity is linearity of operators:
$\bigl(S(T+R)\bigr)x = S(Tx+Rx) = STx + SRx$, and likewise on the right. Finally
$ITx = Tx = TIx$, so $I$ is the unit. $\blacksquare$

### Definition 1.6 (two-sided ideal)
A linear subspace $J\subseteq B(H)$ is a **two-sided ideal** of the ring $B(H)$ if
$ST,\,TS\in J$ whenever $T\in J$ and $S\in B(H)$.

### Theorem 1.7 (compact operators form a closed two-sided ideal)
The set $K(H)$ of compact operators is a closed two-sided ideal of the ring
$B(H)$: it is a closed linear subspace of $B(H)$ (in operator norm), and if $T$
is compact and $S$ is bounded then $ST$ and $TS$ are compact. In particular, an
operator-norm limit of compact operators is compact.

*Proof.* We need to show three things: (i) linear combinations of compact
operators are compact; (ii) $ST$ and $TS$ are compact for $T$ compact, $S$
bounded; (iii) an operator-norm limit of compact operators is compact. We use
throughout the sequential form (Proposition 1.2).

*(i).* Suppose $T, S$ are compact, $\alpha \in \mathbb{F}$, and $(x_n)$ is
bounded. Since $T$ is compact, take a subsequence $(x_{n_k})$ with
$(Tx_{n_k})$ convergent; it is still bounded, so since $S$ is compact, take a
further subsequence $(x_{n_{k_j}})_j$ with $(Sx_{n_{k_j}})$ convergent. A
subsequence of a convergent sequence converges to the same limit, so
$(Tx_{n_{k_j}})$ still converges; thus
$(\alpha T + S)x_{n_{k_j}} = \alpha\,Tx_{n_{k_j}} + Sx_{n_{k_j}}$
converges. Hence $\alpha T + S$ is compact.

*(ii).* Suppose $(x_n)$ is bounded. Since $T$ is compact, take a subsequence
with $Tx_{n_k} \to z$; continuity of $S$ (Theorem 1.3 of Ch. 6) gives
$STx_{n_k} \to Sz$, so $ST$ is compact. For $TS$: $(Sx_n)$ is bounded (by
$\|S\|\sup_n\|x_n\|$), so compactness of $T$ extracts a subsequence with
$(TSx_{n_k})$ convergent.

*(iii).* Suppose $T_n \to T$ in operator norm with each $T_n$ compact, and
suppose $(x_m)$ is bounded, $\|x_m\| \le C$. Extract nested subsequences: a
subsequence $(x^{(1)}_m)$ of $(x_m)$ with $(T_1 x^{(1)}_m)_m$ convergent, a
subsequence $(x^{(2)}_m)$ of $(x^{(1)}_m)$ with $(T_2 x^{(2)}_m)_m$ convergent,
and so on; the **diagonal sequence** $y_j := x^{(j)}_j$ is, from its $n$-th term
on, a subsequence of $(x^{(n)}_m)$, so $(T_n y_j)_j$ converges for *every* $n$.
Suppose $\varepsilon > 0$. Choose $n$ with $\|T - T_n\| < \varepsilon/(3C)$, then
$N$ with $\|T_n y_j - T_n y_i\| < \varepsilon/3$ for $i,j \ge N$. For such $i,j$,
$$
\|Ty_j - Ty_i\|
\le \|(T - T_n)y_j\| + \|T_n y_j - T_n y_i\| + \|(T_n - T)y_i\|
< \tfrac{\varepsilon}{3} + \tfrac{\varepsilon}{3} + \tfrac{\varepsilon}{3}
= \varepsilon .
$$
Thus $(Ty_j)$ is Cauchy, hence convergent by completeness of $H$. So $T$ is
compact. $\blacksquare$

This closedness gives the decisive criterion: **anything approximable in operator
norm by finite-rank operators is compact.** Hilbert–Schmidt operators are exactly
such — which lands the covariance operator squarely in the compact class.

### Theorem 1.8 (Hilbert–Schmidt $\Rightarrow$ compact)
Every Hilbert–Schmidt operator on a separable Hilbert space is compact. In
particular, every integral operator $T_k$ with kernel $k \in L^2([a,b]^2)$ is
compact on $L^2[a,b]$.

*Proof.* Choose an orthonormal basis $(e_j)$ of $H$ (it exists by separability,
Theorem 4.3 of Ch. 4) and let $P_N$ be the projection onto
$\operatorname{span}\{e_1,\dots,e_N\}$. Then $T_N := T P_N$ has finite rank (its
range lies in $\operatorname{span}\{Te_1,\dots,Te_N\}$), hence is compact
(Proposition 1.3). For any $x$, writing $x = \sum_j \langle x, e_j\rangle e_j$,
$$
\|(T - T_N)x\| = \Big\|T\!\!\sum_{j>N}\langle x,e_j\rangle e_j\Big\|
\le \sum_{j>N}|\langle x,e_j\rangle|\,\|Te_j\|
\le \|x\|\Big(\sum_{j>N}\|Te_j\|^2\Big)^{1/2},
$$
by Lemma 1.4 of Ch. 6 (to pass $T$ through the tail sum), the triangle
inequality, Cauchy–Schwarz in $\ell^2$ (Theorem 2.1 of Ch. 3), and Bessel.
Hence $\|T - T_N\| \le \big(\sum_{j>N}\|Te_j\|^2
\big)^{1/2} \to 0$, since $\sum_j \|Te_j\|^2 = \|T\|_{\mathrm{HS}}^2 < \infty$. So
$T$ is an operator-norm limit of finite-rank operators, hence compact (Theorem
1.7). The integral-operator case is Theorem 7.2 of Chapter 6 ($T_k$ is HS).
$\blacksquare$

> **Reading (the payoff is now in reach).** The covariance operator of a random
> function with finite total variance has an $L^2$ kernel (Chapter 9), hence is
> Hilbert–Schmidt, hence — by Theorem 1.8 — **compact**. It is also self-adjoint
> and positive (its kernel is symmetric and positive-definite). The spectral
> theorem of §4 therefore applies to it without reservation, and that is functional
> PCA. Everything from here is making that precise.

> **Exercise 3.** Fill in the Bessel/Cauchy–Schwarz step in the proof of Theorem
> 1.8, and conclude $\|T - T_N\| \to 0$. Where is the hypothesis $\sum_j\|Te_j\|^2
> < \infty$ used?

---

## 2. The spectrum

### Definition 2.1 (resolvent set, spectrum, eigenvalues)
For $T \in B(H)$ over $\mathbb{C}$, the **resolvent set** is
$$
\rho(T) = \{\lambda \in \mathbb{C} : T - \lambda I \text{ is a bijection with bounded inverse}\},
$$
and the **spectrum** is $\sigma(T) = \mathbb{C}\setminus\rho(T)$. A scalar
$\lambda$ is an **eigenvalue** (a point of the *point spectrum*) if $T - \lambda I$
is not injective, i.e. $Tx = \lambda x$ for some $x \ne 0$; such $x$ is an
**eigenvector**, and $\ker(T - \lambda I)$ is the **eigenspace**.

### Facts 2.2 (cited: basic spectral properties)
For $T \in B(H)$ on a complex Hilbert space: $\sigma(T)$ is a nonempty closed
subset of $\{|\lambda| \le \|T\|\}$. In **finite** dimensions $\sigma(T)$ is exactly
the set of eigenvalues, but in infinite dimensions there can be spectrum that is
**not** eigenvalues (Example 2.4). *(Credit accounting: of these facts we ever
**use** only the norm bound, and that one is proved right here by the Neumann
series of Chapter 6: if $|\lambda| > \|T\|$ then $T - \lambda I = -\lambda(I -
T/\lambda)$ is invertible by Prop. 2.4 of Ch. 6. Nonemptiness of the spectrum —
a deeper fact whose proof needs complex analysis — is stated for orientation
only and cited; no later argument relies on it.)*

### Proposition 2.3 (self-adjoint spectra are real; eigen-facts)
Let $T \in B(H)$ be self-adjoint. Then:
1. $\langle Tx, x\rangle \in \mathbb{R}$ for all $x$;
2. every eigenvalue is real;
3. eigenvectors for distinct eigenvalues are orthogonal;
4. (cited) $\sigma(T) \subseteq \mathbb{R}$, and if $T$ is positive, $\sigma(T)
   \subseteq [0,\infty)$.

*Proof.* (1) $\langle Tx,x\rangle = \langle x, Tx\rangle = \overline{\langle Tx,x
\rangle}$, so it is real. (2) If $Tx = \lambda x$, $x \ne 0$, then $\lambda\|x\|^2 =
\langle Tx,x\rangle \in \mathbb{R}$, so $\lambda \in \mathbb{R}$. (3) If $Tx =
\lambda x$, $Ty = \mu y$, $\lambda \ne \mu$ (both real), then $\lambda\langle x,y
\rangle = \langle Tx,y\rangle = \langle x,Ty\rangle = \mu\langle x,y\rangle$, so
$(\lambda - \mu)\langle x,y\rangle = 0$ forces $\langle x,y\rangle = 0$. $\blacksquare$

### Example 2.4 (a self-adjoint operator with no eigenvalues)

> **⏭️ Skippable.** Pure motivation (self-adjointness alone need not give an
> eigenvalue ⇒ *compactness* is the hypothesis that rescues the spectral theorem).
> Never cited later; read the one-line moral and move on.

On $L^2[0,1]$ let $(Mf)(t) = t\,f(t)$ (multiplication by $t$, Example 1.7 of Ch. 6
with $\varphi(t) = t$). It is bounded, self-adjoint ($\varphi$ real), and positive.
Its spectrum is $\sigma(M) = [0,1]$, but it has **no eigenvalues**: $Mf = \lambda f$
means $(t-\lambda)f(t) = 0$ for a.e. $t$, and since $t - \lambda \ne 0$ for a.e.
$t$, this forces $f = 0$ in $L^2$. So a perfectly nice self-adjoint operator can be
entirely without eigenvectors. The reason is exactly that $M$ is **not compact**
(its spectrum is a whole interval, not a sequence tending to $0$). $\square$

> **Reading.** Example 2.4 is why we cannot diagonalize all self-adjoint operators:
> there may be nothing to diagonalize *with*. (The full spectral theorem for
> bounded self-adjoint operators replaces "sum over eigenvalues" by an "integral
> against a projection-valued measure" — beyond our needs.) Compactness is what
> guarantees a genuine eigenbasis, as we now show.

> **Exercise 4.** Verify the claims of Example 2.4: multiplication by $t$ on
> $L^2[0,1]$ has no eigenvalues, and deduce it is not compact. (Hint: a nonzero
> compact self-adjoint operator *must* have an eigenvalue, by Lemma 3.2.)

---

## 3. Two lemmas: norm attainment and the top eigenvalue

### Lemma 3.1 (a self-adjoint operator's norm is attained on the diagonal)
For self-adjoint $T \in B(H)$,
$$
\|T\| = \sup_{\|x\| = 1} |\langle Tx, x\rangle| .
$$

*Proof.* Write $M$ for the right-hand side. By Cauchy–Schwarz $|\langle Tx,x
\rangle| \le \|Tx\|\,\|x\| \le \|T\|$ for unit $x$, so $M \le \|T\|$. For the
reverse, use the self-adjoint polarization identity: for all $x,y$,
$$
\langle T(x+y), x+y\rangle - \langle T(x-y), x-y\rangle = 4\,\mathrm{Re}\langle Tx, y\rangle ,
$$
(expand, using $\langle Tx,y\rangle + \langle Ty,x\rangle = 2\,\mathrm{Re}\langle
Tx,y\rangle$ by self-adjointness). Bounding each term on the left by $M\|\cdot\|^2$
and applying the parallelogram law,
$$
4\,\mathrm{Re}\langle Tx,y\rangle \le M\big(\|x+y\|^2 + \|x-y\|^2\big)
= 2M\big(\|x\|^2 + \|y\|^2\big).
$$
For unit $x$ with $Tx \ne 0$, set $y = Tx/\|Tx\|$ (unit): the left side is
$4\,\mathrm{Re}\langle Tx, Tx/\|Tx\|\rangle = 4\|Tx\|$, the right is $2M(1+1) = 4M$,
so $\|Tx\| \le M$. Taking the supremum over unit $x$ gives $\|T\| \le M$. Hence
$\|T\| = M$. $\blacksquare$

> **Exercise 5.** Show self-adjointness is essential in Lemma 3.1: for $T =
> \big(\begin{smallmatrix}0&1\\0&0\end{smallmatrix}\big)$ on $\mathbb{F}^2$,
> compute $\sup_{\|x\|=1}|\langle Tx,x\rangle| = \tfrac12$ while $\|T\| = 1$.

### Lemma 3.2 (compact self-adjoint operators have a top eigenvalue)
Let $T \ne 0$ be compact and self-adjoint. Then $\|T\|$ or $-\|T\|$ is an
eigenvalue of $T$; that is, there is a unit vector $e$ with $Te = \lambda e$ and
$|\lambda| = \|T\|$.

*Proof.* By Lemma 3.1 there are unit vectors $x_n$ with $|\langle Tx_n, x_n\rangle|
\to \|T\|$. Passing to a subsequence, $\langle Tx_n, x_n\rangle \to \lambda$ with
$\lambda \in \mathbb{R}$ (Prop. 2.3) and $|\lambda| = \|T\| =: M > 0$. Now
$$
\|Tx_n - \lambda x_n\|^2 = \|Tx_n\|^2 - 2\lambda\langle Tx_n, x_n\rangle + \lambda^2
\le M^2 - 2\lambda\langle Tx_n, x_n\rangle + M^2 \to 2M^2 - 2\lambda^2 = 0,
$$
using $\|Tx_n\| \le M$ and $\lambda^2 = M^2$. So $Tx_n - \lambda x_n \to 0$. By
compactness, a subsequence has $Tx_n \to z$; then $\lambda x_n = Tx_n - (Tx_n -
\lambda x_n) \to z$, so (as $\lambda \ne 0$) $x_n \to e := z/\lambda$, a unit
vector. Continuity of $T$ gives $Te = \lim_n Tx_n = z = \lambda e$. $\blacksquare$

> **Reading (where compactness earns its keep).** Compare with Example 2.4. For the
> non-compact $M$, the analogous "approximate eigenvectors" $x_n$ exist but never
> converge, so no eigenvector is born. Compactness is exactly the hypothesis that
> turns an *approximate* eigenvector into a *genuine* one — by extracting a
> convergent subsequence from $(Tx_n)$. This is the same convexity-vs-compactness
> theme as the projection theorem (Chapter 3), now producing eigenvectors.

> **Exercise 6.** Prove Proposition 2.3(3) directly, and give the $2\times2$
> Hermitian-matrix instance, confirming eigenvectors for distinct eigenvalues are
> orthogonal.

---

## 4. The spectral theorem for compact self-adjoint operators

### Theorem 4.1 (spectral theorem)
Let $T$ be a compact self-adjoint operator on a Hilbert space $H$. Then there is a
finite or countably infinite orthonormal system $(e_k)$ of eigenvectors, with real
eigenvalues $(\lambda_k)$, such that:

1. $|\lambda_1| \ge |\lambda_2| \ge \cdots > 0$, and if there are infinitely many,
   $\lambda_k \to 0$;
2. $(e_k)$ is an orthonormal **basis of $\overline{\operatorname{ran}T} = (\ker
   T)^\perp$**, and adjoining any orthonormal basis of $\ker T$ (eigenvectors for
   eigenvalue $0$) gives an orthonormal basis of all of $H$;
3. for every $x \in H$,
   $$
   Tx = \sum_k \lambda_k \langle x, e_k\rangle\, e_k .
   $$

*Proof.* **Construction.** Set $H_1 = H$, $T_1 = T$. If $T_1 = 0$ stop. Otherwise
Lemma 3.2 gives a unit eigenvector $e_1$ with $Te_1 = \lambda_1 e_1$, $|\lambda_1| =
\|T\|$. Let $H_2 = \{e_1\}^\perp$ — a closed subspace (Proposition 5.2 of Ch. 3),
hence itself a Hilbert space. It is **$T$-invariant**: if $x \perp e_1$ then
$\langle Tx, e_1\rangle = \langle x, Te_1\rangle = \lambda_1\langle x, e_1\rangle =
0$, so $Tx \in H_2$. The restriction $T_2 = T|_{H_2}$ is again compact (a bounded
sequence in $H_2$ is bounded in $H$, and the limit of $Tx_{n_k}$ stays in the
closed $H_2$), self-adjoint (the defining identity holds in particular for
$x, y \in H_2$), with $\|T_2\| \le \|T\|$ (the supremum runs over a smaller set).
Repeat: at stage $k$ obtain $e_k \in
\{e_1,\dots,e_{k-1}\}^\perp$, $Te_k = \lambda_k e_k$, $|\lambda_k| = \|T_k\| \le
|\lambda_{k-1}|$. The process either **terminates** (some $T_{n+1} = 0$ on
$\{e_1,\dots,e_n\}^\perp$, so that subspace lies in $\ker T$) or yields an infinite
orthonormal sequence.

**Eigenvalues tend to $0$.** If infinitely many $|\lambda_k| \ge \delta > 0$, then
for $k \ne m$, $\|Te_k - Te_m\|^2 = \|\lambda_k e_k - \lambda_m e_m\|^2 = \lambda_k^2
+ \lambda_m^2 \ge 2\delta^2$, so $(Te_k)$ has no convergent subsequence though
$(e_k)$ is bounded — contradicting compactness. Hence $\lambda_k \to 0$.

**Expansion.** For $x \in H$ put $r_n = x - \sum_{k=1}^n \langle x, e_k\rangle e_k
\in \{e_1,\dots,e_n\}^\perp = H_{n+1}$, with $\|r_n\| \le \|x\|$ (Bessel). Since
$Te_k = \lambda_k e_k$,
$$
Tx - \sum_{k=1}^n \lambda_k\langle x,e_k\rangle e_k = T r_n,
\qquad \|Tr_n\| = \|T_{n+1}r_n\| \le \|T_{n+1}\|\,\|r_n\| = |\lambda_{n+1}|\,\|x\| \to 0.
$$
So $Tx = \sum_k \lambda_k\langle x, e_k\rangle e_k$ (in the terminating case the sum
is finite and $Tr_n = 0$ exactly).

**Basis of $(\ker T)^\perp$.** For self-adjoint $T$, $\ker T = (\operatorname{ran}
T)^\perp$ (since $Tx = 0 \iff \langle x, Ty\rangle = \langle Tx, y\rangle = 0\
\forall y$), so $(\ker T)^\perp = \overline{\operatorname{ran}T}$. Each $e_k =
\lambda_k^{-1}Te_k \in \operatorname{ran}T$, and the expansion shows
$\operatorname{ran}T \subseteq \overline{\operatorname{span}}\{e_k\}$; conversely if
$x \perp$ every $e_k$ then $Tx = \sum_k\lambda_k\cdot0 = 0$, i.e. $x \in \ker T$.
Hence $(e_k)$ is an orthonormal basis of $(\ker T)^\perp$, and $H = \ker T \oplus
\overline{\operatorname{span}}\{e_k\}$. $\blacksquare$

> **Reading (this is the theorem we came for).** A compact self-adjoint operator is
> diagonal in a suitable orthonormal basis, **exactly like a symmetric matrix** —
> the only new feature is that the eigenvalues form a sequence tending to $0$ (and
> $\lambda = 0$ may have a large eigenspace, $\ker T$). For a **positive** compact
> self-adjoint operator the eigenvalues are $\ge 0$ (Exercise 7), and we order them
> $\lambda_1 \ge \lambda_2 \ge \cdots \ge 0$. When $T$ is the covariance operator of
> a random function, this is precisely: *the data have an orthonormal basis of
> principal component functions $e_k$, with variances $\lambda_k$ decaying to $0$.*

### Corollary 4.2 (spectrum of a compact self-adjoint operator)
For compact self-adjoint $T$ on an infinite-dimensional $H$, $\sigma(T) = \{0\}
\cup \{\lambda_k\}$, each $\lambda_k \ne 0$ is an eigenvalue of finite
multiplicity, and $0 \in \sigma(T)$ (it is the only possible accumulation point).

*Proof.* The $\lambda_k$ are eigenvalues by construction; finite multiplicity
because an infinite orthonormal eigenset for a single $\lambda \ne 0$ would
contradict $\lambda_k \to 0$. That $0 \in \sigma(T)$: if $0 \in \rho(T)$ then $T$ is
invertible, so $I = T^{-1}T$ would be compact (Theorem 1.7) — impossible in
infinite dimensions (Exercise 1). Any other $\lambda \notin \{0\}\cup\{\lambda_k\}$
lies in $\rho(T)$: since $\lambda_k \to 0$ and $\lambda \ne 0,\lambda_k$, we have
$\delta := \min\big(|\lambda|,\, \inf_k|\lambda_k - \lambda|\big) > 0$, and the
diagonal operator
$Sx = \sum_k (\lambda_k - \lambda)^{-1}\langle x, e_k\rangle e_k - \lambda^{-1}
\big(x - \sum_k\langle x, e_k\rangle e_k\big)$
is bounded by $1/\delta$: the two summands are orthogonal ($x - \sum_k\langle
x,e_k\rangle e_k \in \ker T$ by Theorem 4.1(2)), so Pythagoras and Parseval give
$\|Sx\|^2 \le \delta^{-2}\|x\|^2$. And $S$ inverts $T - \lambda I$: both
compositions send each $e_k$ to itself (there $T - \lambda I$ acts as $\lambda_k - \lambda$)
and each vector of $\ker T$ (where it acts as $-\lambda$), hence act as the
identity on $\overline{\operatorname{span}}(\{e_k\} \cup \ker T) = H$
(Theorem 4.1(2)) by linearity and continuity. $\blacksquare$

> **Exercise 7 (\*necessary).** Show a positive operator has nonnegative eigenvalues, so the
> eigenvalues of a positive compact self-adjoint operator may be ordered $\lambda_1
> \ge \lambda_2 \ge \cdots \ge 0$.

---

## 5. Variational characterization, optimal truncation, and the calculus

The spectral theorem has three consequences that are, almost verbatim, the
statements of principal component analysis. Throughout, $T$ is **compact, positive,
self-adjoint**, with eigenpairs $(\lambda_k, e_k)$, $\lambda_1 \ge \lambda_2 \ge
\cdots \ge 0$.

### Theorem 5.1 (Rayleigh quotient and Courant–Fischer min–max)
$$
\lambda_1 = \max_{\|x\|=1}\langle Tx, x\rangle, \qquad
\lambda_k = \max_{\substack{\|x\|=1\\ x \perp e_1,\dots,e_{k-1}}}\langle Tx, x\rangle ,
$$
the maxima attained at $x = e_1, \dots, e_k$. More symmetrically (Courant–Fischer),
$\lambda_k = \max_{\dim V = k}\ \min_{x\in V,\,\|x\|=1}\langle Tx, x\rangle$.

*Proof.* Decompose $x = \sum_j \langle x,e_j\rangle e_j + x_0$ with $x_0 \in
\ker T$ (Theorem 4.1(2)). By the expansion of Theorem 4.1(3) and continuity of
the inner product (Proposition 2.6 of Ch. 3),
$$
\langle Tx, x\rangle = \sum_j \lambda_j |\langle x, e_j\rangle|^2 \le \lambda_1
\sum_j |\langle x,e_j\rangle|^2 \le \lambda_1\|x\|^2,
$$
using Bessel in the last step, with equality at $x = e_1$; this proves the
$\lambda_1$ formula. For $\lambda_k$,
restrict to $x \perp e_1,\dots,e_{k-1}$, so $\langle x, e_j\rangle = 0$ for $j < k$
and the sum starts at $j = k$, giving $\langle Tx,x\rangle \le \lambda_k\|x\|^2$
with equality at $e_k$. The Courant–Fischer form is proved by the dimension
count worked in Exercise 8. $\blacksquare$

> **Reading (this *is* PCA).** Read $\langle Tx, x\rangle$ as "the variance of the
> data in direction $x$" (Chapter 10 makes this literal: $\langle \mathcal C x, x
> \rangle = \operatorname{Var}\langle X, x\rangle$). Then Theorem 5.1 says: the
> first principal component $e_1$ is the **direction of maximal variance**; the
> $k$-th is the direction of maximal variance **among those orthogonal to the
> previous ones**; and the variance captured is $\lambda_k$. This is the textbook
> definition of principal components — now a theorem about a covariance operator on
> a function space.

> **Exercise 8 (\*necessary).** Prove the Courant–Fischer min–max identity $\lambda_k = \max_{\dim
> V = k}\min_{x\in V,\,\|x\|=1}\langle Tx,x\rangle$. (Hint: any $k$-dimensional $V$
> meets $\{e_1,\dots,e_{k-1}\}^\perp$; and $V = \operatorname{span}\{e_1,\dots,e_k\}$
> attains it.)

### Theorem 5.2 (optimal low-rank approximation)
Let $T_n = \sum_{k=1}^n \lambda_k\langle\cdot, e_k\rangle e_k$ (the truncation to
the top $n$ eigencomponents). Then $T_n$ is the **best rank-$\le n$ approximation**
of $T$ in both the operator and Hilbert–Schmidt norms:
$$
\|T - T_n\| = |\lambda_{n+1}|, \qquad
\|T - T_n\|_{\mathrm{HS}}^2 = \sum_{k>n}\lambda_k^2,
$$
and no operator $S$ of rank $\le n$ achieves a smaller error in either norm
(Eckart–Young).

*Proof.* $T - T_n = \sum_{k>n}\lambda_k\langle\cdot,e_k\rangle e_k$ is compact
self-adjoint with eigenvalues $\{\lambda_k\}_{k>n}$, so its operator norm is the
top one, $|\lambda_{n+1}|$ (Lemma 3.2 applied to $T - T_n$: its norm is the
largest eigenvalue modulus), and its HS norm squared is $\sum_j\|(T-T_n)e_j\|^2 =
\sum_{k>n}\lambda_k^2$ (computing in the eigenbasis completed across $\ker T$).

*Optimality in operator norm.* Suppose $S$ has rank $\le n$. The restriction of
$S$ to the $(n+1)$-dimensional space $E := \operatorname{span}\{e_1,\dots,
e_{n+1}\}$ has rank $\le n < \dim E$, so by rank–nullity there is $x \ne 0$ in
$E$ with $Sx = 0$. For such $x$,
expanding in the eigenbasis,
$\|(T-S)x\|^2 = \|Tx\|^2 = \sum_{k\le n+1}\lambda_k^2|\langle x,e_k\rangle|^2 \ge
\lambda_{n+1}^2\|x\|^2$, forcing $\|T - S\| \ge \lambda_{n+1}$.

*Optimality in Hilbert–Schmidt norm* is the Mirsky half of the
Eckart–Young–Mirsky theorem; its standard proof runs through singular-value
inequalities that this book does not develop, and we **cite** it (no later
result relies on this half; the operator-norm half above and the error formulas
are what Chapter 10 uses). $\blacksquare$

> **Reading (this is dimension reduction).** Theorem 5.2 is the exact justification
> of keeping the top $n$ principal components: the truncation $T_n$ is the
> *optimal* $n$-dimensional summary of $T$, and the error it leaves —
> $\sum_{k>n}\lambda_k^2$ in HS norm, or in statistical terms the **unexplained
> variance** $\sum_{k>n}\lambda_k$ — is as small as any rank-$n$ object can make it.
> The "scree plot" of $\lambda_k$ and the rule "retain enough components to explain
> $95\%$ of variance" are this theorem in applied dress.

### Proposition 5.3 (functional calculus and the square root)
For a positive compact self-adjoint $T$ and a function $g : [0,\infty) \to
\mathbb{R}$ with $g(0) = 0$ and $\sup_k |g(\lambda_k)| < \infty$, define
$g(T)x = \sum_k g(\lambda_k)\langle x,e_k\rangle e_k$. Then $g(T)$ is a bounded
self-adjoint operator with $\|g(T)\| = \sup_k|g(\lambda_k)|$, and $\sqrt{T} :=
g(T)$ with $g = \sqrt{\cdot}$ is the unique positive operator with
$(\sqrt T)^2 = T$.

*Proof.* The series converges for every $x$ by Riesz–Fischer (Theorem 2.3 of
Ch. 4: the coefficients $g(\lambda_k)\langle x, e_k\rangle$ are square-summable
since $|g(\lambda_k)|$ is bounded and Bessel applies), and Parseval gives
$\|g(T)x\|^2 = \sum_k |g(\lambda_k)|^2|\langle x,e_k\rangle|^2 \le
\sup_k|g(\lambda_k)|^2\,\|x\|^2$, with equality approached along $x = e_k$; so
$g(T)$ is bounded with the stated norm. Self-adjointness holds because the
coefficients $g(\lambda_k)$ are real ($\langle g(T)x, y\rangle = \sum_k
g(\lambda_k)\langle x,e_k\rangle\overline{\langle y,e_k\rangle} = \langle x,
g(T)y\rangle$, by continuity of the inner product). For $g = \sqrt\cdot$
(bounded on $[0,\lambda_1]$): $(\sqrt T)^2 e_k = (\sqrt{\lambda_k})^2 e_k =
\lambda_k e_k = Te_k$ and both sides vanish on $\ker T$, so $(\sqrt T)^2 = T$ on
$\overline{\operatorname{span}}(\{e_k\}\cup\ker T) = H$ (Theorem 4.1(2));
positivity is immediate from $\sqrt{\lambda_k} \ge 0$ and Parseval. Uniqueness:
a positive square root commutes with $T$ (from $S^2 = T$: $ST = S^3 = TS$),
hence preserves each eigenspace and $\ker T$, and must act there as the
nonnegative scalar root (carried out in Exercise 9). $\blacksquare$

> **In practice.** The square root and, where $T$ is invertible on its range, the
> inverse $T^{-1/2}$, are the **whitening / Mahalanobis** transforms of functional
> data: $T^{-1/2}$ rescales each principal direction by $1/\sqrt{\lambda_k}$ to make
> the covariance the identity, exactly as in multivariate statistics — but now the
> "coordinates" are the eigenfunctions $e_k$.

> **Exercise 9.** Construct the positive square root $\sqrt T$ of a positive
> compact self-adjoint $T$ via the functional calculus, and prove it is the unique
> positive operator with $(\sqrt T)^2 = T$.

---

## 6. The capstone example: diagonalizing the Brownian operator

### Example 6.1 (Karhunen–Loève expansion of Brownian motion)
Let $T$ be the integral operator on $L^2[0,1]$ with kernel $k(s,t) = \min(s,t)$
(Example 5.4 of Ch. 6): compact (HS, since $k \in L^2$), self-adjoint (real
symmetric), positive. Solve $Te = \lambda e$, i.e.
$$
\int_0^1 \min(s,t)\,e(t)\,dt = \lambda\,e(s),
\qquad\text{i.e.}\qquad \int_0^s t\,e(t)\,dt + s\!\int_s^1 e(t)\,dt = \lambda e(s).
$$
For $\lambda \ne 0$ the right side of the equation is a continuous function of
$s$ (integrals of $L^1$ functions), so $e$ is continuous; feeding that back, the
right side is then $C^1$, so $e$ is $C^1$, and once more, $C^2$ — the standard
bootstrap that legitimizes differentiating. Differentiating once gives $\lambda
e'(s) = \int_s^1 e(t)\,dt$; differentiating
again, $\lambda e''(s) = -e(s)$, i.e. $e'' + \omega^2 e = 0$ with $\omega^2 =
1/\lambda$. The boundary conditions fall out of the integral equation: at $s=0$,
$\lambda e(0) = 0 \Rightarrow e(0) = 0$; at $s=1$, $\lambda e'(1) = \int_1^1 e = 0
\Rightarrow e'(1) = 0$. So $e(s) = \sin(\omega s)$ with $\cos\omega = 0$, giving
$$
\omega_k = \Big(k - \tfrac12\Big)\pi, \qquad
\lambda_k = \frac{1}{\big((k-\tfrac12)\pi\big)^2}, \qquad
e_k(t) = \sqrt2\,\sin\!\Big(\big(k-\tfrac12\big)\pi t\Big), \quad k = 1,2,\dots
$$
(the $\sqrt2$ normalizes $\int_0^1 e_k^2 = 1$). The eigenvalues are positive and
$\lambda_k \to 0$ like $k^{-2}$, exactly as the spectral theorem requires, and the
eigenfunctions form an orthonormal basis of **all** of $L^2[0,1]$ because $\ker T
= \{0\}$: by the positivity identity of Example 5.4 (Ch. 6), $\langle Tf,
f\rangle = \int_0^1\big(\int_u^1 f\big)^2 du$, so $Tf = 0$ forces $\int_u^1 f = 0$
for a.e. $u$, hence $f = 0$ a.e. By the spectral theorem,
$$
\min(s,t) = \sum_{k=1}^\infty \lambda_k\, e_k(s)\,e_k(t)
= \sum_{k=1}^\infty \frac{2\,\sin\!\big((k-\tfrac12)\pi s\big)\sin\!\big((k-\tfrac12)\pi t\big)}{\big((k-\tfrac12)\pi\big)^2},
$$
as an identity in $L^2([0,1]^2)$ (the Hilbert–Schmidt expansion of the kernel,
Theorem 7.2 of Ch. 6); Mercer's theorem — previewed in Exercise 10 — upgrades the
convergence to uniform.
This is the **Karhunen–Loève expansion of Brownian motion** (Chapter 10): Brownian
motion is $W(t) = \sum_k \sqrt{\lambda_k}\,Z_k\,e_k(t)$ with i.i.d. standard normal
$Z_k$ — its principal components are sine functions, with variances $\lambda_k$.
$\square$

> **Exercise 10 (\*necessary).** Verify the **trace identity** $\sum_{k=1}^\infty \lambda_k =
> \int_0^1 k(s,s)\,ds$ for Example 6.1: show $\sum_k \big((k-\tfrac12)\pi\big)^{-2}
> = \tfrac12 = \int_0^1 s\,ds$. (Use $\sum_{k\ge1}(k-\tfrac12)^{-2} = \pi^2/2$.)
> This previews **Mercer's theorem**: for a continuous positive-definite kernel,
> $k(s,t) = \sum_k \lambda_k e_k(s)\overline{e_k(t)}$ converges uniformly and
> $\sum_k\lambda_k = \int k(s,s)\,ds$ (the total variance).

---

## 7. What we built, and the bridge to Chapter 8 and Part II

Part I culminates here. We isolated the **compact operators** — those that tame the
non-compact unit ball (§1) — and proved **Hilbert–Schmidt $\Rightarrow$ compact**,
so integral and covariance operators qualify (Theorem 1.8). We saw that
self-adjointness alone is not enough for eigenvalues (Example 2.4), that a
self-adjoint operator attains its norm on the diagonal (Lemma 3.1), and that
**compactness manufactures a top eigenvalue** (Lemma 3.2). Iterating gave the
**spectral theorem** (Theorem 4.1): a compact self-adjoint operator is diagonal in
an orthonormal eigenbasis with real eigenvalues $\lambda_k \to 0$. Its
consequences are PCA itself — the **Rayleigh/min–max** characterization of
eigenvalues as maximal variances (Theorem 5.1) and the **optimality of truncation**
for dimension reduction (Theorem 5.2) — and we diagonalized the **Brownian
covariance operator** explicitly (Example 6.1), meeting the Karhunen–Loève
expansion in advance.

**Two roads now open.** Chapter 8 (**reproducing kernel Hilbert spaces**) returns
to the defect that pointwise evaluation is discontinuous on $L^2$ (Chapters 1, 5):
it builds the Hilbert spaces of genuine functions where evaluation *is* continuous,
governed by a positive-definite kernel whose eigen-decomposition is exactly the
Mercer expansion glimpsed in Exercise 10 — the bridge between this spectral theory
and statistical learning. Then **Part II** begins: a random function has a **mean
function** and a **covariance operator** (Chapter 9), the covariance operator is
compact positive self-adjoint, and the spectral theorem applied to it is the
**Karhunen–Loève expansion / functional PCA** (Chapter 10) — the optimal
coordinates in which to do statistics on functions. Everything we built in Part I
was for this.

---

## Appendix A — Solutions to the exercises

**Exercise 1.** If $I$ were compact, $I(B) = B$ would be relatively compact, i.e.
the closed unit ball would be compact — contradicting Riesz's theorem (Theorem 7.3
of Ch. 2) in infinite dimensions. Equivalently, an orthonormal sequence $(e_k)$ is
bounded but $Ie_k = e_k$ has no convergent subsequence ($\|e_k - e_m\| = \sqrt2$).
So $I$ is not compact; compactness genuinely excludes the identity. $\blacksquare$

**Exercise 2.** For $k(s,t) = \sum_{i=1}^n a_i(s)\overline{b_i(t)}$,
$(Tf)(s) = \int k(s,t)f(t)\,dt = \sum_{i=1}^n a_i(s)\int \overline{b_i(t)}f(t)\,dt
= \sum_{i=1}^n \langle f, b_i\rangle\, a_i(s)$, so $\operatorname{ran}T \subseteq
\operatorname{span}\{a_1,\dots,a_n\}$ has dimension $\le n$. A finite-rank operator
is compact (Proposition 1.3). $\blacksquare$

**Exercise 3.** With $x = \sum_j\langle x,e_j\rangle e_j$, linearity and the
triangle inequality give $\|T(I-P_N)x\| = \|\sum_{j>N}\langle x,e_j\rangle Te_j\|
\le \sum_{j>N}|\langle x,e_j\rangle|\,\|Te_j\|$; Cauchy–Schwarz on the two
sequences $(\langle x,e_j\rangle)_{j>N}$ and $(\|Te_j\|)_{j>N}$ bounds this by
$(\sum_{j>N}|\langle x,e_j\rangle|^2)^{1/2}(\sum_{j>N}\|Te_j\|^2)^{1/2} \le \|x\|
(\sum_{j>N}\|Te_j\|^2)^{1/2}$ (Bessel). So $\|T - TP_N\| \le (\sum_{j>N}
\|Te_j\|^2)^{1/2}$, and this tail of the convergent series $\sum_j\|Te_j\|^2 =
\|T\|_{\mathrm{HS}}^2$ tends to $0$ — exactly where finiteness of the HS norm is
used. $\blacksquare$

**Exercise 4.** $Mf = \lambda f$ means $(t-\lambda)f(t) = 0$ for a.e. $t$; the set
$\{t : t = \lambda\}$ is a single point, hence null, so $t - \lambda \ne 0$ a.e.,
forcing $f = 0$ in $L^2$. Thus $M$ has no eigenvalues. If $M$ were compact, being
self-adjoint and nonzero it would have an eigenvalue by Lemma 3.2 — contradiction.
So $M$ is not compact. $\blacksquare$

**Exercise 5.** For $T = \big(\begin{smallmatrix}0&1\\0&0\end{smallmatrix}\big)$
and $x = (x_1, x_2)$ with $|x_1|^2 + |x_2|^2 = 1$: $Tx = (x_2, 0)$, so $\langle Tx,
x\rangle = x_2\overline{x_1}$, and $|\langle Tx,x\rangle| = |x_1||x_2| \le \tfrac12$
(AM–GM), attained at $|x_1| = |x_2| = 1/\sqrt2$. But $\|T\| = 1$ (its only nonzero
singular value: $T^*T = \operatorname{diag}(0,1)$). So $\sup_{\|x\|=1}|\langle Tx,x
\rangle| = \tfrac12 < 1 = \|T\|$, and Lemma 3.1 fails — because $T$ is not
self-adjoint ($T^* \ne T$). $\blacksquare$

**Exercise 6.** If $Tx = \lambda x$, $Ty = \mu y$ with $\lambda \ne \mu$ (real by
Prop. 2.3(2)), then $\lambda\langle x,y\rangle = \langle Tx, y\rangle = \langle x,
Ty\rangle = \overline\mu\langle x,y\rangle = \mu\langle x,y\rangle$, so $(\lambda -
\mu)\langle x,y\rangle = 0$ and $\langle x,y\rangle = 0$. For $A = \operatorname
{diag}(1,2)$ on $\mathbb{R}^2$, eigenvectors $e_1, e_2$ are orthogonal — the
familiar fact, now seen as an instance. $\blacksquare$

**Exercise 7 (positive $\Rightarrow$ nonnegative eigenvalues).** If $T$ is positive
and $Te = \lambda e$ with $\|e\| = 1$, then $\lambda = \langle Te, e\rangle \ge 0$.
Combined with Prop. 2.3(4), $\sigma(T) \subseteq [0,\infty)$, and the spectral
eigenvalues may be ordered $\lambda_1 \ge \lambda_2 \ge \cdots \ge 0$.
$\blacksquare$

**Exercise 8 (Courant–Fischer).** Suppose $V \subseteq H$ with $\dim V = k$. The
linear map $V \to \mathbb{F}^{k-1}$, $x \mapsto \big(\langle x, e_1\rangle,
\dots, \langle x, e_{k-1}\rangle\big)$, has $\dim V = k > k-1$, so by
rank–nullity its kernel contains a nonzero $x$ — that is, $V$ meets
$\{e_1,\dots,e_{k-1}\}^\perp$ in a nonzero vector. For that $x$, the Rayleigh
bound of Theorem 5.1 gives $\langle Tx,x\rangle \le \lambda_k\|x\|^2$, so
$\min_{x\in V,\|x\|=1}\langle Tx,x\rangle \le \lambda_k$ for *every*
$k$-dimensional $V$. Taking $V = \operatorname{span}\{e_1,\dots,e_k\}$ achieves
$\lambda_k$: on this $V$, $\langle Tx,x\rangle = \sum_{j\le k}\lambda_j
|\langle x,e_j\rangle|^2 \ge \lambda_k\|x\|^2$ (each $\lambda_j \ge \lambda_k$
for $j \le k$), with equality at $x = e_k$. Hence
$\max_{\dim V=k}\min_{x\in V,\|x\|=1}\langle Tx,x\rangle = \lambda_k$. $\blacksquare$

**Exercise 9 (the square root).** Define $\sqrt T\,x = \sum_k \sqrt{\lambda_k}
\langle x,e_k\rangle e_k$ (legitimate: $\sqrt{\lambda_k} \to 0$, so $\sqrt T$ is
even compact). It is self-adjoint and positive (diagonal with nonnegative
entries), and $(\sqrt T)^2 x = \sum_k(\sqrt{\lambda_k})^2\langle x,e_k\rangle e_k =
\sum_k\lambda_k\langle x,e_k\rangle e_k = Tx$. Uniqueness: any positive $S$ with
$S^2 = T$ commutes with $T$ ($ST = S^3 = TS$), hence preserves each eigenspace
($Tx = \lambda x \Rightarrow T(Sx) = S(Tx) = \lambda\,Sx$). On the
finite-dimensional $\lambda_k$-eigenspace, $S$ is positive self-adjoint with
$S^2 = \lambda_k I$, so by the finite-dimensional spectral theorem its
eigenvalues $\mu \ge 0$ satisfy $\mu^2 = \lambda_k$, forcing $S =
\sqrt{\lambda_k}\,I$ there. On $\ker T$: $\|Sx\|^2 = \langle S^2 x, x\rangle =
\langle Tx, x\rangle = 0$, so $S$ vanishes there. Thus $S$ agrees with $\sqrt T$
on $\{e_k\} \cup \ker T$, whose closed span is $H$ (Theorem 4.1(2)), so $S =
\sqrt T$ by linearity and continuity. $\blacksquare$

**Exercise 10.** $\sum_{k\ge1}\lambda_k = \sum_{k\ge1}\big((k-\tfrac12)\pi\big)^{-2}
= \pi^{-2}\sum_{k\ge1}(k-\tfrac12)^{-2}$. Now $\sum_{k\ge1}(k-\tfrac12)^{-2} =
\sum_{\text{odd } m\ge1} (m/2)^{-2} = 4\sum_{\text{odd }m}m^{-2} = 4\cdot
\tfrac{\pi^2}{8} = \tfrac{\pi^2}{2}$ (using $\sum_{\text{odd}}m^{-2} = \pi^2/8$ from
Ch. 4, Exercise 6). Hence $\sum_k\lambda_k = \pi^{-2}\cdot\tfrac{\pi^2}{2} =
\tfrac12 = \int_0^1 s\,ds = \int_0^1 \min(s,s)\,ds$, confirming the trace identity.
$\blacksquare$

---

← [Chapter 6: Operators, functionals & Riesz](06_operators_riesz.md) · [README](README.md) · → [Chapter 8: Reproducing kernel Hilbert spaces](08_rkhs.md)
