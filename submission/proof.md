# A finite fidelity bound for preparing W states from a Bell triangle

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-90323 / Partial solution / 18 December 2026

## 1. Result

A Bell triangle consists of one Bell pair on each of $AB,BC,CA$.
Let $\rho$ be the output of any trace-preserving separable channel on
$n$ triangles, and let $w=|W\rangle^{\otimes m}$, where
$|W\rangle=(|100\rangle+|010\rangle+|001\rangle)/\sqrt3$.
The fidelity convention is $F=\langle w|\rho|w\rangle$. All logs are
base two unless indicated otherwise.

**Theorem 1.** For every $n\ge0$ and $m\ge1$,
$$
 F\le\min\left\{1,\sqrt{\frac{8^n}{3^m}}\right\}.               \tag{1}
$$
More generally replace $8^n$ by $D_{AB}D_{BC}D_{CA}$ for three
maximally entangled links with arbitrary positive integer Schmidt
ranks. The bound holds for LOCC, including limits. It applies to the
complete output and also bounds the probability of exact heralded
success when all other outcomes are retained as failures.

In particular, at full trace-norm error at most $\epsilon<2$,
$$
 m\le \frac{3n-2\log(1-\epsilon/2)}{\log3},
$$
by measuring the target projector. For $m=\lfloor Rn\rfloor$ with
$R>3/\log 3$, the fidelity is at most
$\sqrt3\,2^{-n(R\log3-3)/2}$. At $m=2n$ this gives $(8/9)^{n/2}$,
even though the bipartite Schmidt rank test does not exclude exact
preparation there. We do not claim an optimal exponent.

**Scope.** The existing balance argument in [1,3] already gives
the limiting upper endpoint $3/\log 3$. Section 7 shows that all budgets in the two-sided profile test
together give this same ceiling. Equation (1) gives a direct
finite estimate with no polynomial penalty, and §5 treats nonuniform
pure links. The interval for vanishing error remains
$$
 \frac{3}{2h_2(1/3)}\ \le\ R_{\triangle\to W}\ \le\
 \frac3{\log3}.
$$
The lower endpoint uses local preparation, compression and
teleportation [1,2], rotating the central party. The proposal also
asks how far the marginal-balance bound itself could be sharpened by
determining the regularized pair relative entropy of entanglement.
Section 6 clarifies that question using an existing equality [4].

The main argument needs neither the asymptotic balance theorem nor a
regularized entanglement calculation. It bounds each channel branch by
interpolating between a Fourier estimate and the branch's actual output
norm. The final sum uses the trace-preserving constraint.

\newpage

## 2. A one-branch matrix inequality

Use $^*$ for adjoint, $\mathsf T$ for transpose, $\|\cdot\|_F$ for
Frobenius norm, $\|\cdot\|_*$ for the sum of singular values and
$\|\cdot\|_{\rm op}$ for the largest. Represent three-party vectors as
matrices across $A:BC$, first index for rows. For now let $W$ denote
any target matrix of Frobenius norm one, and $\sigma=WW^*$ its
$A$ marginal. Let $X$ be the matrix after applying Bob's and
Charlie's branch maps to the input, with Alice's map $A$ still to
be applied. Write $L=W X^*$. Thus the branch vector has matrix $AX$
and the modulus of its overlap with the target is
$|\operatorname{tr}(A^*L)|$.

**Lemma.** Without any invertibility assumption,
$$
 |\operatorname{tr}(A^*L)|^2\le
 \|\sigma^{1/2}L\|_*\,\|A\|_F\,\|AX\|_F.                     \tag{2}
$$

**Proof.** Write $A=U P$ with $P=(A^*A)^{1/2}$ and $U$ the polar
partial isometry. Use powers on positive eigenvalues and zero on the
kernel for all complex exponents, including zero. In the closed strip
$0\le\Re z\le1$ set
$$
 f(z)=\operatorname{tr}\left(P^{2z}U^*\sigma^{1/2-z}L\right).
$$
This is a finite sum of exponentials bounded on the strip; the
zero-eigenvalue convention adds no terms. At $1/2$ we get
$\operatorname{tr}(A^*L)$, since the range of $L$ lies in the support
of $\sigma$.

For $z=\mathrm i t$ the imaginary powers are contractions. By duality
of trace and operator norms, $|f(\mathrm i t)|\le\|\sigma^{1/2}L\|_*$.
At $1+\mathrm i t$ substitute $P^2=A^*A$ and cycle factors to get
$$
 f(1+\mathrm i t)=\operatorname{tr}\left[
 (\sigma^{-1/2}L A^*) (A P^{2\mathrm i t} U^*\sigma^{-\mathrm i t})
 \right].
$$
The second factor has Frobenius norm at most $\|A\|_F$. The first is
$\sigma^{-1/2}W(AX)^*$, of Frobenius norm at most $\|AX\|_F$, since
$\sigma^{-1/2}W$ is a partial isometry. Frobenius Cauchy--Schwarz and
the three-lines inequality give (2).

For clarity, if the two bounds are $M_0,M_1$, multiply $f(z)$ by
$(M_0+\delta)^{z-1}(M_1+\delta)^{-z}\exp(\delta z(z-1))$,
$\delta>0$. Its modulus is at most one on the vertical sides and on
the horizontal sides of sufficiently tall rectangles. Apply the
maximum modulus principle at the midpoint and send $\delta$ to zero.
This also covers a zero bound. $\square$

\newpage

## 3. The Fourier estimate

Let $\psi$ be any normalized input, with local dimensions $d_A,d_B,d_C$.
Its product norm $\Lambda(\psi)$ is the largest absolute overlap
with three local unit vectors. Write $\Psi$ for its matrix across
$A:BC$. For a product branch $A\otimes B\otimes C$,
$$
 X=\Psi(B\otimes C)^{\mathsf T}.
$$
For the target $W$ representing $w$, we claim
$$
 \|\sigma^{1/2} W X^*\|_*
 \le 3^{-m/2}\Lambda(\psi)\|B\|_F\|C\|_F .                   \tag{3}
$$

Choose $m$ independent uniform cube roots of unity $t_j$ and put
$$
 v(t)=\bigotimes_{j=1}^m(|0\rangle+t_j|1\rangle),\qquad
 \eta(t)=\prod_j\overline{t_j}.
$$
We have $\mathbb E vv^*=I$ since all binary characters are distinct.
Moreover
$$
 w=3^{-m/2}\mathbb E\,[\eta(t)\ v(t)\otimes v(t)\otimes v(t)] .
$$
Indeed at each position the total number of ones must be one
modulo three, which among $0,1,2,3$ means exactly one.
The marginal $\sigma=\operatorname{diag}(2/3,1/3)^{\otimes m}$
is diagonal and every entry of $v$ has modulus one, so
$\|\sigma^{1/2}v(t)\|=1$ identically.

In matrix form each term of $\sigma^{1/2} W X^*$ before averaging
and scaling is, up to phase, the outer product
$$
 (\sigma^{1/2}v)\left[ X(\overline v\otimes\overline v)\right]^* .
$$
Its trace norm is at most
$\Lambda(\psi)\|B^*v\|\,\|C^*v\|$: contract the residual vector
on Alice against any unit vector and use the definition of the
product norm. By the triangle inequality and Cauchy--Schwarz,
$$
 \mathbb E\big[\|B^*v\|\,\|C^*v\|\big]
 \le \sqrt{\mathbb E\|B^*v\|^2\ \mathbb E\|C^*v\|^2}
 =\|B\|_F\|C\|_F .
$$
This proves (3). The two random factors can be strongly correlated;
no independence between parties was used.

\newpage

## 4. Summation and specialization

**Theorem 2.** For any normalized pure input $\psi$ as in §3 and
any trace-preserving separable channel with $m$ target W copies,
$$
 F\ \le\ \Lambda(\psi)\sqrt{d_A d_B d_C /3^m}.               \tag{4}
$$
One may restrict to the local supports of the input.

**Proof.** Write the product Kraus operators as $K_j=A_j\otimes
B_j\otimes C_j$. By (2) and (3) each squared overlap satisfies
$$
 |\langle w|K_j|\psi\rangle|^2\le
 3^{-m/2}\Lambda(\psi)\|K_j\|_F\,\|K_j\psi\| .
$$
The left sides sum to $F$. Completeness gives both
$\sum_j\|K_j\|_F^2=\operatorname{tr}I=d_A d_B d_C$ and
$\sum_j\|K_j\psi\|^2=1$. Applying Cauchy--Schwarz proves (4).
Precomposing the channel with the isometries from the local supports
preserves the hypotheses. Finite-dimensional separable channels
admit finite product Kraus representations, and the fidelity estimate
passes directly to limits. $\square$

**Proof of Theorem 1.** Write the three link dimensions as $a,b,c$ in
cyclic order, and $D=abc$. The pure input is
$$
 |\tau\rangle=D^{-1/2}\sum_{i=1}^a\sum_{j=1}^b\sum_{k=1}^c
 |ki\rangle_A |ij\rangle_B |jk\rangle_C .
$$
It has dimension product $D^2$. The product overlap is
$D^{-1/2}$ times the absolute trace of the product of three
compatible matrices of Frobenius norm one. This trace is at most
one by Cauchy--Schwarz and submultiplicativity, and equals one for
matching matrix units. Thus $\Lambda(\tau)=D^{-1/2}$, giving the
claim by (4). For $n$ standard triangles, $a=b=c=2^n$. $\square$

**Other uniform supports.** The same proof works on three subsets of a
finite abelian group, with $N>0$ permitted triples defined by
$x+y+z=b$ and the target the equal positive superposition of these
triples. Replace $3^m$ by $N$ in (3) and (4). Average over a uniform
character $\chi$, using local vectors of entries $\chi(x)$ on
each subset and common phase $\overline{\chi(b)}$.
Character orthogonality gives the expansion and the identity second
moments. The marginal on Alice is diagonal since fixed $y,z$
determine at most one $x$. Thus the weighted vector still has
unit norm. Unused symbols need no special treatment.

\newpage

## 5. Nonuniform links: the cost of spectral fluctuations

Here the input is $n$ copies of a triangle of three fixed finite
bipartite pure states. On edge $e$ let $p_e$ be its positive squared
Schmidt coefficients. Draw $X_e$ independently from their respective
laws and set
$$
 Z=\sum_e-\log p_e(X_e),\qquad
 H=\mathbb EZ=\sum_e H(p_e),\qquad V=\operatorname{Var}Z .
$$
For $Z_n$ the sum of $n$ independent copies of $Z$ and
$T_n=(n+1)^{\sum_e|\operatorname{supp}p_e|}$ we have, for every
real $u$,
$$
 \sqrt F\ \le\ \sqrt{\Pr\{Z_n>u\}}
      +\sqrt{T_n}\, 2^{(u-m\log3)/4}.                        \tag{5}
$$

**Proof.** Group each edge's Schmidt strings by empirical counts.
For one triple of types $t$ there are $D_t$ triples of strings,
each with the same squared coefficient $2^{-z_t}$. The resulting
normalized vector $\tau_t$ is a triangle of maximally entangled
links with dimension product $D_t$. Its squared weight is
$w_t=D_t 2^{-z_t}$, so $D_t\le2^{z_t}$. There are at most $T_n$
type triples. The input is the **coherent** sum
$\sum_t\sqrt{w_t}\,\tau_t$ with orthogonal summands in the original
Schmidt bases.

The map $v\mapsto(\langle w|K_j v\rangle)_j$ is a contraction
by completeness, with squared output norm $F$ on the input.
For $z_t>u$ use this contraction on the entire tail, of norm
$\sqrt{\Pr\{Z_n>u\}}$. Each remaining normalized vector contributes
norm at most $(D_t/3^m)^{1/4}$ by Theorem 1 after local embeddings.
Use the triangle inequality and $\sum_t\sqrt{w_t}\le\sqrt{T_n}$
to obtain (5). Measuring the types would not by itself justify this
upper bound on arbitrary channels. $\square$

For $\liminf m/n>H/\log 3$, choose $u$ strictly between $nH$
and $m\log3$ with linear gaps. The resulting fidelity decays
exponentially, by the bounded independent sum tail bound.
If $V>0$ and $m\log3=nH+s\sqrt n+o(\sqrt n)$ then
$$
 \limsup F\le 1-\Phi(s/\sqrt V)
$$
where $\Phi$ is the standard normal distribution function. Indeed set
$u=m\log3-2\log T_n-4\log n$ so the second term equals $1/n$,
and apply the central limit theorem. If $V=0$ each positive spectrum
is uniform, and Theorem 1 applies without the type-count penalty.

\newpage

## 6. Literature check and scope

The problem [1] gives the upper bound $2/h$ from a single
bipartition, where $h=h_2(1/3)=\log3-2/3$. The sharper ceiling comes
from a balance law. In particular [3, Theorem S1, (S315)] covers
fixed error below one in half trace distance for separable channels.
At zero budget the profile is the regularized relative entropy of
entanglement of the pair. The triangle's $AB$ marginal consists of
one Bell pair and local noise; its value is one by adding and discarding
local states. The input has cut entropies two and the target has
cut entropies $h$ per copy. Thus the relevant side of the balance
inequality is
$$
 1-R E_R^\infty(\rho_{AB}^{W})\le2(2-Rh).
$$

**An existing exact value.** In [1] the efficiency of this test is
discussed using an interval for the pair value. Zhu, Chen and Hayashi
[4, Eq. (37), immediately after Proposition 12] give the regularized
value for the reduction of a generalized Dicke state after tracing
out one party. Specialize to three parties and multiplicities $(2,1)$.
The reduced state is
$\rho_{AB}^{W}=(2/3)|\Psi^+\rangle\langle\Psi^+|+(1/3)|00\rangle
\langle00|$ with $|\Psi^+\rangle=(|01\rangle+|10\rangle)/\sqrt2$.
Their formula yields
$$
 E_R^\infty(\rho_{AB}^{W})=\log(9/4)-h=\log3-4/3,
 \qquad 2h-E_R^\infty(\rho_{AB}^{W})=\log3 .
$$
Consequently **this zero-budget test** gives exactly the endpoint
$3/\log3$, not a smaller value in the proposed calibration interval.
The identity is due to [4]. Neither the identity nor the limiting
ceiling is our novelty claim. The finite interpolation proof gives
(1) directly and without reliance on the preprint [3].

\newpage

## 7. The whole two-sided profile test has the same ceiling

**Proposition.** Even imposing [3, Eq. (5), or Supplement (S315)]
on this conversion for **all** budgets and permutations simultaneously
does not exclude $R_*=3/\log3$.

Write $L=\log3$ and $c=L-4/3$. Let $e(t)$ be the W pair's regularized
relative entropy distance to Schmidt number at most $\lfloor2^{nt}\rfloor$
on $n$ copies, normalized per copy and taken in the limit. By
[3, (S95), (S100), (S101)] this profile is convex, nonincreasing,
1-Lipschitz and nonnegative; $e(0)=c$ by §6 and $e(1)=0$ by dimension.
The input pair's profile is $[1-t]_+$: append or trace out the
independent local noise at no cost. For the remaining Bell pair the
values at zero and one are one and zero, so the unit Lipschitz bound
and the convex chord coincide on $[0,1]$.

At $R=R_*$ put $\Delta=2-Rh=(2-L)/L>0$. All permutations give the
same condition. In the notation of [3] it reduces to
$$
 -\Delta \le d(t):=[1-t]_+-R\,e(t/R)\le 2\Delta ,
 \qquad t\ge0 .
$$
Indeed the three cut losses are all $\Delta$, and the output pair's
total profile for one input unit is $R\,e(t/R)$. By the Lipschitz
bound $d$ is nonincreasing up to one, and by monotonicity of $e$
it is nondecreasing thereafter, eventually vanishing. Thus its
maximum is $d(0)=1-Rc=2\Delta$. Its minimum is
$$
 d(1)=-R e(1/R)\ \ge\ -(R-1)c\ >\ -\Delta ,
$$
where the first inequality uses the chord between zero and one.
For the strict inequality, $(3-L)(L-4/3)<2-L$ is equivalent to
$L^2-16L/3+6>0$. This quadratic is decreasing up to $8/5$
and positive there, and $L<8/5$ follows from $3^5<2^8$.
This proves the proposition. Conversely any larger rate fails at
zero budget by §6. This limitation is for the stated test on the
given input and output; it does not imply attainability of $R_*$
or rule out stronger tests.

**Finite checks.** The accompanying diagnostics test the branch
inequalities including complex phases and deficient ranks, product
norm and Fourier identities, and finite type sums. The proposal's
rate checker tests consistency with a lower bound only. Its verdict
cannot establish (1).

## References

1. Q. Qian, [PC-90323 proposal and checker](https://github.com/OpenRSI-Foundation/physics-commons/issues/2937).
2. A. Streltsov, C. Meignant and J. Eisert, [Rates of multi-partite entanglement transformations and applications in quantum networks](https://arxiv.org/abs/1709.09693).
3. J. Gu, C. Wang and X. Qiu, [No finite reversible entanglement-generating set for three-qubit pure states](https://arxiv.org/abs/2612.22293), Supplement S6.3.
4. H. Zhu, L. Chen and M. Hayashi, [Additivity and non-additivity of multipartite entanglement measures](https://arxiv.org/abs/1002.2511), Eqs. (36)–(37).
