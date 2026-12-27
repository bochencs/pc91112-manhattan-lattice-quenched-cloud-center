# PC-91112. Two partitions at a fixed Fourier cutoff

This audit uses the normalization \(d_{\rm fix}=3,\nu=1\) in
T.-M. Nguyen, arXiv:2612.38053v1 (N). The geometry below is that of
N §4.2 with \(\beta=1\). Write \(R\) for the fixed Fourier cutoff.
The first length in N Proposition 4.1 is only a geometric side length.
Its comparison with the intermediate side length follows from subadditivity.
It places no lower bound on the sides of cubes for a given stream.

## 1. A contraction with two partitions

Hold both \(k_R\) and \(s=s_R\ge1\) fixed. Use
\(M_U=M^R(U;s)\) and the weighted norms N(12). Set
\[
 g_x=(p,p)\cdot(\mathbb E M_{D_x}-I)(p,p),
 \qquad \epsilon_x^2=\mathbb E\|M_{D_x}-I\|_{\rm op}^2.
\]
For dyadic \(a\le m\le L/4\) partition \(D_L\) into \(m\)-cubes \(Q\)
and these into \(a\)-cubes \(B\). Each average over cells below has volume
weights. Set \(K_*=\max_{f\subset D_L}|k_R(f)|\) and
\[
 G=\{\max_B\|M_B\|_{\rm op}\le2,\ K_*\le H\}.
\]
There are universal constants \(c_0>0,\ C<\infty,\ 0<\theta<1\)
such that
\[
 \frac{m+a\sqrt s+a(1+H)}L\le c_0
 \quad\Longrightarrow\quad
 g_L\le\theta g_m+C(\epsilon_m^2+\mathbb P(G^c))|p|^2. \tag{S1}
\]

Take the maximizing adjoint potential \(z=z_{D_L}\) from N(81)
with physical data \((s^{-1/2}p,s^{1/2}p)\). On a subcell \(U\)
define \(J^U=(-I+k_{R,U})\nabla(z|_U)\) using its own weights.
The restriction of \(z\) remains adjoint harmonic in the interior by
N(76). Put \(E=\|\nabla z\|^2_{D_L}\),
\(D=\operatorname{av}_Q s^{-1}|\langle J^Q\rangle_Q|^2\).
Then \(\mathbb E E=g_L\), \(0\le g_L\le g_m\) by N(29),(31). Also
\[
 \mathbb E[1_G D]\le C(g_m-g_L+\epsilon_m^2 |p|^2),\qquad
 \|E\|_{L^2(\mathbb P)}\le2\epsilon_m|p|^2 . \tag{S2}
\]
These are N(83),(84). Shrinking the good event by \(K_*\le H\)
preserves the first inequality as its integrand is nonnegative.

Use \(\chi,V\) from N(85) with one slab \(D_L\). For \(U\) of
side \(b=a,m\) let \(V_U=\langle V\rangle_U\).
On \(G\), N(87),(88) give
\[
 \|\sqrt s V\|_{D_L}\le C(1+a\sqrt s/L)\sqrt E,\qquad
 \operatorname{av}_U\|V-V_U\|_U^2
 \le C \frac{b^2/s+a^2}{L^2}E . \tag{S3}
\]
The case \(b=a\) uses the one-cell partition in N(78).

N(12),(16) imply \(\langle W,J^Q\rangle_Q=
\operatorname{av}_{B\subset Q}\langle W,J^B\rangle_B\)
for any one edge field \(W\) on \(Q\). This identity is valid even
for edges shared by four small cubes. Use it with \(W=V-V_Q\) after
applying N(89) on the \(Q\) partition. The result is
\[
 \langle V,J^{D_L}\rangle_{D_L}=
 \operatorname{av}_Q V_Q\cdot\langle J^Q\rangle_Q+
 \operatorname{av}_B (V_B-V_{Q(B)})\cdot\langle J^B\rangle_B+
 \operatorname{av}_B\langle V-V_B,J^B\rangle_B . \tag{S4}
\]
No restriction identity for the edge values of \(J^Q\) is needed.

* The first term is at most \(C(1+a\sqrt s/L)\sqrt{E D}\) in absolute value.
* Jensen and additivity bound
  \(\operatorname{av}_B s|V_B-V_{Q(B)}|^2\) by
  \(\operatorname{av}_Q s\|V-V_Q\|_Q^2\).
  By N(77), \(\operatorname{av}_B s^{-1}|\langle J^B\rangle_B|^2\le4E\).
  Thus the middle term costs at most \(C(m+a\sqrt s)E/L\).
* By N(46), \(\|J^B\|_B\le C(1+H)\|\nabla z\|_B\).
  Use (S3) with \(b=a\) for the last term. Its cost is at most
  \(Ca(1+H)E/L\).

The commutator in N(85) costs at most \(CH E/L\), already covered
since \(a\ge1\). Write \(A=\langle\chi_e\nabla z,\nabla z\rangle_{D_L}\).
The estimates imply on \(G\)
\[
 A\le C\sqrt{E D}+C c_0 E .
\]
Take \(c_0\) small enough that \(C c_0\le1/64\), then apply Young
with cost \(E/64\) to the first term. On \(G^c\), \(A\le E\) and
\(\mathbb E[1_{G^c}E]\le 2\epsilon_m|p|^2\sqrt{\mathbb P(G^c)}\).
By (S2),
\[
 \mathbb E A\le g_L/32+C(g_m-g_L)+C(\epsilon_m^2+\mathbb P(G^c))|p|^2 .
\]
The central cube has volume fraction \(1/8\) and is a union of \(Q\)'s.
Hence N(91) gives \(g_m/8\le2\mathbb E A+4(g_m-g_L)\).
Using \(g_L\le g_m\) gives \(g_m/16\le C_1(g_m-g_L)+
C_2(\epsilon_m^2+\mathbb P(G^c))|p|^2\) with \(C_1\ge4\).
This proves (S1) with \(\theta=1-1/(16C_1)\).

## 2. Only the first intermediate side length needs a variance estimate

For \(m\mid x\) at fixed \(k_R,s\), N(31) gives
\(M_{D_x}\le\operatorname{av}_Q M_Q\) with \(Q\) of side \(m\).
By N(26) and primal inclusion, \(S M_{D_x}^{-1} S\le M_{D_x}\),
where \(S\) swaps the two triples. Thus with
\(b=\|\operatorname{av}_Q M_Q-I\|_{\rm op}\),
\[
 (1+b)^{-1}I\le M_{D_x}\le(1+b)I,\qquad
 \epsilon_x^2\le\epsilon_m^2 . \tag{S5}
\]
The second statement follows by squaring, Jensen and stationarity,
without any independence between cells.

Take \(a\asymp R s^{-B}\) for \(B>20\), \(m\asymp R s^{1/16}\),
\(L\asymp R s^{1/8}\), dyadically rounded. Assume
\[
 \mathbb P\{\max_{B'\subset D_L}\|M_{B'}\|_{\rm op}>2\}=O_N(s^{-N}),
 \quad g_m\le C s^{-2}(1+\log s)^C |p|^2,\quad
 \epsilon_m^2=O(s^{-2-\gamma})\quad(\gamma>0), \tag{S6}
\]
where \(B'\) ranges only over the aligned \(a\)-partition. There are
polynomially many such cubes. Choose \(H=s^3\).
N(43),(44) give \(\mathbb P(K_*>H)\le C L^3 e^{-c s^4}\)
even on the largest cube. N Proposition 4.7 implies \(\log L=O(s^2)\).
Therefore the exceptional probabilities in (S1) are \(O_N(s^{-N})\)
on every step.

Fix one dyadic \(K\ge4\) with \(1/K<c_0/2\). Take \(x_j=K^j m\)
through \(j=n=\lfloor\log_K(L/m)\rfloor\). At each step (S1) applies
for all sufficiently large \(s\), since \(a(\sqrt s+1+H)/m=o(1)\).
By (S5), geometric summation and final subadditivity,
\[
 g_L\le g_{x_n}\le\theta^n g_m+
 \frac C{1-\theta}(\epsilon_m^2+O_N(s^{-N}))|p|^2.
\]
Here \(\theta^n=O(s^{-\tau})\) with
\(\tau=-\log\theta/(16\log K)>0\). Consequently
\(g_L=O(s^{-2-\gamma'})|p|^2\) for any
\(0<\gamma'<\min(\gamma,\tau)\). A bound \(\epsilon_m^2=o(s^{-2})\)
would still suffice for \(g_L=o(s^{-2})\).
The argument compares cells of the same random field throughout.

## 3. Review of the inputs to (S6)

I checked §§1–4 of `PROOF.md`. I found no gap in the application of N to those sections.
Here are the points most sensitive to the choice of cutoff or weight.

* For normalized data \((p,p)\), N(185) applies after division
  by \(\sqrt{s_a}\) in the potential, since N uses \((p,s_a p)\).
  For \((p,-p)\) change \(k_a\) to \(-k_a\) and reverse the flux.
  The zero Dirichlet condition removes all shared-boundary contributions
  when passing from a uniform grid shift to the spatial norm.
* For any \(u=0\) on the boundary of the test cell, skew symmetry
  and N(36) give
  \[
   |\langle \nabla h,\ell\nabla u\rangle|
    \le C\|u\|\|v_a-v_K\|_\infty \|\nabla h\|
  \]
  for every \(h\), including nonzero boundary data. Indeed in the
  pairing with \(u\) only interior values of the divergence act,
  and each centered difference is the sum of two edge differences.
  This proves (7) with the full gradient projection.
* On each smaller cube \(E\), the added potential \(u'\) has zero
  boundary values. All its tangential edge differences on a shared
  face are zero. Its gradient therefore agrees across the partition.
  Every added current pairs to zero with the restriction of any
  gradient on \(Q\). The only part of the new-data flux left out of
  this addition is \(H_E=-\ell(x_E)P\). This gives the sign of the
  residual \(-\ell_E P-H_E\) after assembly. Jensen controls the
  assembled norm, while the first variation is an exact equality
  against the old minimizer. Freezing each realization before taking
  the first variation permits the random choice of \(H_E\).
* The bound on \(M^a(E;s)\) required in §3 comes from the rough
  comparison (9) and concentration on smaller cubes. It does not need
  (12). The improved potential bound (14) follows by applying (10)
  to the expected energy drop after (12). That drop is nonnegative
  by N(31) and bounded by comparing the two expectations with \(I\).
* In (16), the discrepancy field on \(E\) gives two harmonic gradients
  by taking the sum and difference of its two components. Apply (3)
  to each sign. The resulting bound on the mean gradient uses the
  expected drop from \(E\) to \(Q\) at a single cutoff. For a product
  involving the band supremum, restrict to (5) first and then use the
  uniform moment bounds on the complement. Parseval uses normalized
  one-dimensional exponential sums. The endpoint half weights obey
  the same bound since they give an average of two translated
  rectangular sums.

## 4. Independent stronger fluctuation bound

Using §3 of the proof, one can also obtain
\[
 \left(\mathbb E\|M^K(D_m;s)-I\|^2\right)^{1/2}
 \lesssim_{\log} b_1+\frac1s\min(1,K/m). \tag{S7}
\]
This gives (15) without the two intermediate square roots.
All lengths here are within fixed powers of \(s\) of the reference
length. Use \(a\asymp\min(m,K)s^{-B-2}\) as there, enlarging \(B\)
once as required by N Proposition 3.3. Take \(|(p,q)|\le1\).
On each \(Q\) of side \(a\), use the old minimizer for \(k_a\)
and the physical data \(P=p/\sqrt s,\ H=\sqrt s\,q\).
By (13),(14) and N(63) with constant weight,
the averaged squared change is \(O_{\log}(s^{-2}+b_1/s)\)
with overwhelming probability. The old energy average
differs from \(|(p,q)|^2\) by \(O_{\log}(b_1)\) there. The linear
term involving \(\nabla u'\) is \(O_{\log}(s^{-10})\).
Keep the remaining term intact,
\[
 Z=\operatorname{av}_Q\langle\nabla\psi_Q,\ell_Q F_Q\rangle_Q,
 \qquad \ell=k_K-k_a .
\]
Let \(Z_0\) be the expression obtained by integrating the old fields
only against a fresh independent copy of the orientations, keeping
\(\ell\) fixed and the same old fields' joint law within each \(Q\).
Equivalently replace every product of two old field values by its
unconditional expectation. This operation does not condition the
original orientations on \(\ell\).

**The centered term.** Decompose \(\ell\) by oriented line family
and plaquette component. For one such component on a cube with corner
\(x_Q\) its transverse multiplier is
\[
 h(\xi)\exp(i x_Q\cdot\xi)\exp(i(x-x_Q)\cdot\xi),\quad
 |h(\xi)|\le C/|\xi|,\quad 1/K<|\xi|\le1/a .
\]
Here and below only the two transverse coordinates enter the dot
products. Expand the last exponential in multi-indices \(\alpha\).
Each term has a deterministic plaquette weight
\(((x-x_Q)/a)^\alpha\) of absolute value at most one, a factor
\(1/\alpha!\), and a real random coefficient \(Z_{Q,\alpha}\)
with multiplier \(h(\xi)e^{i x_Q\cdot\xi}(ia\xi)^\alpha\).
Reality follows by conjugation at \(-\xi\). Each coefficient has
variance at most \(C\log(K/a)\). Each orientation coefficient is
bounded by the multiplier's \(L^1\) norm, at most \(C/a\).
The covariance with every old plaquette on every cell vanishes
by disjoint bands.

For fixed \(\alpha\) the deterministic plaquette weight gives a
quadratic form \(O_{Q,\alpha}\) in \(Y_Q\). Its symmetric representing
matrix has bounded norm by N(46). Divide by a fixed constant to fit
N(49). Divide the vector \((Z_{Q,\alpha})_Q\) by \(C(1+\log s)\)
to fit N(50). N Proposition 3.3 applies with the polynomial projecting
onto coordinate \(Q\), degree one. Both its Gaussian moment growth
and its coefficient sum are uniform in \(\alpha\) and the number
of cells. Taking moment order two in N(63) gives
\[
 \big\|\operatorname{av}_Q
 (O_{Q,\alpha}-\mathbb E O_{Q,\alpha})Z_{Q,\alpha}\big\|_2
 \le C(1+\log s)s^{-12}
\]
after increasing \(B\). Its choice is independent of \(\alpha\).
Minkowski and \(\sum_\alpha 1/\alpha!=e^2\) yield
\(\|Z-Z_0\|_2\le Cs^{-10}\).
The expansion commutes with these operations by the same summability
and the fixed moment bounds on the old fields and the coefficients.

**The deterministic response.** To compute \(Z_0\), insert a
deterministic unit skew plaquette component with phase
\(\exp(i(x-x_Q)\cdot\xi)\) in the old bilinear form, and average
the old fields. Denote the result by \(A(\xi)\), independent of \(Q\)
by stationarity. By N(46) and the bounded old mean energy,
\[
 |A(\xi)-A(0)|\le C a|\xi|.
\]
For a constant skew component \(J\), N Lemma 2.2 gives
\(\langle\nabla\psi_Q,J_Q\nabla u_Q\rangle_Q=0\)
and N(16) gives \(J_Q P=JP\).
By N(24),(38), \(\mathbb E\langle\nabla\psi_Q\rangle_Q=H/s_a\).
Thus \(A(0)=(H/s_a)\cdot JP\), of size \(O(1/s)\).

The corners \(x_Q\) form a rectangular grid of stride \(a\).
The normalized sum of \(e^{i x_Q\cdot\xi}\) is bounded by
\(C\min(1,(m|\xi|)^{-1})\). Indeed one transverse coordinate
has magnitude at least \(|\xi|/\sqrt2\) and \(|a\xi|\le1\),
so no extra resonance occurs. The factor multiplying \(h\) in
\(Z_0\) is therefore bounded by
\[
 C(s^{-1}+a|\xi|)\min(1,(m|\xi|)^{-1})
 \le C\big(s^{-1}\min(1,K/m)+a/m\big).
\]
By Parseval, \(\|h\|_2\le C\sqrt{\log(K/a)}\).
Summing over finitely many components gives the same bound for
\(\|Z_0\|_2\) up to logarithms. When \(a=K\), the band is empty.

Each signed error in the trial energy is a quadratic form in the
six normalized data. Use polarization on a fixed finite spanning
family of rank-one tests to bound the matrix errors in \(L^2\).
The resulting one-sided upper bound and N(27) with reference \(I\)
prove (S7). In particular if \(\mu=2,\ m\asymp R s^{1/16},\ K=R\),
then \(\epsilon_m^2\lesssim_{\log}s^{-2-1/8}\).

## 5. Comparison with the fixed-ratio iteration in the proof

I checked (17)–(19).
Write \(G_X^{\rm tr}\) for its trace excess, to distinguish it from
\(g_X\) for one unit vector in §1 of this audit. Reversing all signs
reverses the mixed block of \(M\) and preserves its two diagonal
blocks. Thus summing \(g_X\) for the three coordinate vectors gives
\(G_X^{\rm tr}\) at every normalization. The extra factor three in
the error in (S1) is harmless. The proof takes \(a\asymp m s^{-20}\)
anew at each step. This still gives the smallness required in (S1),
since \(a(1+s^3+\sqrt s)/m=O(s^{-17})\).

For the moving cutoff part of §5, use \(K=L,\ m=L/A,\ s=s_m\) in
a single application of (S1), with \(A\) a fixed large dyadic integer.
From (12),
\(G_m^{\rm tr}\le e_m+C_{\log} b_0/s\), with coefficient exactly one
on \(e_m\). Rescaling the two diagonal blocks at \(L\), with
\(r=s_L/s_m\), gives
\[
 G_L^{\rm tr}=r(3+e_L)+3/r-6=r e_L+3(r-1)^2/r.
\]
The second term is nonnegative. No estimate for its size is needed.
Both \(b_0/s\) and the square of the right side of (15) are at most
\(C_{\log}(s^{-2\mu}+s^{-2})\), by \(2s^{-1}\eta\le s^{-2}+\eta^2\).
The same conclusion follows from (S7). For any \(\theta'\in(\theta,1)\)
the factor \(\theta/r\) is at most \(\theta'\) at all large lengths.
Thus with \(s_L\) as reference, the recurrence gives
\[
 e_L\le(\theta')^n e_{L/A^n}
  +C(1+\log s_L)^C(s_L^{-2\mu}+s_L^{-2})/(1-\theta')
\]
for \(n=\lceil C_1\log s_L\rceil\). Indeed throughout this finite
chain \(\log(L/A^j)=\log L-O(\log s_L)\), so \(s_{L/A^j}/s_L\to1\)
uniformly by N(138). The constants entering \(\theta\) come only
from (S1), independently of the powers in this comparison.
Choose \(C_1>3/|\log\theta'|\). N(138) bounds the starting error.
Finite repetition doubles \(\mu>0\) until the exponent reaches 2.
This proves (18).

For the fixed cutoff part take \(K=R,\ s=s_R\). Subadditivity
gives \(G_m^{\rm tr}\le e_R\). By (9), (15) and (18), the hypotheses
in (S6) hold for the trace after summation, with any
\(0<\gamma<1/8\). Thus §2 gives the first part of (19), and (14)
at \(\mu=2\) gives the second. The positive gain in \(g_L\) applies
to the normalized data. For physical data \((e_i,s e_i)\), squared
energies and squared potential norms both acquire a factor \(s\).

## 6. Two oriented axes

I checked the high-frequency argument in [TWO](../TWO.md) and its use in
[PATH-REVIEW](PATH-REVIEW.md).
I found no obstruction.

* N(74) uses a cube at its own spherical cutoff and a parameter
  ratio in \([1/2,2]\). These conditions apply in (B).
  With \(S=\operatorname{diag}(s,s,1)\), a constant flux correction
  costs \(\|S^{-1/2}\ell S^{-1/2}\|=O_{\log}(s^{-3/4})\).
  The planar component loses \(\sqrt s\) twice and the mixed component
  once. N(42) gives their unnormalized sizes \(s^{1/4},s^{-1/4}\).
  As in (S4), the potential projection only acts on zero-boundary
  potentials. The horizontal row estimate gives the \(1/s\) gain
  in (G) independently of the vertical length.
* For (I), on the original old cells the largest transverse frequency
  in the ellipse is \(\sqrt s/R\le1/a\). Outside it, one Fourier
  component is large enough against its own cell length. This yields
  \(O(R/m)\) in the averaged term, even in the thin direction.
  The fine-cell estimate in (K) uses the square of the oscillation
  \(Ca s/L^2\) times the slab variance \(O(L^2E/s)\).
  The resulting squared cost \(Ca^2sE/L^2\) allows the same absorption
  as (S1). No spherical approximation to the final ellipse is needed.
* The vertical trace term left by the change of normalization is
  \((1-s_r/s)e_r^{(3)}\), controlled by \(O_{\log}(b_1^2)\).
  Starting at log length \(h=\log L\), all \(C_1\log s\) lengths
  remain in \([h/2,h]\) in log scale for large \(h\). Until first
  exit, N(138) gives a log step of size \(O(\log h)\), and the total
  \(O((\log h)^2)\) precludes exit. This justifies uniform backward
  iteration. At the frozen cutoff (J) gives a squared error
  \(O_{\log}(s^{-3/2-1/8})\), while the initial trace is
  \(O_{\log}(s^{-3/2})\). The fixed geometric contraction applies.
* In physical units \(\|U\|\lesssim_{\log} Ls^{-3/4}\).
  The endpoint current is \(O_{\log}(s^{1/4}Ls^{-3/4}/R)
  =O_{\log}(s^{-3/8})\). For the semigroup maximum, the full
  spherical auxiliary stream has variance
  \(O_N(\sqrt s\log T)=O_N(s^2)\). Thus (P4) costs at most
  \(C_Ns^5\), and \(s^5Ls^{-3/4}=o(\sqrt T s^{-1/4})\).
