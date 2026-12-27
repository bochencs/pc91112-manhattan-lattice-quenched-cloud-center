# PC-091112. Independent verification of the two low-frequency inputs

I checked §§1–2 of [PROOF](../PROOF.md),
against [Nguyen v1](https://arxiv.org/abs/2612.38053v1), denoted N.
Both uses of N Propositions 3.1 and 3.3 are valid at the rates of the
problem. Below I give also a direct sign-flip proof of the needed
linear comparison. It gains a factor \(a^{-1/2}\) in that error.

## 1. Ranges and concentration

Use \(d_{\rm fix}=3,\nu=1\). Each sign in N is attached to one
whole axial line. Scalar normalization cancels from the multiplier
in N(35). If \(s=s_R\) and \(a/R\) stays between fixed powers
\(s^{-A},s^A\), then N(138) implies
\[
 \log a=\log R+O_A(\log s),\qquad
 s_a\sim s,\qquad (\log a)/s_a^2\longrightarrow \pi/4 .
\]
Thus N(41) holds uniformly, for example with \(c_0=1,C_0=2\)
once \(R\) is large. N §3 allows \(\nu=1\). The restriction
\(\nu\ge3\) later in N §4.3.3 does not apply to N §3.3.1,
which already proves the translated Fourier expansion used below.

In N Proposition 3.3 use \(R_{\rm N}=a,\ell_{\rm N}=m,\beta=1\).
The large cube must be tiled exactly, both the side and cutoff of
each constituent cube must be \(a\), and all input data must be
deterministic. These conditions hold for the dyadic tilings in
PROOF. For \(M^a\) use the polarized direct sum in N(49). For the
potential the first component projected onto zero-boundary gradients
is \(\nabla u\), since constants are orthogonal to those gradients.
The inverse gradient followed by division by \(a\) has bounded norm
by N(58). Squaring gives a form of type (49) after a fixed rescaling.
Use polarization in the six data coordinates to get an event uniform
over bounded data. The constant observable is allowed by adjoining
one scalar component.

Set every polynomial \(P_Q=1\). Only the first branch of Proposition
3.3 is needed. Take \(N_{\rm N}=12,K_{\rm N}=2\), increase its
exponent \(B_{\rm N}\) by one to allow changing \(s_a\) to \(s\),
and take \(k=\lfloor\log s_a\rfloor\). The probability of error
above \(s^{-10}\), including fixed factors, is at most
\((Cs^{10}s_a^{-12})^k\). This remains smaller than any fixed
inverse power after a polynomial union bound. Cubes on a common axis
may use the same orientation. Independence of cubes is not needed.
With constant polynomials the proof of N(63) gives the intermediate
bound \((Cks_a)^C(a/m)^{1/3}\) by taking the truncation radius
\((am^2)^{1/3}\) in N(62) and coloring the shared-line graph.

## 2. Linear mixing and suprema

On a cube \(Q\) of side \(a\) consider \(K\ge a\) with \(K/a\)
bounded by a fixed power of \(s\). For \(\ell=k_K-k_a\), each
plaquette coefficient is a sum of two translated real linear forms
on transverse tori with multiplier \(z\) bounded by \(C/|\theta|\)
on \(K^{-1}<|\theta|\le a^{-1}\) and zero elsewhere. Let \(x_Q\)
be a corner. Expand the shift at \(x\) using
\[
 e^{i\theta\cdot x} z(\theta)
 =\sum_{\alpha\in\mathbb N_0^3}
 \frac{((x-x_Q)/a)^\alpha}{\alpha!}
 e^{i\theta\cdot x_Q}(ia\theta)^\alpha z(\theta).
\]
For each coefficient \(Z_\alpha\) thus defined before division by
\(\alpha!\), the squared coefficient sum is at most \(C\log(K/a)\)
by Parseval. Its largest individual orientation coefficient is at
most \(C/a\) by the integral of \(C/|\theta|\) on the disk. All
coefficients are real by conjugate symmetry on the torus. The
covariance with every old plaquette coefficient is zero by disjoint
Fourier supports for the same orientation family and independence
across families. Dividing by \(C(1+\log s)\) gives all of N(50).
The old plaquettes have coefficient squares summing to
\(O(1+\log a)=O(s^2)\). Apply N(46) and skew symmetry to their
individual coefficient operators and sum to get N(48).

The monomial in position, including restriction to the given
plaquette direction, defines a deterministic stream operator \(T\)
of bounded norm by N(46). The form
\(\langle\nabla\psi,T F\rangle_Q\) uses the symmetric block matrix
with off-diagonals \(T^*/2,T/2\) on \(Y=(F,\nabla\psi)\).
Apply N(51) with \(n=m_{\rm N}=1\). The independent Gaussian term
is zero, and the remaining bound is \(Cs^C a^{-1/2}\) per
coefficient. The sum of \(1/\alpha!\) is \(e^3\).
The interchange with expectation also follows by Cauchy–Schwarz
from N(47) and the \(L^2\) bounds above. This gives PROOF (4)
for every fixed inverse power of \(s\). The comparison is in
expectation. It does not give independence of the two bands.

For the scaled lattice difference \(a\nabla_{\rm lat}\ell\) the
extra multiplier is bounded by \(a|\theta|\). For either scaled
drift in PROOF (5), the multiplier is bounded by \(a\) on the disk.
Their coefficient square sums are bounded by an absolute constant.
The Taylor expansion and the linear sign moment inequality give
\(L^k\) norm at most \(C\sqrt{k(1+\log s)}\) for the supremum of
each of the indicated quantities on a cube. The supremum here is
taken before summing the coefficient norms, with each spatial
monomial bounded by one. Taking \(k=\lfloor\log s\rfloor\) and a
threshold \(C(1+\log s)^2\) proves the stated simultaneous bound.

## 3. Independent comparison by a single sign flip

The special linear case admits a direct bound. Use N(48), set
\(\nu=1\), and work in the finite-dimensional weighted space of
transformed fields on one cube. Let \(Y\) be the minimum-norm
element of the transformed affine space \(Y+V\), with orthogonal
projection \(\Pi\) onto \(V\). Let \(B=B^*\), \(\|B\|\le1\) be
deterministic and write \(O=\langle Y,BY\rangle\).
For \(Z=\sum_b z_b\xi_b\) with \(z\in\ell^2\) and zero covariance
with every old plaquette, one has
\[
    |\mathbb E[ZO]|
       \le C s^C \|z\|_\infty\,\mathbb E\|Y\|^2 .                 \tag{I}
\]
This gives \(Cs^C/a\) for (4).

Write \(L_b\) for the shear in N §3.2. Then
\(\sum_b z_b L_b=0\) by the covariance assumption and the finite
number of plaquettes. Put \(d_b(x)=\|L_bx\|+\|L_b^*x\|\).
N(48) gives \(\sum_b d_b(x)^2\le Cs^C\|x\|^2\) pointwise
for every \(x\), even one depending on the original sample.

For \(|t|\le2\), changing \(\xi_b\) by \(t\) maps the transformed
space by \(I+tL_b\), since \(L_bL_j=0\) for all \(b,j\).
The new minimizer has form \(Y_t=(I+tL_b)(Y+v)\), where \(v\in V\)
solves
\[
 v=-\Pi D_t(Y+v),\qquad
 D_t=t(L_b+L_b^*)+t^2 L_b^*L_b.
\]
The inverse of \(I+tL_b\) is \(I-tL_b\), of norm at most \(Cs^C\)
by (48). Hence the compression of \(I+D_t\) to \(V\) has inverse
bounded by \(Cs^C\). It follows that
\(\|v\|+\|Y_t-Y\|\le Cs^C d_b(Y)\).
Put \(W_b=L_bY-\Pi(L_b+L_b^*)Y\). Exactly,
\[
 Y_t-Y-tW_b=tL_bv-t^2\Pi L_b^*L_bY-\Pi D_t v.
\]
Pair the first term with \(BY\), moving \(L_b\) to the left.
In the other terms use \(D_t=D_t^*\) and
\(\|D_t x\|\le Cs^C d_b(x)\). Expanding the quadratic form yields
\[
 |O_t-O-2t\langle BY,W_b\rangle|
 \le Cs^C d_b(Y)\{d_b(Y)+d_b(BY)+d_b(\Pi BY)\}.
\]
These bounds use the original \(Y,V,\Pi\) for every \(b\).
The right sides sum to at most \(Cs^C\|Y\|^2\).

Take \(t=-2\xi_b\). Symmetry of the product sign law gives
\(\mathbb E[\xi_b O]=\mathbb E[\xi_b(O-O_t)]/2\).
After weighting by \(z_b\), all linear terms sum to zero because
\(\sum_b z_bW_b=0\). The summed remainders give (I).
For infinitely many signs, take finite partial sums first. The
left side converges by \(Z,O\in L^2\), and the linear terms
converge in \(L^1\) by (48) and Cauchy–Schwarz.

## 4. Interfaces in the next potential estimate

N(31) gives equality for the drop with a fixed cutoff and physical
data. The boundary weights in N(30) are necessary here.
For either sign, the pair \((\nabla h, \pm (I\pm k_K)\nabla h)\)
is dual admissible for the corresponding harmonic gradient. Its
transformed norm squared is \(2\|\nabla h\|^2\), proving (3)
with the matching sign. N(185) for \(p=q\) scales by \(1/s_a\)
in squared potential norm. The orientation reflection
\(\omega\mapsto-\omega\) changes \(q\) to \(-q\) and preserves
the law, so the two families span all data. For (7), test against
an arbitrary gradient. Skew symmetry, zero boundary and N(36)
give N(103) directly. Each interior centered difference is a sum
of two weight-one edge gradients, proving (7) by Cauchy–Schwarz.
This argument needs no large-\(\nu\) estimate.

Together these verify the probabilistic inputs to (8)–(11).
The later contraction, iteration and passage to physical time
require separate arguments.
