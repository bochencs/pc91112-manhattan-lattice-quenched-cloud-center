# PC-091112. Independent checks of the environment and time estimates

I checked [PROOF](../PROOF.md) §§6–7,
[PATH](../PATH.md) and [TWO](../TWO.md) against [Nguyen v1](https://arxiv.org/abs/2612.38053v1),
denoted N. The three conclusions follow with the rates and time
parameters stated there. This review uses the cell estimates (9),
(18) and (19) of PROOF. For their input estimates see [INPUT](INPUT.md)
and for the contraction see [SCALE](SCALE.md).

## 1. Current identities and the resolvent estimate

Use the sign on a whole line for both the forward jump and its
inverse. The two maps on shifted environments preserve the product
law, since the sign is unchanged along that line. Their sum contributes
one symmetric discrete second difference. Thus
\(G+G^*=-\nabla^*\nabla\) at total rate three. In particular the
transverse heat symbol is \(2-\cos\xi_2-\cos\xi_3\).

One can test the equation for \(f=(\lambda-G)^{-1}(b+\nabla^*J)\)
directly to obtain
\[
 \lambda\|f\|^2+\tfrac12\|\nabla f\|^2
 \le \|b\|\|f\|+\|J\|\|\nabla f\|.
\]
Spatial gradients and divergence here are stationary operators.
For the translated grid, assignment of each fixed origin to a cell
with the N(12) weights gives the stated cell-to-stationary comparison
by Jensen. For endpoint averages use N(86). A shared edge of two
adjacent cells has both endpoints on their boundaries. The assembled
potential therefore has a single gradient on such edges. Weighted
assembly of the stream acting on this gradient uses N(30).
An assembled zero-normal-flux correction is orthogonal to the
gradient of each finitely supported test in space. It has zero
divergence, even for random local data.

Line constancy gives the exact identity
\(\nabla^*(v_R f_e)=-v_R\cdot\nabla_{\rm cen}f\).
With \(F=e_1+\nabla U\), N(36)–(37) therefore give
\[
 \phi_1+GU=v_{R,1}-\tfrac12\nabla^*((I+k_R)F)
                    -\nabla^*(v_R U_e).
\]
The first divergence is unchanged by subtracting the assembled
\(s e_1+j\) inside it, leaving \(F-\nabla\psi\) there.
The normalized data are \(\sqrt s(e_1,e_1)\), so (19) bounds the
squared current norm by \(s g_L\). This is \(o(1/s)\).
The potential contributes at most a logarithmic factor times \(L/s\)
in norm, hence \(L/(Rs)=O(s^{-7/8})\) in the endpoint current.
Also \(\sqrt\lambda L/s=O(s^{-10+1/8-1})\).
For \(r=(\lambda-G)^{-1}\) the difference in (21) is
\(U+r(-\lambda U+\nabla^*B_0)\), with \(B_0\) the two signed currents.
This proves the stated little-oh estimate.

For the retained Fourier disk integrate
\(r\,dr/(\lambda+cs r^2)^2\), and with an extra \(r^2\)
for the gradient. This gives \(\|w\|^2\lesssim T/s\) and
\(\|\nabla w\|^2\lesssim s^{-2}\log(1+sT/R^2)\).
The Taylor series of the gradient, including one further difference
scaled by \(R\), has the same bounds termwise before factorials.
This controls suprema on the small cubes in every fixed moment.
The local data satisfy \(\|\sqrt{s}P_Q\|^2\lesssim_{\log}s^{-1}\).
Multiplication by the error \(O_{\log}(s^{-1/2})\) in (9)
gives squared defect \(O_{\log}(s^{-3/2})\).
The freezing error costs \(O_{\log}(s^2a/R)\).
These estimates are uniform over the data, so dependence of the
corner gradient on the same signs poses no problem.

The band contribution has a minus sign in the drift and a plus
sign in the resolvent residual. Indeed
\[
 v_R\cdot\nabla_{\rm cen}w
  =-\nabla^*\big(\tfrac12(k_D-k_R)\nabla w+v_D w_e\big).
\]
Pairwise Hölder and the fourth-moment bound for linear forms of
independent signs suffice even if the two factors use the same signs.
The two terms cost \(O_{\log}(1/s)\) and \(O(\sqrt{T/s}/D)\).
Both are \(o(s^{-1/2})\). The omitted high-frequency tail costs
\(O(R/s)\) in norm. Finally \(\log R\sim\tfrac12\log T\) gives
\(s_R/D_T\to1\) with precisely the speed in the question.
Changing this speed in the heat multiplier costs a vanishing relative
factor. The shift-independent subspace is invariant and both final
resolvents lie in it.

## 2. Recovery at a fixed time

The formula \(m_{t+r}-m_t=P_t m_r\) follows by splitting the integrated
drift. Substituting \(\phi_1=(t^{-1}-G)r_t\) into that same integral
gives the displayed bound by \(3\|r_t\|\). The contraction estimate
\(\|r_t\|\le t\) suffices for small times. The resolvent identity for
the Laplace average with density \(b e^{-bu}\) comes from integrating
first over \(u\ge r/T\), yielding the kernel \(e^{-br/T}\).
For each fixed \(b>0\), \(D_{T/b}/D_T\to1\) and \(a_{T/b}/a_T\)
stays bounded. Thus (22) makes every such Laplace average vanish
in norm.

The common modulus and the value at zero give local compactness
after applying any sequence of norm-one linear functionals. The
same bounds provide a polynomial majorant at infinity. For uniqueness
of the continuous limit, integer \(b\ge1\) already suffices. Put
\(x=e^{-u}\). All moments of the resulting integrable function on
\([0,1]\) vanish, so polynomial approximation gives zero almost
everywhere. Continuity in \(u\) finishes the argument. The two-time
kernel has leading constant \(1/(2\pi D_T)\) before integration,
giving \((\log2)/(\pi\sqrt{2/\pi})\) after the variance normalization.

## 3. Uniform path estimates

For (P3) the two Dynkin martingales telescope with opposite endpoint
terms at deterministic times. Stationarity gives the variance
\(-2T\langle f,Gf\rangle=T\|\nabla f\|^2\) in each direction.
Using a countable dense set of times avoids choices of values at
reversed jump times. Conditional expectation given the starting
environment, including its grid shift, contracts the maximal norm
by conditional Jensen.

For (P4) each stream coefficient at \(D_*\asymp T^{N+3}\)
has variance at most \(C_N\log T\). The tail at \(s^3\) gives
\(L^4\) error smaller than \(T^{-N-3}\) eventually. The clipped
plaquette action has norm \(O(s^3)\), and the drift becomes a
divergence by the endpoint identity above. Test with
\(P_{t-r}^*h\). The two gradient-square integrals cost at most
\(\|h\|^2\) and \(\|f\|^2\), respectively, since differentiating
the squared norm gives minus the squared gradient for either
semigroup. The clipped term yields \(s^3/t\), the remainder
\(O_N(T^{-N-3}/\sqrt t)\). Integrating from 1 to \(T\) costs
\(O_N(s^5)\) in the main term. For (P5) it suffices to state the
result for \(C^1\) currents. For (P6) take a strongly measurable
family with integrable \(L^4\) norm. The actual families in (P9)
satisfy these conditions by bounded heat evolution and finite cell
linearity with the stated moment bounds.

The pointwise comparison on a cube costs at most its square-root
volume times a fixed constant, since vertex weights are at least
\(1/8\). The resulting polynomial \(L^4\) losses can be absorbed
by choosing \(N\) after fixing \(U,W_t\), which do not depend on
the auxiliary cutoff \(D_*\). For (P8) the normalized derivative
data have squared size \(O_{\log}(s b_t^{-4})\). The rough
matrix error gives the claimed \(s^{1/4} b_t^{-2}\) norm.
The term \(s^3 a b_t^{-3}\) is smaller since \(a/b_t\le a/R\).
Integrating the first term costs \(O_{\log}(s^{-3/4})\).
Thus (P5) gives \(o(\sqrt{T/s})\), and (P6) costs
\(O_{\log}(s^5 a/\sqrt s)+o(1)\). Equation (P9) has the signs
obtained in §1 above. The endpoint term \(W_t\) is bounded by
the time integral of its derivative norm.

The bound on the speed derivative uses
\(tD'_t/D_t=t/[2(e+t)\log(e+t)]\).
For \(t=Tu\) its contribution after normalization is dominated by
\(C u^{-1/2}(1+|\log u|)^{1/4}\) and tends to zero pointwise.
The same domination applies to the speed comparison for the heat
kernel. The stated covariance follows by integrating
\(1/(2\pi D_T(r+r'))\). For a direct check of the central limit
step, the largest coefficient before division by \(a_T\) is at
most \(C\log(1+D_TT)/D_T\) by the transverse heat bound.
This is \(o(a_T)\). The normalized fourth moment of an increment
is bounded by \(C|u-v|^2\) by the sign moment formula. This proves
tightness and the independent three-coordinate limit in (P2).

## 4. Two oriented families

N §4.1.4 allows \(\nu=1\). In TWO (B) the use of N(74) is on
\(D_X\) with cutoff \(X\). The old matrix is bounded in normalized
expectation by \(1+e_X\), the new-to-old ratio is in \([1/2,2]\),
and \(|\log(s/s_X)|\asymp|s/s_X-1|\). The last sentence of N(74)
allows the new normalization on both sides. The change of data gives
the stated \(C_X\) by multiplication of diagonal matrices. N
Proposition 2.3 gives the exact flux block. The argument never
requires (74) for a cube shorter than its cutoff or for the final
ellipse.

The vertical affine function is harmonic for either sign of the
stream. Testing against the zero-boundary potential therefore gives
the stated identity for \(\|\nabla u\|^2\). In the planar directions
the maximum principle in the proof of N(187) uses the actual walk.
Dividing the potential comparison there by \(\sqrt s\) gives (C).
In (D) the square roots of the variances in N(42) give \(s^{1/4}\)
and \(s^{-1/4}\), respectively, before summing the bands. Multiplying
by \(S^{-1/2}\) on both sides gives \(s^{-3/4}\) in all relevant
entries. The ratio estimates use \(s=s_a\) first, then (B) at the
reference value. The exact flux block at \(D_K\) is \(s_a/s_K\)
in each oriented direction. This avoids circular dependence of the
ratio estimate on the stream error. In the potential estimate the
initial face can always be chosen along the first axis, with full
weight \(s\).

The elliptical indicator in (I) is common to the two stream terms
from each orientation. Hence N(36) survives. The old spherical
cutoff disk contains the whole retained ellipse for the stated \(a\).
The additional modes have disjoint support from the old modes.
The variance on each band can only decrease. The factor
\(\min(1,R/m)\) follows from averaging on a side of length \(m\)
or one of length \(m/\beta\), using \(\beta\asymp\sqrt s\).
The concentration in N Proposition 3.3 is used only for old cubes,
with the prescribed rectangular aspect ratio.

On a fine cube the oscillation of \(S^{1/2}\nabla\chi\) costs
\(Ca s/L^2\). Its square times the slab variance
\(O(L^2 E/s)\) gives \(O(a^2s E/L^2)\).
The projection to the slab center keeps a fraction \(1/8\)
of the volume. For the trace in §4 the exact rescaling terms are
\[
 (s_r/s)e_r+2(s_r/s+s/s_r-2)+(1-s_r/s)e_r^{(3)} .
\]
The last term is \(O_{\log}(b_1^2)\). The extra error in (B)
is \(O_{\log}(s^{-1/4}b_1)\), so the exponent improvement is as
claimed. The product of \(O(\log s)\) length ratios changes the
logarithmic length by \(O((\log s)^2)\), negligible versus \(\log L\).
Only individual steps require comparisons within fixed powers.
The final iteration with the ellipse reduces the remaining defect
by a positive power through the \(R/m\) factor.

For the resolvent the change of variables
\(z=(\sqrt s\,\xi_2,\xi_3)\) costs \(1/\sqrt s\) in area and
cuts at \(|z|=\sqrt s/R\). The removed squared norm is
\(O(R^2s^{-3/2})\). The two types of stream terms multiply gradients
of size \(O_{\log}(s^{-3/4})\) in the plane and
\(O_{\log}(s^{-1/4})\) vertically. Their current norms are at most
\(O_{\log}(s^{-1/2})\). Also \(L s^{-1/2}/R=O(s^{-3/8})\),
so the high-frequency endpoint current is \(o(s^{-1/4})\).
The heat variance constant is \(\log2/\pi\), with the extra
\(1/\sqrt{D_T}\) outside the normalized expression. This confirms
both assertions of (A) under the separately specified rates.
