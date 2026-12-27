# The quenched cloud center on the three-dimensional Manhattan lattice

We prove the approximation in PC-91112. Use T.-M. Nguyen, *Superdiffusive
invariance principles for the 3D Manhattan walk and the Matheron–de Marsily
model*, arXiv:2612.38053v1, denoted N. Equation numbers preceded by N
refer to that version. We use the setting \(d_{\rm fix}=3,\ \nu=1\).
In particular the lattice generator has rate one in each of the three
prescribed directions.

The proof needs an improvement of the cell error in N at the original
rates. In a comparison of two frequency cutoffs we solve an additional
cell problem on much smaller cubes for the flux alone. We then hold the
frequency cutoff fixed while increasing the cell size by a small power
of the effective diffusivity. This last step makes the drift error small
enough for the quenched mean.

## 1. Notation and inputs

All lengths used for cells or frequency cutoffs are dyadic, with rounding
by a factor less than two understood. Write \(D_X=[0,X]^3\cap\mathbb Z^3\).
Write \(k_K\) for the stream coefficients N(35) at cutoff \(K\). They do
not depend on the scalar normalization when all three directions are
oriented. The retained low drift \(v_K\) consists of the parts of the three
orientation fields with transverse frequency \(|\xi|\le1/K\).
Use the additive weights N(12), means and norms as there. In particular
on a cube \(Q\), \(k_{K,Q}\) acts by N(16) and is skew. Weighted assembly
of local fields on shared edges means averaging with weights
\(w_Q(e)/w_U(e)\) within a larger cell \(U\), or \(w_Q(e)\) on the lattice.
The stream operator respects this rule by N(30).

For \(s>0\) use normalized data \(c=(p,q)\), physical data
\((P,H)=(p/\sqrt s,\sqrt s\,q)\). Write \(M^K(Q;s)\) for the symmetric
matrix with quadratic form
\[
 c\cdot M^K(Q;s)c
 =\min \|F\|_Q^2+\|g-k_{K,Q}F\|_Q^2,\qquad
 F=P+\nabla u,\quad g=H+j .                                      \tag{1}
\]
Here \(u\) vanishes on the boundary and \(j\) is orthogonal to every
gradient on the cube. At the minimum \(g-k_{K,Q}F=\nabla\psi\), and
\(Y=(F,\nabla\psi)\). Both \(F\pm\nabla\psi\) are gradients harmonic
for \(I\pm k_K\) in the interior, by N(22)–(23). The means of
\(F+k_{K,Q}\nabla\psi,\nabla\psi\) give the two components of \(M c\)
after scaling respectively by \(1/\sqrt s,\sqrt s\), by N(24).

Write \(s_X=\bar s_{X,*}\) and \(e_X=\delta_X\) in N(38),(40).
In particular, with normalization \(s_X\),
\[
 I\le \mathbb E M^X(D_X;s_X)\le (1+e_X)I,\qquad
 \operatorname{tr}(\mathbb E M^X-I)=e_X .
\]
The flux block of this expectation is the identity, and its off-diagonal
blocks vanish. For every individual matrix \(M\) in (1), or its expectation,
\(S M^{-1} S\le M\), where \(S\) interchanges the two triples, by N(26)
and convexity of inversion. Thus \(M\le(1+b)I\) implies
\(\|M-I\|\le b\) for \(b\ge0\).
N Proposition 4.7 gives
\[
 s_X\sim \tfrac2{\sqrt\pi}\sqrt{\log X},\qquad e_X=O(s_X^{-\rho})
                                                               \tag{2}
\]
for some \(\rho>0\). We decrease \(\rho\) below 1 if necessary.

We often compare lengths within fixed powers of \(s=s_R\) of one large
length \(R\). All their \(s_X\) are then asymptotic to \(s\). Constants
may depend on those powers. Write \(\lesssim_{\log}\) to permit a fixed
power of \(1+\log s\). Statements with overwhelming probability have
complement \(O_N(s^{-N})\) for every \(N\). We will only take polynomially
many simultaneous events. By N(44)–(47) all cell energies and full stream
suprema used below have polynomial bounds in \(s\) in every fixed moment,
uniformly for bounded normalized data. Thus exceptional sets of this kind
cost less than any fixed inverse power in fixed moments. For instance on
any of our cells the full stream maximum is \(\le s^3\) with overwhelming
probability by the subgaussian tail and \(\log |D_X|=O(s^2)\).

We detail several uses of N.

* For one fixed cutoff, subadditivity N(31) gives the exact mean energy
drop from partition cells to the large cell as the average of
\(\|Y_Q-Y_U\|_Q^2\) for the same physical data.
* If \(M^K(B;s)\le C I\), any gradient harmonic on \(B\) for \(I-k_K\)
or \(I+k_K\) satisfies
\[
 s|\langle\nabla h\rangle_B|^2+
 s^{-1}|\langle(I\mp k_{K,B})\nabla h\rangle_B|^2
 \le 2C\|\nabla h\|_B^2 .                                       \tag{3}
\]
This is N(77), or its version for the other sign by flipping the flux
in (1). Indeed the dual admissible pair in N(25) is the gradient and
its signed harmonic flux chosen to cancel the skew term.
* For \(a\)-cubes tiling an \(m\)-cube with \(m/a\ge s^B\), N Proposition
3.3 with constant polynomial implies that the averages of \(M^a(D_a;s_a)\)
and of \(\|u/a\|_{D_a}^2\) differ from their expectations by at most
\(s^{-10}\) with overwhelming probability, for a fixed sufficiently
large \(B\). Here \(u\) refers to the minimizer at cutoff \(a\) on the
individual \(a\)-cells. The potential divided by \(a\) is a deterministic
bounded linear function of \(F-P\), by Poincaré and zero boundary values,
so these are forms N(49) up to fixed factors. Use N(63) with an exponent
larger than 10 and moment order \(\lfloor\log s_a\rfloor\). The assumptions
N(41) follow from (2).
* On a cube \(Q\) of side \(a\), let \(k=k_a\), \(\ell=k_K-k_a\)
with \(K\ge a\), and let \(Y=(F,\nabla\psi)\) minimize for \(k\).
Then for deterministic bounded normalized data
\[
 \left|\mathbb E\langle\nabla\psi,\ell_Q F\rangle_Q\right|
 \le C_N s^{-N}                                                 \tag{4}
\]
for any \(N\). Indeed expand each plaquette coefficient of \(\ell\)
in powers of the displacement divided by \(a\) from a cube corner, as
in N §3.3.1 (repeated in N(106)). The Fourier multiplier on the band is bounded by \(C/|\xi|\)
on each transverse plane. After extracting \(1/\alpha!\), each random
coefficient has standard deviation at most \(C\sqrt{\log(K/a)}\)
and individual orientation coefficients bounded by \(C/a\), by integration
in frequency. Divide by \(C(1+\log s)\) to meet N(50). Their covariance
with every old stream coefficient vanishes by disjoint Fourier support.
The deterministic bilinear forms in \(Y\) have uniformly bounded norm
by N(16),(46). Thus N Proposition 3.1 with \(n=m=1\), N(48) as verified
there, replaces each random coefficient by an independent centered
Gaussian at cost \(s^{O(1)}a^{-1/2}\) before summing \(1/\alpha!\).
Here independence is from the old fields. This proves (4). The same series
and the subgaussian inequality give on all our \(a\)-cells
\[
 \|\ell\|_\infty+a\|\nabla_{\rm lat}\ell\|_\infty
       +a\|v_a-v_K\|_\infty\lesssim_{\log}1                      \tag{5}
\]
with overwhelming probability. For example each of these suprema has
moment of order \(m\) bounded by \(C\sqrt{m(1+\log s)}\) by Minkowski
and the series. One can include \(a v_a\) by the same argument.

## 2. Small cells and a potential estimate

Suppose for now \(e_X\lesssim_{\log}s^{-\mu}\) for all sufficiently
large dyadic \(X\), with \(0<\mu\le 2\), using \(s_X\) in that assertion.
In comparisons write
\[
 \eta=s^{-\mu},\qquad b_0=\eta+s^{-1}.
\]
First we give estimates with a loss \(b_0\). For unit normalized data
at the matching length and cutoff \(a\),
\[
 \mathbb E\|u/a\|_{D_a}^2\lesssim b_0(1+\log s)^{O(1)}.            \tag{6}
\]
For \(p=q\) this is N(185), rescaled by \(1/\sqrt{s_a}\) in the
potential. Averaging over the shift in N(185) is spatial averaging on
one cube since the potential vanishes on its boundary. The case \(p=-q\)
follows by reversing the orientations and the flux. Linearity gives (6).

Let \(\Pi_Q\) denote projection on all gradients. For zero boundary
values of \(u\), N(103)–(104) or summation by parts gives
\[
 \|\Pi_Q \ell_Q\nabla u\|_Q\le C\|v_a-v_K\|_\infty\,\|u\|_Q .      \tag{7}
\]
This holds also on smaller cubes with the same two stream cutoffs.
Use the old minimizer on \(Q\) of side \(a\) for the new cutoff \(K\ge a\),
adding \((I-\Pi_Q)\ell_Q F\) to its flux. Its transformed pair is
\(Y-(0,\Pi_Q\ell_Q F)\). By (4) the expected linear term is negligible.
The mean square of the change is \(\lesssim_{\log} b_0\) by (5)–(7).
Therefore
\[
 \|\mathbb E M^K(D_a;s_a)-I\|\lesssim_{\log} b_0 .                 \tag{8}
\]
For \(a=K\) this is automatic. Subadditivity up to \(D_K\) and the
flux block there imply \(|s_a/s_K-1|\lesssim_{\log} b_0\).
Thus (8) also holds in the normalization of any of the compared lengths.

We record a rough high-probability consequence. For every cell of side
\(X\le K\) in our range,
\[
 \|M^K(D_X;s)-I\|\lesssim_{\log} \sqrt{b_0}                       \tag{9}
\]
with overwhelming probability. Tile by \(a\)-cubes with \(a\asymp Xs^{-B-1}\).
Use the preceding trial and subadditivity. The average of the old energy
is bounded by \(1+O_{\log}(b_0)\) for unit data by concentration.
The average squared change is \(O_{\log}(b_0)\) by (5), (7) and the same
concentration applied to (6). Cauchy–Schwarz gives the upper bound with
error \(O_{\log}(\sqrt{b_0})\), hence both sides by duality. These
arguments are uniform over the data by applying the quadratic estimates
to a fixed basis and polarizing the averages before taking the upper bound.
In particular all smaller cells used below have \(M\le2I\) outside
exceptional events. For \(X>K\) one can partition into \(K\)-cubes
and obtain the same rough bound.

We next improve the potential estimate. For \(X\) comparable within
powers of \(s\) to \(K\), take a partition into \(a\)-cubes with
\(a\le Xs^{-10}\) and \(a\le K\), still within fixed powers.
Use the same cutoff \(K\) and normalization \(s\) throughout.
The mean drop in (1) is \(O_{\log}(b_0)\) by (8) and duality, also when
\(X>K\) by subadditivity. The two potentials defining \(Y_X-Y_a\)
have sum and difference harmonic for the two signs in the small cube.
Apply (3) there and use that the small-cell potential has mean gradient
zero. Thus
\[
 s\mathbb E\operatorname{av}_{Q}|\langle\nabla u_X\rangle_Q|^2
 \lesssim_{\log} b_0.
\]
For any zero-boundary function the row-summing argument N(79)–(80)
gives
\[
 \|u_X/X\|_{D_X}^2
 \le C(a/X)^2\|\nabla u_X\|_{D_X}^2+
 C\operatorname{av}_{Q}|\langle\nabla u_X\rangle_Q|^2 .            \tag{10}
\]
Indeed on rows parallel to the first coordinate the initial face
average is zero, each successive face average changes by \(a\) times
the small-cell mean gradient component, and the fluctuation inside
a cell costs \(C a^2\|\nabla u_X\|_Q^2\). This proves
\[
 \mathbb E\|u_X/X\|_{D_X}^2\lesssim_{\log} b_0/s .                 \tag{11}
\]

## 3. A flux correction on smaller cubes

We use (11) to improve (8) to
\[
 \mathbb E M^K(D_a;s_a)\le\mathbb E M^a(D_a;s_a)+
            O_{\log}(b_0/s)I,\qquad a\le K.                     \tag{12}
\]
All lengths here remain within fixed powers of \(s\) of the reference
length. Keep the notation of (4) on \(Q=D_a\). Partition \(Q\) into
cubes \(E\) of side \(l\asymp a s^{-20}\). On each \(E\), add the minimizer
for the *old* cutoff \(a\) at physical data
\[
 (0,H_E),\qquad H_E=-\ell(x_E)P
\]
where \(x_E\) is a lower corner and \(\ell(x_E)\) denotes the constant
skew matrix of the band coefficients. More precisely, add its potential
\(u'\) to \(u\), and only its zero-normal-flux correction \(j'\) to \(g\),
using weighted assembly. In addition add the solenoidal projections of
\(\ell_Q\nabla u\) on \(Q\) and \(\ell_E\nabla u'\) on each \(E\).
These variations are admissible, since each extra potential vanishes
on the appropriate boundary, and every added current is orthogonal to
all gradients there.

Write \(Y+\Delta\) for the transformed trial at cutoff \(K\).
By N(30) and additivity, on assembly
the change is the sum of the following terms:
\[
 (\nabla u',H_E+j'-k_{a,E}\nabla u'),\quad
 (0,-\ell_E P-H_E),\quad (0,-\Pi_Q\ell_Q\nabla u),\quad
 (0,-\Pi_E\ell_E\nabla u').
\]
The first has cell norm \(O_{\log}(1/s)\) by (9) on \(E\), since
\(|H_E|/\sqrt{s_a}\lesssim_{\log}1/s\). The second is
\(O_{\log}(l/(a\sqrt s))\) by (5) and the constant-coefficient action
of N(16). The last is \(O_{\log}(l/(a s))\) by (7), Poincaré and the
first bound. These three estimates hold with overwhelming probability.
Consequently
\[
 \|\Delta\|_Q^2\lesssim_{\log} s^{-2}+\|u/a\|_Q^2                 \tag{13}
\]
with overwhelming probability. For the linear term use the first
variation at the old minimizer. All admissible variations disappear,
leaving
\[
 \langle Y,\Delta\rangle_Q
 =-\langle\nabla\psi,\ell_Q F\rangle_Q
    -\langle\nabla\psi,\ell_Q\nabla u'\rangle_Q .
\]
The second term uses the last projection bound above, since
\(\nabla\psi\) restricts to a gradient on every \(E\). Its expectation
in absolute value is \(O(s^{-10})\). The first is covered by (4).
Together (11) and (13) prove (12).

Set \(b_1=\eta+s^{-2}\). By duality and subadditivity as after (8),
\[
 |s_X/s_K-1|+\|\mathbb E M^K(D_X;s)-I\|\lesssim_{\log} b_1,\qquad
 \mathbb E\|u_X/X\|_{D_X}^2\lesssim_{\log} b_1/s .                \tag{14}
\]
The assertion for \(X>K\) follows by tiling with \(K\)-cubes, and
the potential estimate follows by repeating (10) with the improved
expected drop. The change of normalization in (14) uses the same
ratio estimate, applying it also between the reference length and
each of the two lengths.

## 4. Fluctuations of the cell matrices

We claim, for \(m,K\) within the same range of powers,
\[
 \Big(\mathbb E\|M^K(D_m;s)-I\|^2\Big)^{1/2}
 \lesssim_{\log}
 b_1+\sqrt{b_1/s}+\frac{\sqrt{b_0}}s+
                    \frac{1}{s}\min(1,K/m).                    \tag{15}
\]
Tile by \(a\)-cubes with \(a\asymp\min(m,K)s^{-B-2}\) and use the
trial in §3 on each such \(Q\) at normalization \(s\). By concentration
and (14), the average of the old energies is at most
\(1+O_{\log}(b_1)\) for unit data with overwhelming probability.
The averaged square in (13) is \(O_{\log}(b_1/s+s^{-2})\) by the same
concentration and (14). The linear term involving \(u'\) is negligible
by Cauchy–Schwarz as above, now for the average. In the remaining
linear term the part involving \(\nabla u\) instead of \(P\) costs
\(O_{\log}(\sqrt{b_1/s})\) by (7) and the same concentration.
We have to estimate only
\[
       \operatorname{av}_Q\langle\nabla\psi_Q,\ell_Q P\rangle_Q .
                                                                    \tag{16}
\]

Use again the \(l\)-cells \(E\) of §3. With \(Y_E\) now denoting the
old-cutoff minimizer in \(E\) for the *same* data as on \(Q\), (3)
and subadditivity give
\[
 \mathbb E\operatorname{av}_{Q,E}
   s|\langle\nabla\psi_Q-\nabla\psi_E\rangle_E|^2
       \lesssim_{\log} b_1 .
\]
Indeed the sum and difference of the two gradient discrepancies in
\(Y_Q-Y_E\) are harmonic, and the expected energy drop is bounded by
(14). Moreover \(\sqrt s\langle\nabla\psi_E\rangle_E\) is the last
triple of \(M^a(E;s)c\), so by (9)
\[
 \mathbb E\operatorname{av}_{Q,E}
   |\sqrt s\langle\nabla\psi_Q\rangle_E-q|^2
       \lesssim_{\log} b_0 .
\]
Replace \(\ell\) on \(E\) by its corner value, incurring
\(O_{\log}(s^{-10})\) in (16) by (5). The last bound and Cauchy–Schwarz
allow replacement of the mean gradient on \(E\) by \(q/\sqrt s\)
at cost \(O_{\log}(\sqrt{b_0}/s)\) in \(L^2\) of the environment.
Restoring the variation of \(\ell\) gives just
\(s^{-1}\langle q,\ell_{D_m}p\rangle_{D_m}\), by N(30).
Each coefficient here averages transverse Fourier modes with
\(1/K<|\xi|\le1/a\). At least one transverse coordinate has magnitude
at least \(|\xi|/\sqrt2\). The normalized exponential sum over that
coordinate, including any endpoint half weights, is bounded by
\(C\min(1,K/m)\) by the geometric sum. By Parseval and (5) the
\(L^2\) norm is \(O_{\log}(s^{-1}\min(1,K/m))\). This proves the
upper matrix bound in (15), uniformly in the data by bilinearity
of the errors and fixed dimension. Duality gives the full bound.

## 5. A contraction at a fixed ratio of lengths

Fix the stream cutoff \(K\) and the normalization \(s\). Use indices
\(X\) for cube lengths and omit \(K,s\) from the notation. Set
\[
 g_X=\operatorname{tr}(\mathbb E M_{D_X}-I),\qquad
 \epsilon_X^2=\mathbb E\|M_{D_X}-I\|^2.
\]
For \(c_i=(e_i,e_i)\) and \(\nabla z=\nabla\psi-F\) the energy
\(\|\nabla z\|^2=c_i\cdot(M-I)c_i\) by (1) and skew symmetry.
Consequently \(g_X\) is the sum of the expectations of these three
energies, since reversing all signs makes the mixed block odd.
In particular \(0\le g_L\le g_m\) for \(L\ge m\). Also
\(\epsilon_L^2\le\epsilon_m^2\). Indeed, \(M_{D_L}\le\operatorname{av}_Q M_Q\)
on the partition into \(m\)-cubes. Duality bounds
\(\|M_{D_L}-I\|\) by \(\|\operatorname{av}_Q M_Q-I\|\), and Jensen
gives the assertion.

We show that for a sufficiently large *fixed* dyadic \(A\) and \(L/m\ge A\)
in the range considered here,
\[
 g_L\le\theta g_m+C\epsilon_m^2+O(s^{-10}),\qquad 0<\theta<1.      \tag{17}
\]
Use the proof of N Proposition 4.1 with one slab, making a second
partition in N(89). Partition the \(m\)-cubes \(Q\) into \(a\)-cubes
\(B\), \(a\asymp m s^{-20}\). Work on the event where (9) gives
\(M_B\le2I\) on all these cubes and the stream maximum on \(D_L\)
is at most \(s^3\). Its complement has negligible cost.

For clarity, for one direction let \(z=z_{D_L}\), \(E=\|\nabla z\|_{D_L}^2\),
\(J^U=(-I+k_{K,U})\nabla z\) on a subcube \(U\), and
\(D=\operatorname{av}_Q s^{-1}|\langle J^Q\rangle_Q|^2\).
N(81)–(83), summed over the directions, give
\[
 \sum_i\mathbb E[1_{\rm good} D]\le C(g_m-g_L+\epsilon_m^2).
\]
Indeed the local solution \(z_Q\) has rescaled mean flux given by the
first triple of \((M_Q-I)c_i\). The harmonic difference \(z-z_Q\)
is controlled by (3) and the exact drop N(31).

Take the smooth rescaled cutoff \(\chi\) of N(85), one on the central
cube of side \(L/2\). Write \(z_e,\chi_e\) for the endpoint averages
and \(V=(z_e-\langle z\rangle_{D_L})\nabla\chi\), \(V_U=\langle V\rangle_U\).
Testing against \(\chi(z-\langle z\rangle_{D_L})\) as in N(85) gives
\[
 \langle\chi_e\nabla z,\nabla z\rangle_{D_L}
 \le |\langle V,J^{D_L}\rangle_{D_L}|+Cs^3 E/L .
\]
The commutator bound uses the oscillation of \(\chi\) on one plaquette.
N(87)–(88), using the improved Poincaré estimate N(78) with the
\(a\)-partition, give on the good event
\[
 s\|V\|^2_{D_L}\le CE,\quad
 \operatorname{av}_{U:\operatorname{side}(U)=b}\|V-V_U\|_U^2
 \le C(b^2/s+a^2) E/L^2 \quad(b=m,a).
\]
By weighted assembly the pairing in the test is exactly
\[
 \operatorname{av}_Q V_Q\cdot\langle J^Q\rangle_Q
 +\operatorname{av}_B (V_B-V_{Q(B)})\cdot\langle J^B\rangle_B
 +\operatorname{av}_B\langle V-V_B,J^B\rangle_B .
\]
Here the parent \(Q(B)\) is taken in the partition. The first term
costs \(C\sqrt{ED}\). The second costs \(C(m+a\sqrt s) E/L\) by Jensen
on \(V-V_Q\) and (3) on \(B\). The last costs \(Ca(1+s^3)E/L\)
using the full flux norm only at the finer scale. Thus for large \(A\)
and then large \(s\), Young's inequality bounds the cutoff energy by
\(E/32+CD\). The complement costs \(O(s^{-10})\) in expectation.
The central cube is tiled by \(m\)-cubes. Comparing with \(z_Q\)
by N(81),(91) yields
\[
 g_m/8\le g_L/16+C(g_m-g_L+\epsilon_m^2)+O(s^{-10}).
\]
As \(g_L\le g_m\), this proves (17).

First set \(K=L,\ m=L/A,\ s=s_m\). Then (12) gives
\(g_m\le e_m+O_{\log}(b_0/s)\), and
\[
 g_L=(s_L/s)e_L+3(s_L/s+s/s_L-2)
\]
by the flux block at the matching normalization. By (14),(15),
\(\epsilon_m^2\lesssim_{\log}s^{-2\mu}+s^{-2}\), and \(s_L/s\to1\).
For any fixed \(\theta'\in(\theta,1)\), eventually
\[
 e_L\le\theta'e_{L/A}+O_{\log}(s^{-2\mu}+s^{-2}).
\]
Iterate backwards \(\lceil C_1\log s\rceil\) times with \(C_1\) fixed
large enough to make the initial contribution \(O(s^{-3})\).
All lengths are still within fixed powers of \(s\), and the one-step
constants are uniform since \(A\) is fixed. This improves \(\mu\)
to \(\min(2\mu,2)\). Starting with (2) and repeating finitely often gives
\[
 e_R\lesssim_{\log}s_R^{-2}.                                    \tag{18}
\]

Now fix \(K=R,\ s=s_R,\ m\asymp R s^{1/16},\ L\asymp R s^{1/8}\).
By (15) and (18), \(\epsilon_m^2\lesssim_{\log}s^{-2-1/8}\), while
\(g_m\le e_R\). Apply (17) at successive ratios \(A\) starting at \(m\)
and ending at the largest such length at most \(L\). Each error is
bounded by \(C\epsilon_m^2+O(s^{-10})\), and the initial term has an
additional factor \(\theta^{\lfloor\log_A(L/m)\rfloor}\).
By monotonicity and (14) this gives for some \(\gamma>0\)
\[
 g_L=O(s^{-2-\gamma}),\qquad
 \mathbb E\|u_L/L\|_{D_L}^2\lesssim_{\log}s^{-3}                  \tag{19}
\]
for unit normalized data in the potential estimate.

## 6. The stationary resolvent

Write \(\phi_j\) for the line signs at zero and \(G\) for the
generator on environments, with the three jumps
\(\omega\mapsto\tau_{\phi_j e_j}\omega\) at rate one each.
We also allow an independent uniform shift of a grid, translated
together with the environment. Each jump preserves the product law
since its sign is constant along the corresponding line.
All norms in this section without cell subscripts are stationary
\(L^2\) norms, including any grid shift. With forward differences
\(\nabla\) and \(H=\nabla^*\nabla/2\), the symmetric part of \(G\)
is \(-H\). Indeed the inverse jumps use the opposite signs.
Set \(\lambda=T^{-1}\) and \(\mathcal R=(\lambda-G)^{-1}\).
Testing the resolvent equation against the solution gives
\[
 \sqrt\lambda\|\mathcal R(b+\nabla^*B)\|
 \le C(\lambda^{-1/2}\|b\|+\|B\|).                               \tag{20}
\]
For any cutoff \(R\), N(36)–(37) give
\[
 Gf=-\tfrac12\nabla^*(I+k_R)\nabla f+v_R\cdot\nabla_{\rm cen} f,
 \qquad -\tfrac12\nabla^*k_R e_i=\phi_i-v_{R,i}.
\]
The centered difference is half the difference between the two
neighbor values. Thus \(v_R\cdot\nabla_{\rm cen}f=-\nabla^*(v_R f_e)\)
where the \(j\)-component uses \(v_{R,j}\) times the average of \(f\)
at the endpoints of the \(j\)-edge. This follows from line constancy.

Choose
\[
 R\asymp\sqrt T(\log T)^{-5},\quad s=s_R,\quad
 L\asymp R s^{1/8},\quad a\asymp R s^{-20}.
\]
Then \(s\sim D_T=\sqrt{2/\pi}\sqrt{\log(e+T)}\) by (2).
Use the uniform grid shift modulo \(L\) and the nested grids of side
\(L\) and \(a\). As in N(172)–(174), the squared stationary norm of
a weighted assembly is at most the expectation of the squared cell
norm on a reference cube. Indeed average first over the translates
and use Jensen on shared edges. The same holds for the endpoint
averages of potentials, with a fixed dimension factor. Every assembled
current made of local \(j\)'s from (1) is divergence free since it pairs
to zero with the gradient of any finitely supported test function.

### The drift above the cutoff

On each \(L\)-cube use the potential \(U\) from (1) with cutoff \(R\)
and physical data \((e_1,s e_1)\). The potentials agree on the boundary,
and \(F=e_1+\nabla U\) agrees on shared edges. Write \(B\) for the
assembly of \(F-\nabla\psi=(I+k_{R,Q})F-g\).
The divergence of the assembly of \(g\) vanishes. Thus as in N(183)
\[
 \phi_1+GU=v_{R,1}+\nabla^*(-B/2-v_R U_e).
\]
By (19), \(\|B\|^2\le s g_L=o(s^{-1})\) and
\(\|U\|\lesssim_{\log}L/s\), since the data are \(\sqrt s\,c_1\)
in the normalization of (1). On an \(L\)-cube the supremum of \(R|v_R|\)
is \(O_{\log}(1)\) with overwhelming probability by (5) on the
\(R\)-subcubes. Hence
\[
 \|v_R U_e\|\lesssim_{\log}L/(Rs)=O_{\log}(s^{-7/8}).
\]
Here one uses the supremum before taking the spatial average. On the
complement apply Hölder to the supremum and the cell norm of \(U/L\),
whose moments grow at most polynomially in \(s\) by Poincaré and (1).
As \(\sqrt\lambda\|U\|=o(s^{-1/2})\), (20) gives
\[
 \|\mathcal R\phi_1-\mathcal R v_{R,1}\|=o(\sqrt{T/s}).           \tag{21}
\]

### The retained drift

Set \(w=(\lambda+sH)^{-1}v_{R,1}\). On the transverse plane its
multiplier on the first-axis signs is
\[
 \frac{\mathbf 1_{\{|\xi|\le1/R\}}}
      {\lambda+s\,h(\xi)},\qquad h(\xi)=2-\cos\xi_2-\cos\xi_3 .
\]
By Parseval and \(h(\xi)\asymp|\xi|^2\),
\[
 \|w\|\le C\sqrt{T/s},\qquad
 \|\nabla w\|^2\le C s^{-2}\log(1+sT/R^2)\lesssim_{\log}s^{-2}.
\]
In a reference cube of side \(R\), the supremum of
\(|\nabla w|+R|\nabla^2 w|\) is \(O_{\log}(1/s)\) with overwhelming
probability. For this use the Taylor series argument of (5) on the
gradient multiplier. Each factor \(R\xi_j\) has modulus at most one,
so after removing factorials each coefficient has second moment at
most \(C s^{-2}\log(1+sT/R^2)\). This also bounds arbitrary fixed
moments of the scaled supremum up to powers of \(\log s\).

On each \(a\)-cube \(Q\) choose \(P_Q=\nabla w(x_Q)\) at its lower
corner, and use cutoff \(R\) with physical data \((P_Q,sP_Q)\)
in (1). Write \(W\) for the assembled potential. Pointwise in the
environment, (9) and (18) give on the good event, for
\(p=\sqrt s P_Q\),
\[
 \|F-\nabla\psi\|_Q^2
 =(p,p)\cdot(M^R(Q;s)-I)(p,p)\lesssim_{\log}s^{-3/2},
 \qquad \|W\|_Q\lesssim_{\log} a/\sqrt s.
\]
The second bound uses Poincaré and the energy in (1).
These estimates use uniformity in the data, so no independence of
\(P_Q\) from the cell is needed. On exceptional events apply Hölder
as for \(U\), using the gradient supremum bound in moments. Thus
\[
 \sqrt\lambda\|W\|+\|v_R W_e\|
 \lesssim_{\log}(\sqrt\lambda+1/R)a/\sqrt s=o(s^{-1/2}).
\]
Before assembly the identity on \(Q\) is
\[
 (I+k_{R,Q})(\nabla w+\nabla W)-s\nabla w
 = j+(F-\nabla\psi)+(I+k_{R,Q}-sI)(\nabla w-P_Q).
\]
The last term has cell norm \(O_{\log}(s^3 a/(Rs))\) on the good
event by the second difference bound, with negligible exceptional
cost. The left side assembles to the global expression with \(k_R\),
since it uses the single gradient \(\nabla(w+W)\). The \(j\)-term
has zero assembled divergence. Hence
\[
 \nabla^*((I+k_R)(\nabla w+\nabla W)-s\nabla w)=\nabla^*B',
 \qquad\|B'\|=o(s^{-1/2}).
\]

It remains to treat \(v_R\cdot\nabla_{\rm cen} w\). Choose a further
cutoff \(D\asymp\sqrt T\,s^{10}\). Subtracting the generator formulas
at \(D\) and \(R\) yields
\[
 v_R\cdot\nabla_{\rm cen} w
 =\nabla^*\big(-\tfrac12(k_D-k_R)\nabla w-v_D w_e\big).
\]
By (35) of N each band coefficient has variance \(O(\log(D/R))\),
and \(\|v_D\|\le C/D\). The fields in these products are linear
forms in independent signs. Their fourth moments are bounded by
three times the squares of their second moments componentwise.
The plaquette formula uses only finitely many neighboring values.
Thus the norm of the current on the right is at most
\[
 C\sqrt{\log(D/R)}\,\|\nabla w\|+C\|w\|/D=o(s^{-1/2}).
\]
Combining these bounds, \((\lambda-G)(w+W)-v_{R,1}\) is
\(\lambda W\) plus the divergence of a current of norm \(o(s^{-1/2})\).
By (20), \(\|\mathcal R v_{R,1}-w\|=o(\sqrt{T/s})\).

Now let \(g_T^d=(T^{-1}+dH)^{-1}\phi_1\) for speed \(d>0\).
Removing the Fourier cutoff from \(w\) costs at most \(CR/s\) in
norm by integration of \(C/(s^2|\xi|^4)\) over \(|\xi|>1/R\).
Replacing \(s\) by \(D_T\) costs \(o(\sqrt{T/s})\) by the uniform
relative multiplier bound \(O(|s/D_T-1|)\).
With \(a_T^2=T/\sqrt{\log(e+T)}\), (21) therefore gives
\[
 \|r_T-g_T^{D_T}\|=o(a_T),\qquad r_T=(T^{-1}-G)^{-1}\phi_1 .     \tag{22}
\]
Both vectors here depend only on the original environment. Indeed
the subspace independent of the grid shift is invariant under the
semigroup, so its resolvent is unchanged by the enlargement.

## 7. Fixed time

We include the self-contained Laplace-inversion step (following the
time-convention reduction noted in the problem proposal, OpenRSI-Foundation/physics-commons#9747) to pass from the resolvent to fixed time. Write \(P_t=\exp(tG)\) and
\(h_t^d=\int_0^t e^{-d rH}\phi_1\,dr\). Then \(h_T^{D_T}\) is
the predictor in the question since the first-axis signs form a
transverse field. The conditional mean is
\(m_t=\int_0^t P_r\phi_1\,dr\), by integration of the drift.
Since
\[
 m_t=(I-P_t)r_t+t^{-1}\int_0^tP_r r_t\,dr,
\]
(22) gives \(\|m_t\|\le3\|r_t\|\le C a_t\), also for small \(t\)
by contraction. The Fourier integral gives
\(\|h_t^d\|+\|g_t^d\|\le C\sqrt{t/d}\).

Define \(Z_T(u)=(m_{Tu}-h_{Tu}^{D_T})/a_T\) for \(u\ge0\).
By \(m_{t+r}-m_t=P_t m_r\) and the analogous heat identity,
\[
 \|Z_T(u)-Z_T(v)\|\le C\sqrt{|u-v|}(1+|\log|u-v||)^{1/4}
 \quad(u\ne v).
\]
This uses \(\log(e+T)\le\log(e+Tx)+|\log x|\) for \(0<x\le1\).
For each \(b>0\) the integral of \(Z_T(u)\) against \(b e^{-bu}du\)
equals \((r_{T/b}-g_{T/b}^{D_T})/a_T\), tending to zero in norm
by (22) and \(D_{T/b}/D_T\to1\). If \(\|Z_T(1)\|\) stayed bounded
below along a subsequence, take unit scalar functionals realizing
these norms. The resulting functions have a locally uniform
subsequential limit by the modulus above and \(Z_T(0)=0\).
It has all Laplace integrals zero by dominated convergence, hence
vanishes identically, contradicting its value at one. Thus
\[
 \boxed{\mathbb E|m_T-h_T^{D_T}|^2=o(T/\sqrt{\log(e+T)}).}
\]
In particular \(\mathbb E m_T^2\sim(\sqrt{2/\pi}\log 2\,/2)
T/\sqrt{\log T}\) by the covariance calculation in the question.
