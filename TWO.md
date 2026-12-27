# The cloud center when two families of lines are oriented

This is a separate extension of [PROOF](PROOF.md). We use its notation
and refer to equations there by P, and to Nguyen arXiv:2612.38053v1
by N. Now \(d_{\rm fix}=2,\nu=1\). The first two directions have
independent orientations as in PC-91112, and the third has rate
\(1/2\) to either neighbor.

Write \(p_t^{(1)}\) for the one-dimensional symmetric heat kernel
of variance \(t\). Set
\[
 D_T=\big((3/(2\pi))\log(e+T)\big)^{2/3},\qquad
 h_T=\sum_{y,z\in\mathbb Z}\xi_{y,z}
       \int_0^T p_{D_T t}^{(1)}(y)p_t^{(1)}(z)\,dt ,
\]
where \(\xi_{y,z}\) is the first-direction sign at \((0,y,z)\).
Then
\[
 \mathbb E|m_T-h_T|^2=o(T/\sqrt{D_T}),\qquad
 \mathbb E m_T^2\sim\frac{\log 2}{\pi}\frac T{\sqrt{D_T}}.        \tag{A}
\]
We give the modifications in detail. The free direction requires
a modified frequency region in the last iteration.

## 1. Working with the same stream multiplier

Write \(S=\operatorname{diag}(s,s,1)\). Use the Fourier multipliers
N(35) with this matrix, and data \((S^{-1/2}p,S^{1/2}q)\) in P(1).
Write \(k_X^{[s]}\) for this stream with the ordinary spherical
frequency cutoff \(1/X\). As in P, let \(s_X,e_X\) be the matching
diffusivity and trace defect at both cutoff and cube length \(X\)
with parameter \(s_X\). Here
\[
 s_X\sim((3/\pi)\log X)^{2/3},\qquad e_X=O(s_X^{-\rho})
\]
for some \(\rho>0\) by N(138). All lengths in a comparison are
within fixed powers of \(s\) of the reference length. We use
\(s=s_Z\) for one of these lengths. Then \(s_X\sim s\) uniformly.
Write \(M^K(Q;s)\) for the matrix at stream \(k_K^{[s]}\) in
normalization \(S\). N(77) gives P(3) with \(S^{1/2},S^{-1/2}\)
acting on the means in place of scalar factors. All duality and
assembly statements in P apply to this normalization as well.
For all spherical cutoffs, relative changes of the stream parameter
only have a small effect on expected energies in the matching cube.
Indeed by N(74), if \(d=|s/s_X-1|\),
\[
 \mathbb E M^X(D_X;s)
 = C_X \mathbb E M^X(D_X;s_X) C_X + O(ds^{-1/4}),                \tag{B}
\]
where \(C_X\) multiplies planar \(p\) by \(\sqrt{s_X/s}\) and planar
\(q\) by \(\sqrt{s/s_X}\), fixing both vertical components.
The boundedness hypothesis of N(74) holds at \(s_X\) by N(38),(40).
The lower flux block in (B) is **exact** by N Proposition 2.3.

Assume \(e_X\lesssim_{\log}s_X^{-\mu}\) globally, \(0<\mu\le3/2\).
Put
\[
 \eta=s^{-\mu},\qquad b_0=\eta+s^{-1/2},\qquad b_1=\eta+s^{-3/2}.
\]
At matching normalization the bound P(6) holds with
\(O_{\log}(\eta+s^{-1})\) for the two oriented axes by N(185).
For the vertical data \(p=q=e_3\), \(x_3\) is harmonic for
\(I+k_X^{[s]}\) by N(36). Testing against the zero-boundary
potential \(u\) gives
\(\|\nabla u\|^2=\langle\nabla u,F-\nabla\psi\rangle\).
Thus its expected squared norm is at most \(e_X\) at \(s_X\).
Reflection and linearity give P(6) on all data. The same proof gives
\[
 \mathbb E\|u/X\|^2\lesssim_{\log}\eta+s^{-1}+d                  \tag{C}
\]
on the matching cube with arbitrary parameter \(s=s_Z\).
For the planar axes one may use N(187) directly. In fact, if the
full walk has harmonic extension \(h\) of \(x_i\), the comparison
of \(x_i/\sqrt s+u\) with \(h/\sqrt s\) there bounds the squared
norm on the left before expectation by
\(C\|F-\nabla\psi\|^2+C(1+X^2\|v_X\|_\infty^2)/s\).
By (B) the first term has expectation \(O_{\log}(\eta+d)\) and
the second is \(O(1/s)\) in expectation by the disk Fourier bound.

For \(a\le K\), write \(\ell=k_K^{[s]}-k_a^{[s]}\). On a cube \(Q\)
of side \(a\), the version of P(5) is
\[
 |\ell_{12}|\lesssim_{\log}s^{1/4},\quad
 |\ell_{i3}|\lesssim_{\log}s^{-1/4}\quad(i=1,2),\quad
 a|v_a-v_K|\lesssim_{\log}1,                                    \tag{D}
\]
uniformly with overwhelming probability, also for the stream
coefficients after one lattice difference times \(a\). This follows
from N(42) on each of \(O(\log s)\) bands and the Taylor expansion
used for P(5). In particular
\[
 \|\ell S^{-1/2}\|\lesssim_{\log}s^{-1/4},\qquad
 \|S^{-1/2}\ell S^{-1/2}\|\lesssim_{\log}s^{-3/4}.                \tag{E}
\]
The first bound is for the constant-data action, also valid at
the cell boundary by N(16). For the second one may equivalently
use the coefficient matrix at a point. P(4) holds here as well.
Indeed the Fourier multipliers of the Taylor coefficients are
bounded by \(Cs/|\xi|\) on the same annulus, so division by a fixed
power of \(s\) suffices for N(50). P(7) is unchanged by N(36).
The concentration inputs of P §1 apply for the deterministic
parameter \(s\) by N(41),(63), both for cubes and for rectangular
cells of sides \(m,m,m/\beta\) with \(\beta\) dyadic and
\(\sqrt s\le\beta<2\sqrt s\), tiled by much smaller cubes.

## 2. Matching lengths and the improved estimate

First fix \(s=s_a\). The P §2 trial with only the projected current
has expected linear term negligible by P(4), and squared error
\(O_{\log}(b_0)\) by (C)–(E) and P(7). Thus
\[
 \mathbb E M^K(D_a;s_a)\le(1+O_{\log}(b_0))I.
\]
By subadditivity up to \(D_K\) and duality there, the exact flux
block implies \(|s_K/s_a-1|\lesssim_{\log}b_0\). This holds for
every pair of lengths. Hence (B),(C) and the same trial give the
same rough bound on the expected matrix at the reference \(s\).
The proof of P(9) using (D),(E) and concentration now gives
\(\|M^K(D_X;s)-I\|\lesssim_{\log}\sqrt{b_0}\) with overwhelming
probability. In that argument choose the tiling side
\(a\asymp\min(K,X)s^{-B-2}\) as in P §4.

In P(10) only the mean gradient along the first coordinate is
needed since the potential vanishes on the initial face of each
row. Its weight in N(77) is \(s\). Therefore P(11) still gives
\(\mathbb E\|u_X/X\|^2\lesssim_{\log}b_0/s\) for all such cubes.
Apply P §3 on \(D_a\) at parameter \(s\), with smaller side
\(l\asymp a s^{-20}\). The local correcting flux now has normalized
size \(|S^{-1/2}\ell(x_E)S^{-1/2}p|\lesssim_{\log}s^{-3/4}\).
The spatial variation of \(\ell P\) costs
\(O_{\log}((l/a)s^{-1/4})\) by (D). The projection of
\(\ell\nabla u'\) costs \(O_{\log}((l/a)s^{-3/4})\) by P(7).
Thus P(13) becomes
\[
 \|\Delta\|^2\lesssim_{\log}s^{-3/2}+\|u/a\|^2 ,
\]
with the same cancellation of linear terms. Consequently
\[
 \mathbb E M^K(D_a;s)\le\mathbb E M^a(D_a;s)
        +O_{\log}(s^{-3/2}+b_0/s) I .                           \tag{F}
\]
Applying (F) first with \(s=s_a\) gives the improved ratio estimate
\(|s_K/s_a-1|\lesssim_{\log}b_1\) by the same flux-block argument.
Returning to arbitrary reference \(s\) by (B) on the matching
cube and using (F), we get
\[
 \|\mathbb E M^K(D_X;s)-I\|\lesssim_{\log}b_1,\qquad
 \mathbb E\|u_X/X\|^2\lesssim_{\log}b_1/s                       \tag{G}
\]
by the same proof as P(14). In particular (B) costs
\(O_{\log}(s^{-1/4} b_1)\) beyond the exact change of normalization.

## 3. Rectangular cells and the last frequency cutoff

Write \(U_X=[0,X]^2\times[0,X/\beta]\) on the lattice. For spherical
cutoffs, the counterpart of P(15) on \(U_m\) is
\[
 \epsilon_m:=\big(\mathbb E\|M^K(U_m;s)-I\|^2\big)^{1/2}
 \lesssim_{\log} b_1+\sqrt{b_1/s}
       +s^{-3/4}\sqrt{b_0}+s^{-3/4}.                              \tag{H}
\]
For the final iteration we will also use \(K=R,\ s=s_R\) with an
elliptical low-frequency region on the plane \(\xi_i=0\) for each
oriented direction \(i\). With \(j\) the other planar axis, retain
in the low drift the frequencies
\[
              \xi_j^2+\xi_3^2/s\le R^{-2}.                        \tag{I}
\]
Use its complement as the indicator in N(35). N(36),(37) still hold
since the cutoff is the same for both stream multipliers associated
with one orientation. Under (I), (H) improves to
\[
 \epsilon_m\lesssim_{\log} b_1+\sqrt{b_1/s}
       +s^{-3/4}\sqrt{b_0}+s^{-3/4}\min(1,R/m).                     \tag{J}
\]

Here are the details. For (I) use the old spherical stream at
\(a\asymp\min(R,m)s^{-B-4}\). The added band is contained in the
ordinary annulus \(1/R<|\xi|\le1/a\), since the ellipse contains the
inner disk and is contained in the outer one. The estimates (D),(E),
P(4) and P(7) thus apply to this band. In the last of (D), the drift
difference is a linear form on a subset of the disk of radius \(1/a\).
The bounds of §2 used for the *old* stream in the trial and its smaller
subcubes are unchanged. In particular (F) still holds for the new
stream on such \(a\)-cubes, and by tiling the expected matrix on
larger cubes or rectangles differs from \(I\) by \(O_{\log}(b_1)\).
The same tiling and concentration as for P(9) also give the rough
high-probability bound on any cell of interest, taking the old
side sufficiently small compared with its shortest side and \(R/\sqrt s\).
The potential estimate in (G) follows on \(U_L\) as well. Use the
row argument in the first coordinate, now with rows in \(U_L\)
and smaller cubes of side \(\ll Ls^{-10}\) in the same range.

In both (H),(J), the averaged square of the trial error is
\(O_{\log}(s^{-3/2}+b_1/s)\) with overwhelming probability
by concentration applied to (G) on the old \(a\)-cubes.
The linear error involving \(\ell\nabla u\) costs
\(O_{\log}(\sqrt{b_1/s})\). For P(16), N(77) on each smaller
\(l\)-cube \(E\) and P(9) for the old cutoff imply
\[
 \mathbb E\operatorname{av}_{Q,E}
   |S^{1/2}\langle\nabla\psi_Q\rangle_E-q|^2\lesssim_{\log} b_0
\]
as in P §4. Contracting this error against
\(S^{-1/2}\ell(x_E) S^{-1/2}p\) gives the term
\(O_{\log}(s^{-3/4}\sqrt{b_0})\) in \(L^2\), by (E). Reinstating
the spatial variation costs \(O_{\log}(s^{-10})\).
The remaining term is the coefficient average of
\(S^{-1/2}\ell S^{-1/2}\) on the large rectangle.
Its norm in \(L^2\) is at most \(O_{\log}(s^{-3/4})\) by (E).
In the elliptical case every frequency of the band has
\(|\xi_j|\ge1/(\sqrt2 R)\) or \(|\xi_3|\ge\sqrt{s}/(\sqrt2 R)\).
The corresponding geometric average on lengths \(m\) or \(m/\beta\)
is at most \(C\min(1,R/m)\). This gives (J) by Parseval and P §4.

## 4. Contraction

Let \(g_V=\operatorname{tr}(\mathbb E M^K(V;s)-I)\). For
\(L/m\ge A\), with \(A\) a sufficiently large fixed dyadic integer,
the contraction now reads
\[
 g_V\le\theta g_{U_m}+C\epsilon_m^2+O(s^{-10}),
 \qquad V=D_L\ \text{or}\ U_L, \qquad 0<\theta<1 .               \tag{K}
\]
To see this, use the partition into \(U_m\)-cells \(Q\), and then
cubes \(B\) of side \(a\asymp m s^{-20}\).
For \(V=D_L\) use the \(\beta\) slabs in the proof of N(85).
For \(V=U_L\) use just one slab. All estimates through N(85)
are exactly the same, with the test defined on each slab using its
own mean. N(87),(88) give
\[
 \|S^{1/2}V_{\rm test}\|^2\le CE,\quad
 \operatorname{av}_Q\|S^{1/2}(V_{\rm test}-\langle V_{\rm test}\rangle_Q)\|_Q^2
       \le C(m^2+a^2s) E/L^2
\]
with \(E=\|\nabla z\|^2\). For the fine cubes the analogous second
quantity is bounded by \(Ca^2sE/L^2\). Indeed
\(\|S^{1/2}\nabla\chi\|_\infty\le C\sqrt s/L\), and the oscillation
of this vector on \(B\) is at most \(Ca s/L^2\). Apply ordinary
Poincaré on \(B\) to the term with \(z_e-\langle z\rangle_B\),
and N(78) on the slab to the remaining factor
\(\langle z\rangle_B-\langle z\rangle_{\rm slab}\) in mean square.
Thus the two partitions of the pairing in P §5 give the respective
costs
\[
 C\sqrt{E D},\qquad C(m+a\sqrt s)E/L,\qquad Ca\sqrt s(1+s^3)E/L,
\]
where \(D=\operatorname{av}_Q|S^{-1/2}\langle J^Q\rangle_Q|^2\).
Use \(\|S^{-1/2}\|\le1\) for the last term. The commutator in
N(85) costs \(Cs^3\beta E/L\). These bounds give (K) by exactly
the absorption in P(17). The central subrectangles have total volume
fraction \(1/8\) in either case.

Take the ordinary spherical cutoff \(K=L,\ s=s_L,\ m=L/A\)
and \(r=m/\beta\). Tile \(U_m\) with cubes of side \(r\).
By (F) and (B),
\[
 g_{U_m}\le (s_r/s)e_r+2(s_r/s+s/s_r-2)
                  +O_{\log}(b_1^2+s^{-1/4}b_1+s^{-3/2}+b_0/s).
\]
The vertical diagonal contributes its original nonnegative
defect \(e_r^{(3)}\) to the changed trace, unscaled. The extra
term \((1-s_r/s)e_r^{(3)}\) is included in \(O_{\log}(b_1^2)\).
By (G),(H),(K), for fixed \(\theta'\in(\theta,1)\) we get
\[
 e_L\le\theta'e_{r}
       +O_{\log}(s^{-2\mu}+s^{-\mu-1/4}+s^{-3/2}).
\]
Iterate backwards for \(C_1\log s\) steps as in P §5. Here the
ratio \(A\beta\) is not fixed. The total logarithmic length change
is \(O((\log s)^2)=o(\log L)\), since at each step the current
diffusivity is asymptotic to the initial one by N(138) as long
as the logarithmic change has this size. Each single step uses
only ratios bounded by fixed powers, so all its constants are uniform.
This proves the improvement
\(\mu\mapsto\min(2\mu,\mu+1/4,3/2)\), hence
\[
                  e_R\lesssim_{\log}s_R^{-3/2}.                  \tag{L}
\]

Finally take the elliptical cutoff (I) with \(s=s_R\),
\(m\asymp R s^{1/16}\) and \(L\asymp R s^{1/8}\).
By §3 and (L), \(g_{U_m}\lesssim_{\log}s^{-3/2}\) and
\(\epsilon_m^2\lesssim_{\log}s^{-3/2-1/8}\).
Iterate (K) on the rectangles \(U_{A^n m}\) up to \(U_L\).
Monotonicity of the mean defect and of the second moment of the
operator norm error holds by the argument preceding P(17).
For some \(\gamma>0\) we obtain
\[
 g_{U_L}=O(s^{-3/2-\gamma}),\qquad
 \mathbb E\|u/L\|_{U_L}^2\lesssim_{\log}s^{-5/2}                 \tag{M}
\]
for unit normalized data in the second estimate, by §3.

## 5. The stationary equation and time

Take \(R\asymp\sqrt T(\log T)^{-5}\) dyadic, \(s=s_R\sim D_T\),
\(L\) as in (M), \(a\asymp R s^{-20}\), and \(\lambda=T^{-1}\).
Use a uniform translate of the rectangular grid of \(U_L\) and
its nested partition into \(a\)-cubes. Write \(v_R,k_R\) for
the elliptical decomposition (I). The symmetric part of \(G\)
remains \(-H\) since the free direction is unchanged by reversal.
Thus P(20) still holds. We now require a divergence current of
norm \(o(s^{-1/4})\).

On the rectangles use physical data \((e_1,s e_1)\). The current
\(B\) and potential \(U\) of P §6 satisfy
\[
 \|B\|^2\le s g_{U_L}=o(s^{-1/2}),\qquad
 \|U\|\lesssim_{\log} Ls^{-3/4}.
\]
The ellipse has area \(O(\sqrt s/R^2)\).
On each \(U_L\) the supremum of \(|v_R|\) is
\(O_{\log}(s^{1/4}/R)\) with overwhelming probability.
For this apply the Taylor argument on cubes of side \(\asymp R/\beta\)
and take a polynomial union. Thus
\(\|v_R U_e\|\lesssim_{\log}(L/R)s^{-1/2}=o(s^{-1/4})\).
Exceptional costs follow by the same moment estimates as in P §6.
Also \(\sqrt\lambda\|U\|=o(s^{-1/4})\). By P(20),(21) the
resolvent on \(\phi_1\) may be replaced by the resolvent on \(v_{R,1}\)
with error \(o(\sqrt T s^{-1/4})\).

For \(H_S=\nabla^* S\nabla/2\) let \(w=(\lambda+H_S)^{-1}v_{R,1}\).
The denominator in Fourier variables is
\(\lambda+s(1-\cos\xi_2)+(1-\cos\xi_3)\).
Changing variables to \((\sqrt s\,\xi_2,\xi_3)\) gives
\[
 \|w\|^2\le C T/\sqrt s,\qquad
 \|S^{1/2}\nabla w\|^2
 \le C s^{-1/2}\log(1+sT/R^2)\lesssim_{\log}s^{-1/2}.
\]
On the \(a\)-cubes the supremum of
\(|S^{1/2}\nabla w|+(R/\sqrt s)|S^{1/2}\nabla^2 w|\)
is \(O_{\log}(s^{-1/4})\) with overwhelming probability,
with the weighting on the first difference index.
This follows as above since \(|\xi|\le\sqrt s/R\) on (I).

For each \(a\)-cube take physical data \((P_Q,S P_Q)\) with \(P_Q\)
the corner gradient of \(w\). The normalized vector
\(p=S^{1/2}P_Q\) has size \(O_{\log}(s^{-1/4})\) there.
The rough bound in §3 has size \(O_{\log}(s^{-1/4})\) by (L).
Hence the squared defect in P §6 is
\(O_{\log}(s^{-3/4})\) and \(\|W\|\lesssim_{\log} a s^{-1/4}\).
Poincaré and the drift supremum show
\(\sqrt\lambda\|W\|+\|v_R W_e\|=o(s^{-1/4})\).
The last freezing error in P §6, with \(sI\) replaced by \(S\),
is at most \(O_{\log}(s^3(a\sqrt s/R)s^{-1/4})\) and is negligible.

For the remaining drift take \(D\asymp\sqrt T\,s^{10}\) and the
same ellipse with \(R\) replaced by \(D\), keeping \(S\) fixed.
By N(42) on the containing annulus \(1/D<|\xi|\le\sqrt s/R\),
the \(12\) coefficient of \(k_D-k_R\) has \(L^2\) norm at most
\(O_{\log}(s^{1/4})\) and the \(i3\) coefficients at most
\(O_{\log}(s^{-1/4})\). The gradient of \(w\) has planar norms
\(O_{\log}(s^{-3/4})\) and vertical norm \(O_{\log}(s^{-1/4})\).
Using the fourth-moment inequality as in P §6 gives
\[
 \|(k_D-k_R)\nabla w\|\lesssim_{\log}s^{-1/2},\qquad
 \|v_Dw_e\|\le C\sqrt T/D.
\]
This proves \(\|\mathcal R v_{R,1}-w\|=o(\sqrt T s^{-1/4})\).
Removing the ellipse costs \(O(Rs^{-3/4})\) in norm by integrating
\(|z|^{-4}/\sqrt s\) over \(|z|>\sqrt s/R\) in the changed variables.
Replacing \(s\) by \(D_T\) has a vanishing relative multiplier error.

Finally P §7 applies verbatim with \(a_t=\sqrt t D_t^{-1/4}\),
and the fixed-speed heat generator having diffusivities \(d,d,1\).
The fixed-speed predictor and resolvent norms are at most
\(C\sqrt t\,d^{-1/4}\) by the same change of variables.
The increment modulus uses \((1+|\log x|)^{1/6}\).
This proves the first assertion in (A). For the second,
\[
 \frac{\sqrt{D_T}}{T}\mathbb E h_T^2
 =\int_0^1\!\!\int_0^1 T\sqrt{D_T}\,
 p^{(1)}_{TD_T(u+v)}(0)p^{(1)}_{T(u+v)}(0)\,du\,dv
 \longrightarrow \int_0^1\!\!\int_0^1\frac{du\,dv}{2\pi(u+v)}
 =\frac{\log2}{\pi}.
\]
Indeed the one-dimensional bound \(p^{(1)}_t(0)\le C/\sqrt t\)
and the asymptotic \(p^{(1)}_t(0)\sim(2\pi t)^{-1/2}\)
follow by Fourier inversion. This supplies the claimed constant.
