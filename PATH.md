# PC-91112. Uniform coupling of the cloud center on a time interval

I use the cell bounds through (19) of [PROOF](PROOF.md),
and the local stream identities N(12),(16),(30),(36) as there.
This argument goes directly from the cell estimates to the time domain.
The two-sided derivative estimate in §1 was also suggested independently
by the author of PROOF.

Put \(D_t=\sqrt{2/\pi}\sqrt{\log(e+t)}\), \(a_T^2=T/\sqrt{\log(e+T)}\),
and \(h_t^d=\int_0^t e^{-drH}\phi_1\,dr\). For the same realization of
all the arrows,
\[
 \mathbb E\sup_{0\le t\le T}|m_t-h_t^{D_T}|^2+
 \mathbb E\sup_{0\le t\le T}|m_t-h_t^{D_t}|^2=o(a_T^2). \tag{P1}
\]
In particular the three conditional means in the problem, divided by
\(a_T\) and observed at times \(Tu,\ 0\le u\le1\), converge jointly
in law in \(C([0,1],\mathbb R^3)\). The three limits are independent
centered Gaussian processes. Each has covariance
\[
 \frac{\sqrt{2/\pi}}4
 \big((u+v)\log(u+v)-u\log u-v\log v\big) , \tag{P2}
\]
with \(0\log0=0\). Their finite-time covariance functions converge
uniformly after normalization.

## 1. Two maximal estimates

Use the stationary environment space with the uniform grid shift of §6
of PROOF. Set \(P_t=e^{tG}\), \(G+G^*=-2H=-\nabla^*\nabla\).
Norms without subscripts are in stationary \(L^2\), including the shift.
For a time family \(F\), put \(\mathcal M_T(F)=\|\sup_{0\le t\le T}|F_t|\|_2\).
All families below have continuous versions for the time supremum.
Indeed the bounded generator gives differentiable \(L^2\) trajectories
and integration of their derivatives gives absolutely continuous
versions on finite intervals.

For every stationary current \(J\in L^2\),
\[
 \mathcal M_T\left(\int_0^t P_r\nabla^*J\,dr\right)
 \le C\sqrt T\,\|J\|. \tag{P3}
\]
For a proof, let \(f=(T^{-1}+H)^{-1}\nabla^*J\).
Testing against \(f\) gives
\(T^{-1/2}\|f\|+\|\nabla f\|\le C\|J\|\).
Along the stationary process \(Y_r\) on \([0,T]\), use the forward
Dynkin martingale \(M\) for \(f,G\) and the backward one \(N\) for
\(f,G^*\) on the reversed interval. At deterministic times,
\[
 M_t+N_T-N_{T-t}=2\int_0^t Hf(Y_r)\,dr .
\]
Each terminal second moment equals \(T\|\nabla f\|^2\), by stationarity
and the identity for \(G+G^*\). Bounded truncation and \(L^2\)
convergence justify the identities for \(f\in L^2\).
Apply Doob's inequality on rational times and continuity of the integral.
The term \(T^{-1}\int_0^t f(Y_r)\,dr\) costs at most \(\|f\|\) in
the maximal norm. Conditional expectation given \(Y_0\) and Jensen
give (P3).

For \(s\asymp\sqrt{\log T}\), \(T\ge 3\), and any fixed \(N>0\),
\[
 \mathcal M_T(P_t f)\le C_N s^5\|f\|+C_N T^{-N}\|f\|_4 ,
 \qquad f\in L^4. \tag{P4}
\]
Take a dyadic cutoff \(D_*\asymp T^{N+3}\).
By N(35),(44) each stream coefficient has variance \(O_N(s^2)\).
Clip coefficients at \(s^3\) in the plaquette action to form a
bounded operator. By N(16),(46) its norm is \(O(s^3)\).
The omitted coefficient has \(L^4\) norm \(O_N(T^{-N-3})\) by the
tail \(C e^{-c_N s^4}\) at the clipping threshold.
Also \(\|v_{D_*}\|_4\le C/D_*\).
All these bounds hold on the enlarged stationary space. The stream
at one edge only uses finitely many translated coefficients and values.
By Hölder and the \(L^4\) contraction of \(P_r\), N(36) therefore gives
\[
 |\langle h,GP_r f\rangle|
 \le C_N\|\nabla h\|
 \left(s^3\|\nabla P_r f\|+T^{-N-3}\|f\|_4\right).
\]
Here the last drift is written as the divergence of \(-v_{D_*}(P_r f)_e\)
using the endpoint average. For \(t\ge1\),
\[
 \langle h,GP_t f\rangle
 =\frac1t\int_0^t\langle P_{t-r}^*h,GP_r f\rangle\,dr .
\]
Both \(\int_0^t\|\nabla P_r f\|^2\,dr\le\|f\|^2\) and its adjoint
counterpart follow by differentiating the squared norm. Thus
\[
 \|GP_t f\|\le C_N s^3 t^{-1}\|f\|+
 C_N T^{-N-3}t^{-1/2}\|f\|_4 .
\]
For \(0\le t\le1\) use boundedness of \(G\).
Integrating the derivative proves (P4).

For \(J\in C^1([0,T],L^2)\) with \(J_0=0\), time integration
and (P3) give
\[
 \mathcal M_T\left(\int_0^t P_{t-r}\nabla^* J_r\,dr\right)
 \le C\sqrt T\int_0^T\|\dot J_r\|\,dr . \tag{P5}
\]
Indeed the inner time integral after exchanging integrals is the
primitive in (P3) for \(\dot J_b\), stopped at \(t-b\) for \(b\le t\).
For Bochner integrable \(f\in L^1([0,T],L^4)\), Minkowski and (P4) give
\[
 \mathcal M_T\left(\int_0^t P_{t-r} f_r\,dr\right)
 \le C_N\int_0^T(s^5\|f_r\|+T^{-N}\|f_r\|_4)\,dr . \tag{P6}
\]
These inequalities follow first on rational times, then on the
full interval by the continuous versions.

## 2. Removing the high frequencies

Use dyadic lengths
\[
 R\asymp\sqrt T(\log T)^{-5},\quad s=s_R,\quad
 L\asymp R s^{1/8},\quad a\asymp R s^{-20},\quad
 D\asymp\sqrt T\,s^{10}.
\]
Write \(\lesssim_{\log}\) for losses of a fixed power of \(1+\log s\).
Thus \(s\sim D_T\), \(R\asymp\sqrt T\,s^{-10}\).
Here \(D\) and \(D_*\) are different cutoff lengths.
Use the nested grids and weighted assembly of §6 of PROOF.
For the \(L\)-cell potential \(U\) at cutoff \(R\), physical data
\((e_1,s e_1)\), the argument leading to (21) gives
\[
 \phi_1+GU=v_{R,1}+\nabla^* B_0,\quad
 \|B_0\|=o(s^{-1/2}),\qquad \|U\|\lesssim_{\log} L/s .
\]
The current \(B_0\) here includes the endpoint term
\(-v_R U_e\) and minus one half of the assembled field
\(F-\nabla\psi\). Moreover \(\|U\|_4\le T^C\) for a fixed \(C\).
Indeed a pointwise vertex value on a cube of side \(b\) is bounded
by \(C b^{3/2}\) times its weighted spatial norm. Poincaré and N(47)
give polynomial bounds on all fixed moments of the spatial norm of
\(U/L\) in \(s\). No dimension-free fourth moment for \(U\) is needed.

Use (P3) on \(B_0\) and (P4) on \(U\) with \(N>C+2\).
Since \(s^5L/s=o(a_T)\) and
\(\int_0^t P_rGU\,dr=P_tU-U\),
\[
 \mathcal M_T\left(m_t-\int_0^t P_r v_{R,1}\,dr\right)=o(a_T).
 \tag{P7}
\]

## 3. The low-frequency response

Put \(w_t=\int_0^t e^{-rsH}v_{R,1}\,dr,\ b_t=(R^2+st)^{1/2}\).
On each \(a\)-cube \(Q\) with lower corner \(x_Q\), solve (1) of
PROOF at cutoff \(R\), with physical data
\((p_Q(t),s p_Q(t))\), where \(p_Q(t)=\nabla w_t(x_Q)\).
Write \(W_t\) for the assembled potential. The map from this data to
the solution is linear. In each derivative the new data therefore
come from \(\dot w_t=e^{-tsH}v_{R,1}\). All estimates below hold
for each \(t\) with the same constants. We need integrals of norms,
so no exceptional set uniform over the continuum of times is required.

For \(j=0,1,2\), each forward spatial difference of order \(j\) of
\(\dot w_t\) has stationary \(L^2\) norm bounded by \(C b_t^{-1-j}\).
Indeed the squared norm is at most
\(C\int_0^{1/R}r^{2j+1}e^{-c st r^2}\,dr\).
The supremum over a reference \(R\)-cube satisfies the same bounds
up to logarithms with overwhelming probability. Expand the phase as
in (5) of PROOF. Every multiplier factor \(R\xi_i\) has modulus at
most one, so the coefficient bound also holds for every Taylor term
before the factorial. N(44) and Minkowski give a factor \(C\sqrt k\)
in moment order \(k\ge2\) for the supremum. Apply Markov with
\(k=\lfloor\log s\rfloor\). In particular these suprema satisfy the
bounds in every fixed moment after rescaling by \(b_t^{1+j}\).

Let \(B'_t\) be the assembly of the following field on \(Q\),
\[
 (F_t-\nabla\psi_t)+(I+k_{R,Q}-sI)(\nabla w_t-p_Q(t)).
\]
As in §6 of PROOF, the identity for the assembled divergence is
\[
 \nabla^*((I+k_R)\nabla(w_t+W_t)-s\nabla w_t)=\nabla^*B'_t .
\]
The only dropped term is the assembled current \(j_t\), which has
zero divergence for each realization, including these random data.
By (9),(18) in PROOF the normalized matrix on a reference \(a\)-cube
differs from \(I\) by \(O_{\log}(s^{-1/2})\) with overwhelming probability.
Apply this bound with normalized derivative data
\((\sqrt s\,\dot p_Q(t),\sqrt s\,\dot p_Q(t))\).
The local square \(\|\dot F_t-\nabla\dot\psi_t\|_Q^2\)
is at most \(C_{\log}s^{1/2}b_t^{-4}\) there, using N(29).
The variation of \(\nabla\dot w_t\) across this cube is
\(O_{\log}(a b_t^{-3})\). Use N(46) and \(K_*\le s^3\)
for the second term. Since \(b_t\ge R\) and \(a/R=O(s^{-20})\),
after averaging over the grid shift we get
\[
 \|\dot B'_t\|\lesssim_{\log}s^{1/4} b_t^{-2},\qquad
 \|\dot W_t\|+R\|v_R(\dot W_t)_e\|
       \lesssim_{\log}a\sqrt s\, b_t^{-2}. \tag{P8}
\]
For the second estimate use Poincaré, the old energy bound (1)
and the local supremum of \(R|v_R|\).
On each exceptional event apply Hölder after scaling the spatial
norms in (P8) by \(b_t^2\), also dividing the potential by \(a\).
These rescaled cell quantities have moments bounded by powers of \(s\),
by the preceding Taylor bounds and N(46),(47). As for \(U\), the
pointwise estimate using the cell volume gives
\(\sup_{t\le T}\|\dot W_t\|_4\le T^C\) with fixed \(C\).

Define
\[
 J_t=\tfrac12 B'_t+v_R(W_t)_e+
       \tfrac12(k_D-k_R)\nabla w_t+v_D(w_t)_e .
\]
Subtract the two generator expressions at \(R,D\) as in PROOF.
Since \((\partial_t+sH)w_t=v_{R,1}\),
\[
 (\partial_t-G)(w_t+W_t)-v_{R,1}=\dot W_t+\nabla^*J_t,\qquad
 w_0=W_0=J_0=0 . \tag{P9}
\]
N(35),(44) give an \(L^4\) bound \(C\sqrt{\log(D/R)}\)
for each band coefficient, \(C/D\) for a component of \(v_D\),
and \(C b_t^{-1-j}\) for an order \(j\) difference of \(\dot w_t\).
For fixed \(T\), all heat fields are differentiable in every finite
moment by the bounded lattice generator and N(44). On each finite cell
the solution map is linear in the data. Its random operator norm has
all finite moments by N(47), Poincaré and the pointwise vertex bound.
Thus by Hölder \(J\in C^1([0,T],L^2)\) and \(\dot W\in C([0,T],L^4)\).
There are finitely many plaquette terms at an edge. By Hölder and (P8),
\[
 \|\dot J_t\|\lesssim_{\log}
 (s^{1/4}+a\sqrt s/R+1)b_t^{-2}+D^{-1}b_t^{-1}.
\]
Now \(\int_0^T b_t^{-2}dt=s^{-1}\log(1+sT/R^2)\lesssim_{\log} s^{-1}\)
and \(\int_0^T b_t^{-1}dt\le2\sqrt{T/s}\). Consequently
\[
 \int_0^T\|\dot J_t\|dt=o(s^{-1/2}),\qquad
 s^5\int_0^T\|\dot W_t\|dt\lesssim_{\log}s^5a/\sqrt s=o(a_T).
\]
Apply Duhamel to (P9), (P5) to \(J_t\), and (P6) to \(\dot W_t\)
with \(N>C+2\). The unsubtracted endpoint \(W_t\) is controlled by
the integral of \(\|\dot W_t\|\). We conclude that
\[
 \mathcal M_T\left(\int_0^t P_r v_{R,1}\,dr-w_t\right)=o(a_T).
 \tag{P10}
\]

## 4. The predictor and the path limit

For \(r>0\), Parseval on the transverse plane gives
\[
 \|e^{-srH}(\phi_1-v_{R,1})\|\le C(sr)^{-1/2}e^{-c sr/R^2}.
\]
Integration costs \(O(R/s)=o(a_T)\) in maximal norm.
Also \(\|(e^{-srH}-e^{-D_T rH})\phi_1\|
 \le C|s/D_T-1|(sr)^{-1/2}\) for sufficiently large \(T\), by
the mean value theorem and integration on the same plane.
This proves the first assertion of (P1) by (P7),(P10).

For the varying diffusivity, differentiate \(h_t^{D_t}\). In addition
to \(e^{-D_t tH}\phi_1\) there is the term
\(-D'_t\int_0^t rH e^{-D_t rH}\phi_1\,dr\),
of norm at most \(C(D'_t/D_t)\sqrt{t/D_t}\).
Integrate this norm and
\(\|(e^{-D_t tH}-e^{-D_T tH})\phi_1\|\) from 0 to \(T\).
After \(t=Tu\) and division by \(a_T\), both integrands are dominated
by \(C u^{-1/2}(1+|\log u|)^{1/4}\), using
\(D_T/D_{Tu}\le(1+|\log u|)^{1/2}\) and boundedness of \(tD'_t/D_t\).
Both tend to zero for fixed \(u>0\), since \(D_{Tu}/D_T\to1\)
and \(tD'_t/D_t\to0\). This proves the second assertion.
All final paths depend only on the original arrows, so their norms
over the enlarged space coincide with the required norms.

For \(h_{Tu}^{D_T}/a_T\), the covariance computation and the maximum
line weight bound (each weight is at most $C D_T^{-1}(1+\log(1+D_T T)) = o(a_T)$) give finite-dimensional
convergence with covariance (P2). The heat increment identity gives
a squared \(L^2\) increment at most \(C|u-v|\), uniformly in \(T\).
The fourth moment is at most three times its square by independence
of the signs. Thus Kolmogorov's tightness criterion applies.
The covariance functions converge uniformly by the increment estimate
and compactness. Apply (P1) in all three directions to transfer tightness,
finite-dimensional convergence and uniform covariance convergence
to the center. The predictor families use independent line orientations
in the three directions.
