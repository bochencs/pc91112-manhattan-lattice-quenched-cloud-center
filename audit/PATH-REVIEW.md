# Time-uniform extension and two oriented directions

I checked [PATH](../PATH.md) against
[PROOF](../PROOF.md). I find no unresolved step in (P1)–(P10)
given the cell estimates through (19).

For (P3), stationarity interchanges the generator with its adjoint for
the reversed process at deterministic times. The boundary terms of
the two martingales cancel over the same interval. The derivative of
the stationary squared norm is \(-\|\nabla P_t f\|^2\) with exactly
this coefficient, which also fixes the bracket normalization. For
(P4), the large cutoff costs \(O_N(\log T)\) in stream variance.
The quartic tail after clipping is superpolynomial in \(T^{-1}\).
The \(t^{-1}\) bound follows by averaging the bilinear form with
the forward and adjoint semigroups and integrating their energies.
The \(s^5\) loss includes \(\log T\). The fourth moments of the
correctors need only a polynomial in \(T\) since \(N\) is freely
chosen independently of the fields to which (P4) applies.

For (P8), the local cutoff matrix is close to identity by (9), uniformly
in derivative data, and the elliptic problems are linear. The derivative
of the cell data has size \(O_{\log}(b_t^{-2})\) in physical units.
The normalized size acquires \(\sqrt s\), which after multiplying
the squared error \(O_{\log}(s^{-1/2})\) gives the claimed
\(s^{1/4}\) in the norm. The current of (P9) has positive sign
on both band terms because it appears in \(\partial_t-G\).
Stochastic exceptional sets can be bounded at each time before
integrating the norms. Thus no union over a continuum of times occurs.
The varying-speed derivative term is \(O((D_t'/D_t)\sqrt{t/D_t})\)
by Fourier integration. The stated majorant is integrable. The fourth
moment inequality applies to the linear predictor, then the maximal
error transfers tightness. This proves uniform convergence of the
covariances as well as the joint path limit.

## Extension of PATH to [TWO](../TWO.md)

The two assertions (P1) hold for the predictor in TWO, with
\(a_T^2=T/\sqrt{D_T}\) and the two heat speeds \(D_T,1\).
The two oriented centers divided by \(a_T\) converge jointly on
\([0,1]\) to independent centered Gaussian processes of covariance
\[
 \frac{(u+v)\log(u+v)-u\log u-v\log v}{2\pi}.
\]
The conditional mean in the free coordinate is identically zero.
Here are the changes to the time-uniform argument.

For (P4) keep the anisotropic stream parameter \(s=s_R\), take the
large cutoff \(D_*\) with a spherical frequency region, and clip at
\(s^3\). By N(42) each stream coefficient has variance
\(O_N(\sqrt{s}\log T)=O_N(s^2)\). Hence (P4) holds, since
\(s^3\log T=O(s^{9/2})=O(s^5)\). The high current is
\(o(s^{-1/4})\) by TWO §5 and \(s^5 Ls^{-3/4}=o(a_T)\) since
\(R\asymp\sqrt T\,s^{-15/2}\). This proves (P7).

Take \(b_t^2=R^2+st\) and \(w_t=\int_0^t e^{-rH_S} v_{R,1}\,dr\).
The change of variables \((\xi_2,\xi_3/\sqrt s)\) and integration
over the disk of radius \(1/R\) give the following moment bounds,
also valid up to logarithmic factors for the local suprema on
\(a\)-cubes by Taylor expansion as in TWO.
\[
 \|\dot w_t\|\le Cs^{1/4} b_t^{-1},\qquad
 \|S^{1/2}\nabla\dot w_t\|\le Cs^{3/4}b_t^{-2},\qquad
 \|\nabla^2\dot w_t\|\le Cs^{5/4}b_t^{-3}.
\]
In particular the planar gradient has size \(O(s^{1/4}b_t^{-2})\).
With the physical flux \(S p_Q(t)\) and \(S\) replacing \(sI\),
the bound \(O_{\log}(s^{-1/4})\) for the matrix error gives
\[
 \|\dot B'_t\|\lesssim_{\log}s^{5/8}b_t^{-2},\qquad
 \|\dot W_t\|+R s^{-1/4}\|v_R(\dot W_t)_e\|
         \lesssim_{\log}a s^{3/4} b_t^{-2}.
\]
The variation term of \(\dot B'_t\) costs at most
\(O_{\log}(s^3 a s^{5/4} b_t^{-3})\). All moment and exceptional
bounds follow as in (P8). For the difference of the two elliptical
streams take \(D\asymp\sqrt T\,s^{10}\). By TWO §5 the planar
coefficient costs \(s^{1/4}\) against a planar gradient, and the mixed
coefficients cost \(s^{-1/4}\) against a gradient of either type,
up to logarithms. Hence
\[
 \|\dot J_t\|\lesssim_{\log}
 (s^{5/8}+a s/R+s^{1/2})b_t^{-2}+D^{-1}s^{1/2}b_t^{-1}.
\]
Its time integral is \(o(s^{-1/4})\). Also
\(s^5\int_0^T\|\dot W_t\|dt\lesssim_{\log}s^5a s^{-1/4}=o(a_T)\).
Equations (P3)–(P6) now give (P10). The omission of the frequencies
outside the ellipse in PATH §4 costs at most
\(\int_0^T C s^{-1/4}r^{-1/2}e^{-csr/R^2}\,dr=O(Rs^{-3/4})\).
For the speed derivative, replace the isotropic estimate by
\(C(D_t'/D_t)\sqrt t\,D_t^{-1/4}\), using the change of variables
above and the planar heat generator in the derivative. The scaled
majorant is \(C u^{-1/2}(1+|\log u|)^{1/6}\).
Finally, a single predictor coefficient is at most
\(C D_T^{-1/2}(1+\log T)\) for \(T\ge2\), by heat kernel bounds
on \([0,1]\) and \([1,T]\). It is \(o(a_T)\), so the finite-dimensional
Gaussian limit follows as in PATH, with covariance obtained from
the final integral of TWO over \([0,u]\times[0,v]\).
The heat semigroup increment argument and fourth moments are unchanged.
