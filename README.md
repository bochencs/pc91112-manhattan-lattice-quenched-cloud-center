# PC-91112: Quenched Transverse Heat Averaging for the Tracer Cloud Center on the 3D Manhattan Lattice

Complete affirmative resolution of OpenPhysics Commons problem **PC-91112** (*Can transverse heat averaging predict the tracer cloud center on the 3D Manhattan lattice?*), together with a time-uniform path coupling / functional Gaussian limit and the anisotropic two-oriented-axes extension ($d_{\mathrm{fix}}=2$).

## Main Results

1. **Affirmative proof of PC-91112 (`PROOF.md`, `paper.pdf` §1):** For the continuous-time walk on the 3D Manhattan lattice ($d_{\mathrm{fix}}=3$, rate $1$ along each oriented coordinate line) with $L_T=\log(e+T)$, $c=\sqrt{2/\pi}$, $D_T=c\sqrt{L_T}$, and
   $$h_T = \sum_{y\in\mathbb{Z}^2} \xi_y \int_0^T p_{D_T s}(y)\,ds,$$
   we prove
   $$\mathbb{E}\,|m_T - h_T|^2 = o\!\left(\frac{T}{\sqrt{L_T}}\right) \qquad (T\to\infty),$$
   and hence $\mathbb{E}\,m_T^2 \sim \frac{c\log 2}{2}\frac{T}{\sqrt{\log T}}$.
   - **Key ingredients:** Building on the variational coarse-graining framework of Nguyen (arXiv:2612.38053v1), we introduce a secondary flux-only cell correction on sub-cubes ($l \asymp a s^{-20}$) to sharpen the cell defect from $e_R = O(s_R^{-\rho})$ to $e_R \lesssim_{\log} s_R^{-2}$ at the original rates ($\nu=1$), then hold the Fourier cutoff fixed at $K=R$ and iterate a fixed-ratio two-partition contraction up to $L \asymp R s^{1/8}$ to obtain $g_L = O(s^{-2-\gamma})$ ($\gamma>0$). This yields the stationary resolvent coupling $\|r_T - g_T^{D_T}\|_{L^2} = o(\sqrt{T}/\sqrt[4]{L_T})$ and the fixed-time $L^2$ approximation via Laplace inversion.
2. **Time-uniform path coupling and functional CLT (`PATH.md`, `paper.pdf` §2):** Establishes the maximal coupling
   $$\mathbb{E}\sup_{0\le t\le T}|m_t - h_t^{D_T}|^2 + \mathbb{E}\sup_{0\le t\le T}|m_t - h_t^{D_t}|^2 = o\!\left(\frac{T}{\sqrt{L_T}}\right),$$
   implying joint convergence of $m_{Tu}/\sqrt{T/\sqrt{L_T}}$ in $C([0,1],\mathbb{R}^3)$ to three independent centered Gaussian processes with covariance $\frac{\sqrt{2/\pi}}{4}\big((u+v)\log(u+v)-u\log u-v\log v\big)$.
3. **Two oriented coordinate families ($d_{\mathrm{fix}}=2$, `TWO.md`, `paper.pdf` §3):** Extends the cell-improvement, elliptical-cutoff contraction, fixed-time coupling, and time-uniform path limit to two oriented directions and one unoriented direction, with $D_T=((3/(2\pi))\log(e+T))^{2/3}$ and $\mathbb{E}|m_T-h_T|^2 = o(T/\sqrt{D_T})$.

## Repository Contents

- `paper.pdf`, `paper/main.pdf`, `paper/main.tex` — Compiled manuscript and LaTeX source combining all three parts and references.
- `PROOF.md` — Complete proof of PC-91112 (Sections 1–7).
- `PATH.md` — Direct time-domain maximal coupling and functional Gaussian limit.
- `TWO.md` — Extension to two oriented coordinate families ($d_{\mathrm{fix}}=2$).
- `audit/INPUT.md`, `audit/SCALE.md`, `audit/LIMITS.md`, `audit/PATH-REVIEW.md` — Independent step-by-step verification notes covering the low-frequency inputs, two-partition contraction, stronger fluctuation bound, stationary resolvent / Laplace inversion, and path/anisotropic extensions.
- `AI_TRAJECTORY.md`, `trace/session_trace.jsonl` — Derivation and independent audit trajectory.
- `CITATION.cff`, `SHA256SUMS` — Citation metadata and file integrity checksums.

## References

- T.-M. Nguyen, *Superdiffusive invariance principles for the 3D Manhattan walk and the Matheron–de Marsily model*, arXiv:2612.38053v1 (2026), https://arxiv.org/abs/2612.38053v1.
- G. Matheron and G. de Marsily, *Is transport in porous media always diffusive? A counterexample*, Water Resources Research 16(5) (1980), 901–917, https://doi.org/10.1029/wr016i005p00901.
- X. Zhang and Z. Cui, *PC-091112: Can transverse heat averaging predict the tracer cloud center on the 3D Manhattan lattice?*, OpenPhysics Commons issue #9747, https://github.com/OpenRSI-Foundation/physics-commons/issues/9747.
