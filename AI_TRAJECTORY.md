# AI Research Trajectory — PC-91112

- **Problem:** PC-91112 (*Can transverse heat averaging predict the tracer cloud center on the 3D Manhattan lattice?*)
- **Contributor:** Bo Chen (University of Hong Kong, `@bochencs`)
- **AI Models:** GPT-6 series
- **Trace file:** `trace/session_trace.jsonl` (69 events, `2026-12-27T09:22:18Z` to `2026-12-27T09:58:33Z`)

## Workflow Summary

1. **Problem & Reference Audit:** Parsed PC-91112 and checked the exact assumptions of Nguyen (arXiv:2612.38053v1) at $d_{\mathrm{fix}}=3, \nu=1$ (in particular N Propositions 3.1, 3.3, 4.1, 4.7 and equations N(12)–N(185)).
2. **Flux-Only Sub-Cube Correction & Two-Partition Contraction (`PROOF.md` §§1–5):** Formulated the sub-cube flux correction ($l\asymp a s^{-20}$) to boost $e_R$ from $O(s_R^{-\rho})$ to $O_{\log}(s_R^{-2})$, then introduced a second fine partition inside N Proposition 4.1 at fixed Fourier cutoff $K=R$ to drive $g_L$ down to $O(s^{-2-\gamma})$.
3. **Stationary Resolvent & Laplace Inversion (`PROOF.md` §§6–7):** Assembled the $L$-cell and $a$-cell correctors for the high- and low-frequency drifts to prove $\|r_T - g_T^{D_T}\|_{L^2} = o(\sqrt{T}/\sqrt[4]{L_T})$, and passed to fixed time $T$ via Laplace inversion.
4. **Independent Verification & Extensions (`audit/INPUT.md`, `audit/SCALE.md`, `audit/LIMITS.md`, `PATH.md`, `TWO.md`, `audit/PATH-REVIEW.md`):**
   - Independently verified all uses of N Propositions 3.1 and 3.3 at $\nu=1$ and derived a direct single-sign-flip proof improving the mixing error to $O(s^C/a)$.
   - Independently verified the two-partition contraction and derived a sharper fluctuation bound without intermediate square-root losses.
   - Independently verified the stationary resolvent, time-uniform maximal coupling (`PATH.md`), and the two-oriented-directions extension (`TWO.md`).
