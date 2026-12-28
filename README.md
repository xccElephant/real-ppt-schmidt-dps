# Real-vs-Complex Schmidt-Number Separation on $4\otimes 4$ PPT Bound-Entangled States and Exact Collapse of Low-Level Ancilla-DPS Relaxations

Standalone preprint, exact rational certificates, and zero-float Python/SymPy verifier for:

> **Real-vs-Complex Schmidt-Number Separation on $4\otimes 4$ PPT Bound-Entangled States and Exact Collapse of Low-Level Ancilla-DPS Relaxations**  
> Chucheng Xiang (`xcc2020@mail.ustc.edu.cn`, ORCID: [`0009-0000-3310-5528`](https://orcid.org/0009-0000-3310-5528))  
> Preprint: [`aiXiv:2612.03864`](https://aixiv.online/abs/2612.03864) · Zenodo Concept DOI: [`10.5281/zenodo.25101117`](https://doi.org/10.5281/zenodo.25101117)

## Main Results (100% Zero-Float Verified in ~11 Seconds)

Note: The complex open problems $M_{\mathrm{PPT}}^{\mathbb{C}}(4,4)\in\{2,3\}$ (following Lee's upper bound $M_{\mathrm{PPT}}^{\mathbb{C}}(4,4)\le 3$ in `arXiv:2612.11228v2`, where attainability of $3$ over $\mathbb{C}$ remains open) and $M_{\mathrm{PPT}}^{\mathbb{C}}(3,4)\in\{2,3\}$ remain open. This package establishes two unconditional exact theorems and one algebraic-geometric obstruction criterion:

1. **Theorem 1 — Real-vs-Complex PPT Schmidt-Number Separation on $\mathbb{R}^4\otimes\mathbb{R}^4$:**
   - Constructs an explicit integer-scaled, isospectral, non-IPT birank-$(7,7)$ real PPT state $\rho_{\mathrm{exact}} = \frac{1}{64} R_{64}$ satisfying
     $$\mathrm{SN}_{\mathbb{C}}(\rho_{\mathrm{exact}}) = 2 < 3 = \mathrm{SN}_{\mathbb{R}}(\rho_{\mathrm{exact}}),$$
     establishing $M_{\mathrm{PPT}}^{\mathbb{R}}(4,4) \ge 3$ (matching the value $3$ of Lee's complex upper bound over $\mathbb{R}$, while whether $3$ is attained over $\mathbb{C}$ remains open).
   - Certifies $\mathrm{SN}_{\mathbb{C}}(\rho_{\mathrm{exact}}) = 2$ via an exact 8-vector Gaussian-integer Schmidt-rank-$2$ decomposition and exact realignment trace norm $\|\mathcal{R}(\rho_{\mathrm{exact}})\|_1 = \frac{9}{8} > 1$.
   - Certifies $\mathrm{SN}_{\mathbb{R}}(\rho_{\mathrm{exact}}) = 3$ via an explicit 8-vector real Schmidt-rank-$\le 3$ decomposition and an explicit $\mathrm{SO}(2)\times\mathrm{SO}(2)$-invariant real $2$-positive indecomposable map $\widetilde{\Phi}: M_4(\mathbb{R}) \to M_4(\mathbb{R})$ with Choi matrix $\widetilde{W} = W_{\mathrm{ex}} + \frac{1}{3}I_{16}$ and $\mathrm{Tr}(\widetilde{W}\rho_{\mathrm{exact}}) = -\frac{1}{6} < 0$.
   - Proves real $2$-positivity of $\widetilde{\Phi}$ end-to-end with zero floats: exact $16$-variable block identity, $\mathrm{SO}(2)\times\mathrm{SO}(2)$ invariance and unitary-basis global gauge fixing, Schur parametrization on $\{\det(B)\neq 0\}$, all $4$ Sylvester leading principal minors of the $4\times 4$ Hessian $H_0$, exact zero-residual symbolic derivation of the $242$-term integer polynomial $P_{\mathrm{target}}$, pure-`Fraction` $LDL^T$ certification of all $8$ strictly positive-definite double-facial SOS Gram blocks ($44$ basis polynomials, global minimum pivot $> 69/100$), and topological density extension to all real rank-$\le 2$ matrices.
   - Verifies that $\widetilde{\Phi}_{\mathbb{C}}$ is complex $1$-positive indecomposable yet not complex $2$-positive (attaining $-\frac{4}{3}$ on $W_{\mathrm{ex}}$ and $-1$ on $\widetilde{W}$ on an explicit complex rank-$2$ unit vector), and that neither the Breuer--Hall nor the Robertson map on $M_4(\mathbb{R})$ is real $2$-positive (both violated by $\frac{1}{\sqrt{2}}(|00\rangle+|22\rangle)$).

2. **Theorem 2 — Exact Collapse of Low-Level Ancilla-DPS and Real Biquadratic SOS Relaxations:**
   - **Level-1 PPT collapse (all $k\ge 1$):** Every complex PPT state admits the exact extension $\sigma = \frac{1}{k}\rho_{AB}\otimes I_{A'B'}$, answering the remark of vom Ende, Khatri, and Denisov (*Open Syst. Inf. Dyn.* **32**(4), 2550015 (2025), `doi:10.1142/S1230161225500155`, `arXiv:2508.21348v2`, Sec. 3.3, Eq. (6)) in the forward direction: $F(\Phi)\ge 0$ implies that $\Phi$ is decomposable (and $k$-positive), so the test can never certify an indecomposable map.
   - **Real degree-$4$ biquadratic SOS threshold ($k=1$ vs. $k\ge 2$):** Fails to collapse at $k=1$ (explicitly witnessed by $W = \sigma_y\otimes\sigma_y$ on $\frac{1}{4}(I_4 - \sigma_y\otimes\sigma_y)$), yet collapses unconditionally for all $k\ge 2$ on all real PPT states (including non-IPT states) via the exact IPT extension $\sigma = \frac{1}{k-1}(\rho_{AB}\otimes A_k + \rho_{AB}^{T_B}\otimes A_k^{T_{B'}})$ with $A_k = I_{A'B'} - \frac{1}{k} F_{A'B'}$.
   - **Level-2 ($T_{BB'}$-only) collapse at $k=2$:** Collapses unconditionally on all complex PPT states in arbitrary dimensions $(d_A,d_B)$ via an exact $U(2)$ Clebsch--Gordan construction with contraction weights $(0, 3, \sqrt{3}, \sqrt{3}, 1)$ and $X_{3/2} = X_{1/2,SS}$.

3. **Proposition 3 and Conjecture 4 — Rank-$3$ Local-Projection Obstruction Framework:**
   - Proves the expected real codimension count $48 - 2(r+s) > 16$ ($r+s\le 15$) on $\mathrm{Gr}(r,16)\times\mathrm{Gr}(s,16)$, the holomorphic reduction to determinantal loci $Z_1^{(A)}(\rho)\cap Z_2^{(A)}(\rho)\subset\mathrm{Gr}(2,4)$ of expected complex codimensions $9-r$ and $9-s$ ($r+s\le 13$), and the finite-dimensional degree-$5$ Pl\"ucker full-rank-$196$ criterion at birank $(6,6)$.
   - Clearly frames transversality on the coupled PPT birank-$(r,s)$ subvariety $\mathcal{V}_{\mathrm{PPT}}(r,s)$ as an open conjecture (Conjecture 4) alongside corroborating numerical evidence and exact symmetric exceptions.

## Quick Start (Zero-Float Exact Verification)

Requires Python 3 and `sympy` (no `numpy`, `scipy`, or numerical SDP solvers are used anywhere in verification; all checks use unconditional runtime guards with zero `assert` statements so `-I` and `-O` behave identically):

```bash
sha256sum -c SHA256SUMS.txt
python3 -I verify_all.py
python3 -O verify_all.py
```

Expected runtime: **~11 seconds** per run on a single CPU core, verifying Theorems 1--2 and the exact symbolic/combinatorial parts of Section 5 (Hilbert-function dimensions $105, 196$, $\mathrm{GL}(2,\mathbb{C})$ Pl\"ucker homogeneity, the explicit exact admissible product vector on $\rho_{\mathrm{exact}}$, and the coordinate-subspace codimension-drop witness) with zero floating-point operations. Exploratory floating-point diagnostics in Remark 3(2)--(3) and Section 6(1) are not replayed by `verify_all.py`.

## Package Layout

- `paper/main.tex`, `paper/main.pdf` — self-contained LaTeX preprint and compiled 15-page A4 PDF.
- `verify_all.py` — self-contained zero-float exact rational and symbolic verifier (including the embedded 8-block double-facial rational SOS certificate).
- `SHA256SUMS.txt` — SHA-256 integrity manifest.
- `CITATION.cff`, `.zenodo.json` — citation and Zenodo archive metadata.
- `LICENSE` — MIT License.
- `RELEASE-GUIDE.md` — publication and archival checklist.
