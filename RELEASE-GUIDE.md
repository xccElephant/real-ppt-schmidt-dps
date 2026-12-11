# Release Guide: Real-vs-Complex Schmidt-Number Separation on $4\otimes 4$ PPT Bound-Entangled States and Exact Collapse of Low-Level Ancilla-DPS Relaxations

- **Prepared**: `2026-12-10 (UTC+8)`
- **Author / Creator**: `Chucheng Xiang` (`xcc2020@mail.ustc.edu.cn`, ORCID `0009-0000-3310-5528`; no institutional affiliation)
- **Target GitHub Repository**: `https://github.com/xccElephant/real-ppt-schmidt-dps`
- **Target Release Tag**: `v1.0.0`
- **Target Venues**: *Physical Review A* (*PRA*), *Journal of Mathematical Physics* (*JMP*), *Linear Algebra and its Applications* (*LAA*), *Quantum* (preprint deposit: aiXiv / Hexagon / Zenodo)

---

## 1. Release Package Inventory & SHA-256 Checksums

| File | Size | SHA-256 | Purpose |
| :--- | :---: | --- | :--- |
| `paper/main.tex` | `61 KB` | `96b386cc9870bc2566d2a5bc2b46b08c67d186ed2d8927c5b24663bf4750a718` | Self-contained LaTeX manuscript |
| `paper/main.pdf` | `492 KB` | `7fb4f38c3ba6e004fc0af2e1c8de35bb35688b35253e5ca3bca6c2a562c43fd6` | Compiled 14-page A4 preprint (`0` errors, `0` warnings, `0` overfull boxes) |
| `verify_all.py` | `44 KB` | `bd6b26bf08be0be71aface17f9a769531caf25d5e378643f4eedf0272995eda3` | Self-contained zero-float Python/SymPy verifier (embedded 8-block SOS cert; ~11s) |
| `README.md` | `5.6 KB` | `dcce27e4ab48693aa2a4ac6544e2e75775132d4cd136d1ff590c8bb20311a0c8` | Repository overview and quick-start replay instructions |
| `LICENSE` | `1.1 KB` | `071e34b6ea28f660b7524f67573dbcfe3821e549108a39b357fad3170db483e5` | MIT License |
| `CITATION.cff` | `798 B` | `68f715c6f91beb3d207423931f25fe8f49a262b8c7d9b4cc264ce30536d04e6f` | Software/preprint citation metadata |
| `.zenodo.json` | `1.7 KB` | `78f1793a7b67156439f66421dd2f04a794e1b89129905f4691f450d6293d335b` | Zenodo archive metadata |
| `SHA256SUMS.txt` | `550 B` | See manifest | SHA-256 checksums for all tracked release artifacts |

---

## 2. Step-by-Step Publication Checklist

### Step 1 — Push Public GitHub Repository (`xccElephant/real-ppt-schmidt-dps`) & Tag `v1.0.0`
1. Create an empty public GitHub repository `xccElephant/real-ppt-schmidt-dps` (no template README or license).
2. In a clean staging copy of this directory (excluding `RELEASE-GUIDE.md` if preferred, or keeping it as release documentation):
   ```bash
   git init -b main
   git config user.name "Chucheng Xiang"
   git config user.email "xcc2020@mail.ustc.edu.cn"
   git add paper/main.tex paper/main.pdf verify_all.py README.md LICENSE CITATION.cff .zenodo.json SHA256SUMS.txt
   git commit -m "Initial release v1.0.0: real-vs-complex 4x4 PPT Schmidt-number separation and ancilla-DPS collapse"
   git remote add origin https://github.com/xccElephant/real-ppt-schmidt-dps.git
   git push -u origin main
   git tag -a v1.0.0 -m "v1.0.0: exact rational real-vs-complex 4x4 PPT Schmidt-number separation and ancilla-DPS collapse"
   git push origin v1.0.0
   ```
3. Create GitHub Release `v1.0.0` and attach `paper/main.pdf`.

### Step 2 — Mint Permanent DataCite DOI on CERN Zenodo
1. Open `https://zenodo.org/uploads/new` (or enable the GitHub–Zenodo webhook before pushing tag `v1.0.0`).
2. Upload `paper/main.pdf` and the `v1.0.0` repository archive.
3. Populate metadata verbatim from `.zenodo.json`:
   - **Resource type**: `Publication / Preprint`
   - **Title**: `Real-vs-Complex Schmidt-Number Separation on 4x4 PPT Bound-Entangled States and Exact Collapse of Low-Level Ancilla-DPS Relaxations`
   - **Creator**: Family name `Xiang`, Given names `Chucheng`, ORCID `0009-0000-3310-5528` (leave Affiliation blank)
   - **License**: `MIT License` · **Version**: `1.0.0`
   - **Related works**: `Is supplement to` → `https://github.com/xccElephant/real-ppt-schmidt-dps`
4. Publish and optionally backfill the minted DOI into `README.md` and `CITATION.cff`.

### Step 3 — Preprint Deposit (aiXiv / Hexagon) & Journal Submission
1. Deposit `paper/main.pdf` and `paper/main.tex` under Quantum Physics (`quant-ph`), author `Chucheng Xiang` (ORCID `0009-0000-3310-5528`, no institutional affiliation), linking the public GitHub repository and Zenodo DOI.
2. Submit the manuscript to *Physical Review A*, *Journal of Mathematical Physics*, *Linear Algebra and its Applications*, or *Quantum* (highlighting Theorems 1–2 as 100% zero-float exact rational results, Proposition 3 as an exact algebraic-geometric reduction, and Conjecture 4 as a clearly scoped open problem).

---

## 3. Pre-Release Verification & Hygiene Audit Log

- [x] **SHA-256 integrity**: `sha256sum -c SHA256SUMS.txt` (`7/7 OK`).
- [x] **Zero-float exact rational replay**: `python3 -I verify_all.py` passed 100% end-to-end in `~11s` covering:
  - Theorem 1: exact `Fraction` `LDL^T` for $R_{64}$ and $R_{64}^{T_B}$ (birank $(7,7)$, isospectral, non-IPT), 8-vector Gaussian-integer SR=2 decomposition, exact realignment norm $9/8 > 1$, 8-vector real SR$\le 3$ decomposition, exact Choi map $\Phi_{W_{\mathrm{ex}}}$, $\mathrm{Tr}(\widetilde{W}\rho_{\mathrm{exact}}) = -1/6$, full symbolic bridge to the $242$-term integer polynomial $P_{\mathrm{target}}$ (including all $4$ Sylvester minors of $H_0$ and density witness $\det(B)v_2 = 1$), pure-`Fraction` `LDL^T` PD check on all $8$ SOS Gram blocks ($\min\text{ pivot} > 69/100$), direct SymPy expansion $\sum_{k=1}^8 p_k^T G_k p_k - P_{\mathrm{target}} \equiv 0$, complex SR=2 witness attaining $-4/3$ on $W_{\mathrm{ex}}$ and $-1$ on $\widetilde{W}$, and real SR=2 violators for Breuer--Hall ($-1$) and Robertson ($-1/2$).
  - Theorem 2: Level-1 PPT collapse ($\sigma = \frac{1}{k}\rho_{AB}\otimes I_{A'B'}$), real degree-$4$ biquadratic SOS counterexample at $k=1$ ($\sigma_y\otimes\sigma_y$) and exact IPT extension for $k\ge 2$ (symbolic $k=2,3$ plus explicit $64\times 64$ `Fraction` `LDL^T` on non-IPT $\rho_{\mathrm{exact}}$), and exact SymPy $U(2)$ Clebsch--Gordan Level-2 ($T_{BB'}$-only) collapse at $k=2$.
  - Proposition 3: exact Hilbert function $\dim H^0(\mathrm{Gr}(2,4),\mathcal{O}(4))=105$, $\dim H^0(\mathrm{Gr}(2,4),\mathcal{O}(5))=196$, and $\mathrm{GL}(2)$ Pl\"ucker homogeneity $\det(G\otimes I_4) = (\det G)^4$.
- [x] **LaTeX build & visual inspection**: `pdflatex` compiled cleanly to 14-page A4 `paper/main.pdf` with `0` errors, `0` warnings, `0` overfull/underfull `\hbox`es; rendered pages visually inspected via `pdftoppm`.
- [x] **Recursive hygiene audit**: `0` forbidden matches across all text files and extracted `pdftotext paper/main.pdf`.
