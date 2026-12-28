# Release Guide: Real-vs-Complex Schmidt-Number Separation on $4\otimes 4$ PPT Bound-Entangled States and Exact Collapse of Low-Level Ancilla-DPS Relaxations

- **Prepared**: `2026-12-27 (UTC+8)` (v3 proof-precision, terminology, and verifier-hardening revision; previous `v1.1.0` prepared `2026-12-15`, `v1.0.0` prepared `2026-12-10`)
- **Author / Creator**: `Chucheng Xiang` (`xcc2020@mail.ustc.edu.cn`, ORCID `0009-0000-3310-5528`; no institutional affiliation)
- **Target GitHub Repository**: `https://github.com/xccElephant/real-ppt-schmidt-dps`
- **Current Live Tag (`v1.1.0`)**: `https://github.com/xccElephant/real-ppt-schmidt-dps/releases/tag/v1.1.0` (commit `92e2ec270b6549605b95c788d0c53afce49c028`)
- **Next Release Tag (Preprint v3)**: `v1.2.0`
- **Archival Records**:
  - **Zenodo Concept DOI**: `https://doi.org/10.5281/zenodo.25101117` (previous `v1.1.0` Version DOI: `https://doi.org/10.5281/zenodo.25246003`; `v1.0.0` Version DOI: `https://doi.org/10.5281/zenodo.25101118`)
  - **aiXiv Preprint**: `https://aixiv.online/abs/2612.03864` (v3 update: `aiXiv:2612.03864v3`)
- **Target Venues**: *Physical Review A* (*PRA*), *Journal of Mathematical Physics* (*JMP*), *Linear Algebra and its Applications* (*LAA*), *Quantum*

---

## 1. Release Package Inventory & SHA-256 Checksums (`v1.2.0` / Preprint v3)

| File | Size | SHA-256 | Purpose |
| :--- | :---: | --- | :--- |
| `paper/main.tex` | `65 KB` | `0c2d9fbc725d4d505a8156f22392fb7ff9530ad26e63f28ad9022f4ad05d7570` | Self-contained LaTeX manuscript (v3 proof-precision & terminology revision) |
| `paper/main.pdf` | `542 KB` | `8a2bfa026ec924fd1037a1434289d35b68729b3a4e464bf7742cf6cc14337726` | Compiled 15-page A4 preprint (`0` errors, `0` warnings, `0` overfull boxes, PDF metadata set) |
| `verify_all.py` | `50 KB` | `05b13b4f63ff9026bf556668e520cae20084611db555a4d43f875cc5c87b6759` | Self-contained zero-float Python/SymPy verifier (`0` `assert` nodes; `-I` and `-O` identical; ~10s) |
| `README.md` | `6.7 KB` | `865296cdc88240004a82ef15e4c67a91d624d55fce474e17ff6e3afb49153542` | Repository overview, archival links, and quick-start replay instructions |
| `LICENSE` | `1.1 KB` | `071e34b6ea28f660b7524f67573dbcfe3821e549108a39b357fad3170db483e5` | MIT License (unchanged from `v1.0.0`) |
| `CITATION.cff` | `827 B` | `0dfbd2c0a369dd54e453a28944b70bcc2729646dfb8eb070bea5d481c3f31bcd` | Software/preprint citation metadata (`version: 1.2.0`, Concept DOI) |
| `.zenodo.json` | `1.9 KB` | `88bb385b4428c4dfca6e6b2c5f5f0b936dabfaabe5d131de8c8178484aa25e7a` | Zenodo archive metadata (`version: 1.2.0`, `publication_date: 2026-12-27`) |
| `SHA256SUMS.txt` | `550 B` | See manifest | SHA-256 checksums for all tracked release artifacts (`7/7 OK`) |

---

## 2. Summary of v3 (`v1.2.0`) Revisions

No core theorems, matrices, or embedded SOS Gram certificates changed from `v1.1.0`. Four proof-precision, terminology, and verifier-hardening improvements were applied:

1. **Proposition 3 quantifier and expected-codimension precision (`paper/main.tex`, `verify_all.py`):**
   - Corrected the proof of Proposition 3(2) to state the exact existential equivalence $\exists\,\phi\in V_i\cap(W\otimes\C^4)\setminus\{0\} \iff \ker M_i(n,v)\neq\{0\} \iff \rank M_i(n,v)\le 7$ for general $K_i\in\C^{(16-d_i)\times 16}$, rather than writing the condition for a fixed $\psi_i$.
   - Clarified in Proposition 3(1)--(2) and its proof that $48-2(r+s)$ and $9-r, 9-s$ are *expected* (generic) codimensions, noting the determinantal upper bound $\le 9-d_i$ on nonempty irreducible components and illustrating the strict drop for special subspaces ($\dim V_1 = 6$ containing $\ket{0}\otimes\C^4$ yields the codimension-$2$ Schubert plane $\{W\in\Gr(2,4):\ket{0}\in W\}\subseteq Z_1^{(A)}$ rather than codimension $3$).
   - Replaced the floating-point residual note for $\rho_{\mathrm{exact}}$ in Remark 3(1) with the explicit exact admissible product vector $\ket{1}\otimes(-\ket{1})+\ket{0}\otimes\ket{0}=\ket{00}-\ket{11}\in V_1\cap V_2$, verified symbolically in `verify_all.py` alongside the codimension-drop witness, and added an explicit footnote noting that the floating-point numerical diagnostics in Remark 3(2)--(3) and exploratory seesaw searches in Section 6(1) are not replayed by `verify_all.py`.
2. **PPT cone boundary terminology (`paper/main.tex`, `verify_all.py`, `README.md`):** Replaced `"strictly PPT"` (which could suggest interior positive definiteness despite the nine zero eigenvalues of $\rho_{\mathrm{exact}}$ and $\rho_{\mathrm{exact}}^{T_B}$) with `"PPT and non-IPT with exact birank (7,7)"`.
3. **Unconditional verifier checks under `-O` (`verify_all.py`, `README.md`):** Replaced all `assert`-based proof checks in `verify_all.py` with unconditional runtime `require()` checks raising `VerificationError` (`0` `ast.Assert` nodes), ensuring `python3 -I verify_all.py` and `python3 -O verify_all.py` execute every check identically.
4. **PDF and table metadata (`paper/main.tex`, `CITATION.cff`, `.zenodo.json`):** Populated PDF `Author`, `Title`, `Subject`, and `Keywords` via `\hypersetup`, noted in Table 1's caption that four-decimal pivots are rounded display summaries of exact rationals, and bumped release metadata to `v1.2.0` (`2026-12-27`).

---

## 3. Step-by-Step Publication Checklist (`v1.2.0` / Preprint v3)

### Step 1 — Push Update to `xccElephant/real-ppt-schmidt-dps` & Tag `v1.2.0`
1. Sync the 7 tracked files (`paper/main.tex`, `paper/main.pdf`, `verify_all.py`, `README.md`, `LICENSE`, `CITATION.cff`, `.zenodo.json`, plus `SHA256SUMS.txt` and `RELEASE-GUIDE.md`) onto `main` of `https://github.com/xccElephant/real-ppt-schmidt-dps`.
2. Commit with author `Chucheng Xiang <xcc2020@mail.ustc.edu.cn>`, push `main`, tag `v1.2.0`, and publish GitHub Release `v1.2.0` with `paper/main.pdf` attached as `real-ppt-schmidt-dps-preprint.pdf`.

### Step 2 — Publish New Version on CERN Zenodo (under Concept DOI `10.5281/zenodo.25101117`)
1. Open the existing record `https://zenodo.org/records/25246003` and select **New version**.
2. Upload the updated `paper/main.pdf` and `real-ppt-schmidt-dps-1.2.0.zip`.
3. Update metadata from `.zenodo.json` (`version: 1.2.0`, `publication_date: 2026-12-27`, updated description, no affiliation) and publish to mint the v3 Version DOI under Concept DOI `10.5281/zenodo.25101117`.

### Step 3 — Submit v3 Update to aiXiv (`aiXiv:2612.03864`)
1. Upload the updated `paper/main.tex` and `paper/main.pdf` as `v3` of `https://aixiv.online/abs/2612.03864`.
2. Note in the v3 comment that core theorems, matrices, and exact rational SOS certificates are unchanged, and that Proposition 3's quantifier and expected-codimension proof, PPT boundary terminology, PDF metadata, and unconditional verifier guards (`-I` / `-O`) were tightened.

---

## 4. Pre-Release Verification & Hygiene Audit Log (`v1.2.0`)

- [x] **SHA-256 integrity**: `sha256sum -c SHA256SUMS.txt` (`7/7 OK`).
- [x] **Zero-float exact rational replay (`-I` and `-O`)**: `python3 -I verify_all.py`, `python3 -O verify_all.py`, and `python3 -I -O verify_all.py` all passed 100% end-to-end in `~10.3s` (`0` `ast.Assert` nodes; negative tamper tests rejected under `-I -O`).
- [x] **LaTeX build & visual inspection**: `pdflatex` compiled cleanly to 15-page A4 `paper/main.pdf` with `0` errors, `0` warnings, `0` undefined citations/references, `0` overfull/underfull `\hbox`es; `pdfinfo` confirms `Author: Chucheng Xiang`; modified pages visually inspected via `pdftoppm`.
- [x] **Recursive hygiene audit**: `0` forbidden matches across all release files, `pdftotext paper/main.pdf`, and `pdfinfo`.
