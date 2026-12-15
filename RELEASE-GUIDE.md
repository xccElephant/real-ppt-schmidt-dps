# Release Guide: Real-vs-Complex Schmidt-Number Separation on $4\otimes 4$ PPT Bound-Entangled States and Exact Collapse of Low-Level Ancilla-DPS Relaxations

- **Prepared**: `2026-12-15 (UTC+8)` (v2 wording and citation revision; previous `v1.0.0` prepared `2026-12-10`)
- **Author / Creator**: `Chucheng Xiang` (`xcc2020@mail.ustc.edu.cn`, ORCID `0009-0000-3310-5528`; no institutional affiliation)
- **Target GitHub Repository**: `https://github.com/xccElephant/real-ppt-schmidt-dps`
- **Current Live Tag (`v1.0.0`)**: `https://github.com/xccElephant/real-ppt-schmidt-dps/releases/tag/v1.0.0` (commit `f815dfb2ac9c53b95874fde1bd8f0ecef74fddfe`)
- **Next Release Tag (Preprint v2)**: `v1.1.0`
- **Archival Records**:
  - **Zenodo Concept DOI**: `https://doi.org/10.5281/zenodo.25101117` (previous `v1.0.0` Version DOI: `https://doi.org/10.5281/zenodo.25101118`)
  - **aiXiv Preprint**: `https://aixiv.online/abs/2612.03864` (v2 update: `aiXiv:2612.03864v2`)
- **Target Venues**: *Physical Review A* (*PRA*), *Journal of Mathematical Physics* (*JMP*), *Linear Algebra and its Applications* (*LAA*), *Quantum*

---

## 1. Release Package Inventory & SHA-256 Checksums (`v1.1.0` / Preprint v2)

| File | Size | SHA-256 | Purpose |
| :--- | :---: | --- | :--- |
| `paper/main.tex` | `61 KB` | `2c886d289ea2d73f003e0e12ddca80a37968cb162bcd31253363b7073e0baf96` | Self-contained LaTeX manuscript (v2 wording & citation revision) |
| `paper/main.pdf` | `493 KB` | `0696dc3459ba77e99689c40dafac0bbe9eddd5b4a00745b2f07436e990d1d6f5` | Compiled 14-page A4 preprint (`0` errors, `0` warnings, `0` overfull boxes) |
| `verify_all.py` | `44 KB` | `bd6b26bf08be0be71aface17f9a769531caf25d5e378643f4eedf0272995eda3` | Self-contained zero-float Python/SymPy verifier (unchanged from `v1.0.0`; ~10s) |
| `README.md` | `6.2 KB` | `52aa9640fca7845a27386a2ae3f942a91d26b668bca3f3f24f17755d3b352178` | Repository overview, archival links, and quick-start replay instructions |
| `LICENSE` | `1.1 KB` | `071e34b6ea28f660b7524f67573dbcfe3821e549108a39b357fad3170db483e5` | MIT License (unchanged from `v1.0.0`) |
| `CITATION.cff` | `827 B` | `4e90c6a300fb0be3aa524d9d7086dc12f0920ab03390af2a61d09f46c30f7959` | Software/preprint citation metadata (`version: 1.1.0`, Concept DOI) |
| `.zenodo.json` | `1.9 KB` | `4ac573c46b7a70bb4bbbe3ea2afd5d88e17c5f45c6b90687113f31836e121cc8` | Zenodo archive metadata (`version: 1.1.0`, `publication_date: 2026-12-15`) |
| `SHA256SUMS.txt` | `550 B` | See manifest | SHA-256 checksums for all tracked release artifacts (`7/7 OK`) |

---

## 2. Summary of v2 (`v1.1.0`) Revisions

No theorems, proofs, matrices, or exact rational certificates changed from `v1.0.0` (`verify_all.py` is byte-for-byte unchanged). Four wording and citation refinements were applied in response to review feedback on `jpbruneton/open_quantum_problems#120`:

1. **Theorem 2(1) vs. vom Ende et al. Sec. 3.3:** Replaced `"resolving the open question"` across the abstract, introduction, summary, `README.md`, and `.zenodo.json` with the exact proved one-directional statement: answering the remark of vom Ende, Khatri, and Denisov in the forward direction ($F(\Phi)\ge 0 \implies \Phi$ is decomposable and $k$-positive, so the test can never certify an indecomposable map).
2. **Lee's upper bound $M_{\mathrm{PPT}}^{\mathbb{C}}(4,4)\le 3$:** Removed `"sharp"` from the introduction so it accurately states that $M_{\mathrm{PPT}}^{\mathbb{C}}(4,4)\le 3$ is the known upper bound (whether $3$ is attained over $\mathbb{C}$ is the open problem itself), while noting that over $\mathbb{R}$ Theorem 1 attains Schmidt number $3$ ($M_{\mathrm{PPT}}^{\mathbb{R}}(4,4)\ge 3$).
3. **Priority claims:** Replaced `"had remained open"` and unqualified `"the first ..."` claims in the introduction and discussion with `"to our knowledge"` and neutral factual phrasing.
4. **vom Ende, Khatri, and Denisov citation (`arXiv:2508.21348v2`):** Updated citation key (`vomEnde2025`) and bibliographic record everywhere to *Open Syst. Inf. Dyn.* **32**(4), 2550015 (2025), `doi:10.1142/S1230161225500155`, `arXiv:2508.21348v2` (v2 dated 26 November 2025).

---

## 3. Step-by-Step Publication Checklist (`v1.1.0` / Preprint v2)

### Step 1 — Push Update to `xccElephant/real-ppt-schmidt-dps` & Tag `v1.1.0`
1. Sync the 7 tracked files (`paper/main.tex`, `paper/main.pdf`, `verify_all.py`, `README.md`, `LICENSE`, `CITATION.cff`, `.zenodo.json`, plus `SHA256SUMS.txt`) onto `main` of `https://github.com/xccElephant/real-ppt-schmidt-dps`.
2. Commit with author `Chucheng Xiang <xcc2020@mail.ustc.edu.cn>`, push `main`, tag `v1.1.0`, and publish GitHub Release `v1.1.0` with `paper/main.pdf` attached as `real-ppt-schmidt-dps-preprint.pdf`.

### Step 2 — Publish New Version on CERN Zenodo (under Concept DOI `10.5281/zenodo.25101117`)
1. Open the existing record `https://zenodo.org/records/25101118` and select **New version**.
2. Upload the updated `paper/main.pdf` and `real-ppt-schmidt-dps-1.1.0.zip`.
3. Update metadata from `.zenodo.json` (`version: 1.1.0`, `publication_date: 2026-12-15`, updated description, no affiliation) and publish to mint the v2 Version DOI under Concept DOI `10.5281/zenodo.25101117`.

### Step 3 — Submit v2 Update to aiXiv (`aiXiv:2612.03864`)
1. Upload the updated `paper/main.tex` and `paper/main.pdf` as `v2` of `https://aixiv.online/abs/2612.03864`.
2. Note in the v2 comment that theorems, proofs, and exact rational certificates are unchanged (`verify_all.py` identical) and that wording and bibliographic refinements were incorporated following community review.

---

## 4. Pre-Release Verification & Hygiene Audit Log (`v1.1.0`)

- [x] **SHA-256 integrity**: `sha256sum -c SHA256SUMS.txt` (`7/7 OK`).
- [x] **Zero-float exact rational replay**: `python3 -I verify_all.py` passed 100% end-to-end in `10.15s` (zero floating-point operations, zero external numerical libraries).
- [x] **LaTeX build & visual inspection**: `pdflatex` compiled cleanly to 14-page A4 `paper/main.pdf` with `0` errors, `0` warnings, `0` undefined citations/references, `0` overfull/underfull `\hbox`es; modified pages visually inspected via `pdftoppm`.
- [x] **Recursive hygiene audit**: `0` forbidden matches across all release files, `pdftotext paper/main.pdf`, and `pdfinfo`.
