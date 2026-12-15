# Record Rank-65 Ternary Integer Bilinear Decomposition for $5 \times 5$ Skew+Diag Matrix Multiplication (`ww-555`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25244627.svg)](https://doi.org/10.5281/zenodo.25244627)

This release provides an explicit, exact, division-free bilinear decomposition of **rank 65** with strictly ternary integer coefficients $\{-1, 0, +1\}$ (valid universally over $\mathbb{Z}$, $\mathbb{Q}$, $\mathbb{R}$, $\mathbb{C}$, and every commutative ring) for the `ww-555` structured matrix multiplication tensor ($5 \times 5$ Skew+Diag $\times$ Skew+Diag $\to$ general $5 \times 5$ output, dimensions $15 \times 15 \times 25$).

This improves upon **both** the exact integer ($\mathbb{Z}$) and rational ($\mathbb{Q}$) rank-**68** upper bounds published by Khoruzhii, Gelß, and Pokutta (ISSAC 2026, `arXiv:2511.10786`, `khoruzhii/flip-cpd`), reducing rank by **`-3`** while also reducing `max|coeff|` from **`4` to `1`** and unoptimized naive additions from **`602` to `432`** (`-170`).

---

## Like-for-Like Comparison Against ISSAC 2026 (`khoruzhii/flip-cpd`)

The tensor definition matches `khoruzhii/flip-cpd/scripts/generator.py` identically (`w`: independent diagonal entries with sign `+1`, off-diagonal skew-symmetric $A_{ij} = -A_{ji}$ for $i \neq j$; general $5 \times 5$ output).

| Format | Dims | This Release ($\mathbb{Z}_T$, `{-1,0,+1}`) | Prior ISSAC 2026 $\mathbb{Z}$ Record | Prior ISSAC 2026 $\mathbb{Q}$ Record | Delta vs. Prior Best ($\mathbb{Z}$ & $\mathbb{Q}$) |
| :--- | :---: | :--- | :--- | :--- | :--- |
| **`ww-555`** | `15×15×25` | **Rank 65**, `max\|c\|=1`, `432` naive adds, `587` nnz *(direct bilinear; recursive block count not enforced)* | **Rank 68**, `max\|c\|=4`, `602` naive adds (`ww-555-rank68-rec-0-1-0-z.txt`) | **Rank 68** (`ww-555-rank68-rec-0-2-0-q.txt`) | **`-3` rank** (beats both $\mathbb{Z}$ & $\mathbb{Q}$), **`-170` naive adds**, **`max\|c\|`: 4 → 1** *(unconstrained `rec`)* |

### Scope and Caveats
- **Upper bound only (not proven minimal):** This witness establishes $R_{\mathbb{Z}}(\text{ww-555}) \le 65$ (and hence $R_{\mathbb{Q}}(\text{ww-555}) \le 65$, $R_{\mathbb{R}}(\text{ww-555}) \le 65$) with strictly ternary coefficients $\{-1, 0, +1\}$. Tighter decompositions may exist.
- **Direct tensor rank vs. recursive-call selection (`rec`):** Reference filenames in `khoruzhii/flip-cpd` track recursive block counts (`rec-0-1-0` / `rec-0-2-0`) for nested asymptotic $\gamma$-factor selection. This release targets direct bilinear tensor rank and ternary coefficients without enforcing recursive-block structure; no claim is made regarding nested recursive $\gamma$-factors.

---

## Independent Verification

```bash
sha256sum -c SHA256SUMS
python3 verify_structured_mm.py
```

The standalone zero-dependency verifier confirms:
1. Exact 3D integer tensor equality over $\mathbb{Z}$ (no modulus) across all $15 \times 15 \times 25 = 5{,}625$ entries.
2. Strict membership of every factor entry in $\{-1, 0, +1\}$ and exact consistency of `rank`, `nnz_total`, and `naive_additions`.
3. 128 random large-integer $5 \times 5$ Skew+Diag matrix products checked directly against standard matrix multiplication.
4. Fail-closed mutation control: flipping a single nonzero sign in `W[0]` causes verification to fail.

---

## References

1. K. Khoruzhii, P. Gelß, and S. Pokutta, ISSAC 2026 / `arXiv:2511.10786` (2025). Repository: `https://github.com/khoruzhii/flip-cpd`.

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-15T15:23:57Z`
- **Strongest Prior Published Record Checked:** K. Khoruzhii, P. Gelß, and S. Pokutta, 'Faster Algorithms for Structured Matrix Multiplication , ISSAC '26 (pp. 227-236) / arXiv:2511.10786, https://github.com/khoruzhii/flip-cpd: rank 68 over Z (ww-555-rank68-rec-0-1-0-z.txt, max|coeff|=4, 602 naive additions) and rank 68 over Q (ww-555-rank68-rec-0-2-0-q.txt) for ww-555 (15x15x25).
- **Live External Sources Checked:**
  - https://arxiv.org/abs/2511.10786 (K. Khoruzhii, P. Gelß, and S. Pokutta, 'Faster Algorithms for Structured Matrix Multiplication , ISSAC '26, pp. 227-236, 2026 / arXiv:2511.10786)
  - https://github.com/khoruzhii/flip-cpd (Official companion repository for ISSAC 2026 structured matrix multiplication schemes and scripts/generator.py)
  - https://fmm.univ-lille.fr/ (A. Sedoglavic, Collection of Fast Matrix Multiplication Algorithms, Université de Lille)
  - https://eprint.iacr.org/ (Cryptology ePrint Archive — searched for skew-symmetric matrix multiplication rank/bilinear decompositions)
  - https://github.com/usnistgov/Circuits and https://github.com/Swapnil-jain/gf2m-circuits (Public cryptographic circuit benchmark repositories checked for completeness)
  - J.-G. Dumas, C. Pernet, and A. Sedoglavic, 'On fast multiplication of a matrix by its transpose' (2020) and A. Fawzi et al., 'Discovering faster matrix multiplication algorithms with reinforcement learning' (AlphaTensor, Nature 2022)
<!-- VERIFYHASH_PRIOR_ART_END -->
