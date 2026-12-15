# Record Rank-53 Ternary Integer Bilinear Decomposition for $5 \times 5$ Upper-Triangular $\times$ Skew+Diag Matrix Multiplication (`uw-555`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25245261.svg)](https://doi.org/10.5281/zenodo.25245261)

This release provides an explicit, exact, division-free bilinear decomposition of **rank 53** with strictly ternary integer coefficients $\{-1, 0, +1\}$ (valid universally over $\mathbb{Z}$, $\mathbb{Q}$, $\mathbb{R}$, $\mathbb{C}$, and every commutative ring) for the `uw-555` structured matrix multiplication tensor ($5 \times 5$ Upper-Triangular $\times$ Skew+Diag $\to$ general $5 \times 5$ output, dimensions $15 \times 15 \times 25$).

This improves upon **both** the exact integer ($\mathbb{Z}$) and rational ($\mathbb{Q}$) rank-**54** upper bounds published by Khoruzhii, Gelß, and Pokutta (ISSAC 2026, `arXiv:2511.10786`, `khoruzhii/flip-cpd`), reducing bilinear rank by **`-1`** while also eliminating all non-unit coefficients and fractions (`max|coeff|` **`3` → `1`** over $\mathbb{Z}$; denominators up to `20`/`26` → division-free over $\mathbb{Q}$) and reducing unoptimized naive additions from **`385` → `299`** (`-86` vs. prior $\mathbb{Z}$ best, `-159` vs. `458` prior $\mathbb{Q}$ best).

---

## Like-for-Like Comparison Against ISSAC 2026 (`khoruzhii/flip-cpd`)

The tensor definition matches `khoruzhii/flip-cpd/scripts/generator.py` identically (`u`: upper-triangular $A_{ij} = 0$ for $i > j$; `w`: independent diagonal entries with sign `+1`, off-diagonal skew-symmetric $B_{ij} = -B_{ji}$ for $i \neq j$; general $5 \times 5$ output).

| Format | Dims | This Release ($\mathbb{Z}_T$, `{-1,0,+1}`) | Prior ISSAC 2026 $\mathbb{Z}$ Record | Prior ISSAC 2026 $\mathbb{Q}$ Records | Delta vs. Prior Best ($\mathbb{Z}$ & $\mathbb{Q}$) |
| :--- | :---: | :--- | :--- | :--- | :--- |
| **`uw-555`** | `15×15×25` | **Rank 53**, `max\|c\|=1`, `299` naive adds, `430` nnz *(direct bilinear; recursive block count not enforced)* | **Rank 54**, `max\|c\|=3`, `385` naive adds (`uw-555-rank54-rec-0-9-0-z.txt`) | **Rank 54**, `458` naive adds, rationals up to `32`/`20` (`uw-555-rank54-rec-0-13-0-q.txt`); **Rank 54**, `502` naive adds, rationals up to `94`/`26` (`uw-555-rank54-rec-1-12-0-q.txt`) | **`-1` rank** (beats both $\mathbb{Z}$ & $\mathbb{Q}$), **`-86` naive adds vs. $\mathbb{Z}$** (`-159` vs. $\mathbb{Q}$), **`max\|c\|`: 3 → 1** *(unconstrained `rec`)* |

### Scope and Caveats
- **Upper bound only (not proven minimal):** This witness establishes $R_{\mathbb{Z}}(\text{uw-555}) \le 53$ (and hence $R_{\mathbb{Q}}(\text{uw-555}) \le 53$, $R_{\mathbb{R}}(\text{uw-555}) \le 53$) with strictly ternary coefficients $\{-1, 0, +1\}$. Tighter decompositions may exist.
- **Direct tensor rank vs. recursive-call selection (`rec`):** Reference filenames in `khoruzhii/flip-cpd` track recursive block counts (`rec-0-9-0` / `rec-0-13-0` / `rec-1-12-0`) for nested asymptotic $\gamma$-factor selection. This release targets direct bilinear tensor rank and ternary coefficients without enforcing recursive-block structure; no claim is made regarding nested recursive $\gamma$-factors.

---

## Independent Verification

```bash
sha256sum -c SHA256SUMS
python3 verify_uw555.py
```

The standalone zero-dependency verifier confirms:
1. Exact 3D integer tensor equality over $\mathbb{Z}$ (no modulus) across all $15 \times 15 \times 25 = 5{,}625$ entries.
2. Strict membership of every factor entry in $\{-1, 0, +1\}$ and exact consistency of `rank`, `nnz_total`, and `naive_additions`.
3. 128 random large-integer $5 \times 5$ Upper-Triangular $\times$ Skew+Diag matrix products checked directly against standard matrix multiplication.
4. Fail-closed mutation control: flipping a single nonzero sign in `W[0]` causes verification to fail.

---

## References

1. K. Khoruzhii, P. Gelß, and S. Pokutta, ISSAC 2026 / `arXiv:2511.10786` (2025). Repository: `https://github.com/khoruzhii/flip-cpd`.

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-15T15:44:21Z`
- **Strongest Prior Published Record Checked:** K. Khoruzhii, P. Gelß, and S. Pokutta, 'Faster Algorithms for Structured Matrix Multiplication , https://arxiv.org/abs/2511.10786, https://github.com/khoruzhii/flip-cpd): rank 54 for uw-555 over Z (uw-555-rank54-rec-0-9-0-z.txt, max|c|=3, 385 naive additions) and rank 54 over Q (uw-555-rank54-rec-0-13-0-q.txt, 458 naive additions, denominators up to 20; uw-555-rank54-rec-1-12-0-q.txt, 502 naive additions, denominators up to 26). No published scheme with rank <= 53 for uw-555 was found across arXiv, ISSAC, fmm.univ-lille.fr, ePrint, or GitHub.
- **Live External Sources Checked:**
  - K. Khoruzhii, P. Gelß, and S. Pokutta, 'Faster Algorithms for Structured Matrix Multiplication , ISSAC 2026 / arXiv:2511.10786 (https://arxiv.org/abs/2511.10786)
  - khoruzhii/flip-cpd public repository (https://github.com/khoruzhii/flip-cpd)
  - Catalogue of Fast Matrix Multiplication Algorithms, Université de Lille (https://fmm.univ-lille.fr/)
  - J.-G. Dumas, C. Pernet, and A. Sedoglavic, 'On fast multiplication of a matrix by its transpose', ISSAC 2020 / arXiv:2001.04109 (https://arxiv.org/abs/2001.04109)
  - IACR Cryptology ePrint Archive (https://eprint.iacr.org/)
  - NIST Circuits repository (https://github.com/usnistgov/Circuits) and Swapnil-jain/gf2m-circuits (https://github.com/Swapnil-jain/gf2m-circuits)
<!-- VERIFYHASH_PRIOR_ART_END -->
