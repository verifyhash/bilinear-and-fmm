# Bilinear Rank-14 Multiplication in $\mathbb{F}_3[x]/(x^6 + 1) \cong \mathbb{F}_9[t]/(t^3)$ and Characteristic-3 Jet-Ring Convolutions

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25219402.svg)](https://doi.org/10.5281/zenodo.25219402)

This release provides explicit, independently verifiable bilinear multiplication tensors over $\mathbb{F}_3$ establishing new upper bounds on the bilinear complexity (tensor rank) of characteristic-3 negacyclic convolution modulo $x^6 + 1$ and the associated family of $\mathbb{F}_9$-jet rings and Frobenius-power convolutions.

## Headline Results

1. **New upper bound for negacyclic convolution $C_6^- = \mathbb{F}_3[x]/(x^6 + 1) \cong \mathbb{F}_9[t]/(t^3)$:**
   $$\mathbf{R}_{\mathbb{F}_3}\!\left(\mathbb{F}_3[x]/(x^6 + 1)\right) = \mathbf{R}_{\mathbb{F}_3}\!\left(\mathbb{F}_9[t]/(t^3)\right) \le 14.$$
   In characteristic $3$, the Frobenius identity gives $x^6 + 1 = (x^2 + 1)^3$, making $C_6^-$ a $6$-dimensional local algebra isomorphic to $\mathbb{F}_9[t]/(t^3)$. The previous published upper bound was $15$ (Barbulescu, Detrey, Estibals, and Zimmermann, WAIFI 2012 [2]; compiled in Wang, arXiv:2603.07280v11, Table 7 [1]), matching both the tower-field product $\mathbf{R}_{\mathbb{F}_3}(\mathbb{F}_9) \cdot \mathbf{R}_{\mathbb{F}_9}(\mathbb{F}_9[t]/(t^3)) = 3 \cdot 5 = 15$ and reduction modulo $x^6 + 1$ of a rank-$15$ full degree-$5$ product over $\mathbb{F}_3$. Combined with the known lower bound $12$ (Averbuch, Galil, and Winograd [3]; Bläser [4]), the rank of $C_6^-$ over $\mathbb{F}_3$ is narrowed from $[12, 15]$ to $[12, 14]$.

2. **Rank-$8$ bilinear tensor for $\mathbb{F}_9[t]/(t^2) \cong \mathbb{F}_3[x]/((x^2 + 1)^2)$:**
   $$\mathbf{R}_{\mathbb{F}_3}\!\left(\mathbb{F}_3[x]/((x^2 + 1)^2)\right) = \mathbf{R}_{\mathbb{F}_3}\!\left(\mathbb{F}_9[t]/(t^2)\right) \le 8,$$
   strictly below both the tower-field bound $3 \cdot 3 = 9$ and the full-product bound $\mathbf{R}_{\mathbb{F}_3}(P_4) = 9$ (Alder–Strassen lower bound: $2 \cdot 4 - 1 = 7$ [5]).

3. **Non-symmetry of both core tensors:** Both the rank-$14$ tensor for $\mathbb{F}_9[t]/(t^3)$ and the rank-$8$ tensor for $\mathbb{F}_9[t]/(t^2)$ are strictly non-symmetric ($U \ne V$, with $0$ symmetric rank-$1$ terms), demonstrating that dropping the $U = V$ symmetry restriction yields strictly lower rank than classical symmetric evaluations over $\mathbb{F}_3$.

4. **Characteristic-3 Frobenius-power CRT corollary family:** Over $\mathbb{F}_3$, every irreducible quadratic polynomial is a translate of $x^2 + 1$:
   $$x^2 + x + 2 = (x - 1)^2 + 1, \qquad x^2 + 2x + 2 = (x + 1)^2 + 1.$$
   Consequently, for any modulus $M(x) \in \mathbb{F}_3[x]$ whose coprime factorization contains $s$ third-power quadratic blocks $q_i(x)^3$ (respectively $s$ square quadratic blocks $q_i(x)^2$), substituting the shifted rank-$14$ (respectively rank-$8$) core via the Chinese Remainder Theorem yields an explicit bilinear tensor saving $s$ multiplications relative to the standard rank-$15$ (respectively rank-$9$) block decomposition. We include explicit verified tensors for $C_{12}$, $C_{12}^-$, $C_{24}$, $\mathbb{F}_3[x]/((x^4 + 1)^2)$, and $\mathbb{F}_3[x]/((x^8 - 1)^2)$.

---

## Verified Tensor Summary

All counts below are generated directly from [`tensors/index.json`](tensors/index.json) and independently checked by [`verify_f3_bilinear_tensors.py`](verify_f3_bilinear_tensors.py).

| Tensor ID | $\mathbb{F}_3$-Algebra | $\dim$ | Rank $R$ | Prior UB / Baseline | $\Delta$ | Lower Bound | Sym. Terms | Total `nnz` | SHA-256 (12 hex) |
| :--- | :--- | :---: | :---: | :--- | :---: | :--- | :---: | :---: | :--- |
| `c6_neg_f3_r14` | F_3[x]/(x^6 + 1) $\cong$ F_9[t]/(t^3) | 6 | **14** | 15 ([2], [1] Table 7) | **-1** | 12 ([3], [4]) | 0/14 | 178 | `a6f2ed679c1f` |
| `f9_t2_f3_r8` | F_3[x]/((x^2 + 1)^2) $\cong$ F_9[t]/(t^2) | 4 | **8** | 9 (tower $3\times 3$; $P_4$) | **-1** | 7 ([5]) | 0/8 | 65 | `ce15db7ec227` |
| `c12_f3_r24` | F_3[x]/(x^12 - 1) $\cong$ T_3^2 $\times$ F_9[t]/(t^3) | 12 | **24** | 25 (CRT $5+5+15$) | **-1** | 21 ([5]) | 6/24 | 624 | `67a357b89e91` |
| `c12_neg_f3_r28` | F_3[x]/(x^12 + 1) $\cong$ F_9[t]/(t^3)^2 | 12 | **28** | 30 (CRT $15+15$) | **-2** | 22 ([5]) | 0/28 | 687 | `59db07641a8a` |
| `c24_f3_r52` | F_3[x]/(x^24 - 1) $\cong$ T_3^2 $\times$ F_9[t]/(t^3)^3 | 24 | **52** | 55 (CRT $5+5+3\times 15$) | **-3** | 43 ([5]) | 6/52 | 2622 | `2fac648b1c5e` |
| `f3_x4p1_sq_r16` | F_3[x]/((x^4 + 1)^2) $\cong$ F_9[t]/(t^2)^2 | 8 | **16** | 18 (CRT $9+9$) | **-2** | 14 ([5]) | 0/16 | 271 | `024a5847a993` |
| `f3_x8m1_sq_r30` | F_3[x]/((x^8 - 1)^2) $\cong$ T_2^2 $\times$ F_9[t]/(t^2)^3 | 16 | **30** | 33 (CRT $3+3+3\times 9$) | **-3** | 27 ([5]) | 6/30 | 1033 | `a47ee18a1e71` |

### Notes on Baselines and Lower Bounds

- **Published literature bound (`c6_neg_f3_r14`):** Wang [1, Table 7] lists $\mathbf{R}_{\mathbb{F}_3}(C_6^-) \in [12, 15]$, attributing the upper bound $15$ to Barbulescu, Detrey, Estibals, and Zimmermann [2] and the lower bound $12$ to Averbuch, Galil, and Winograd [3] and Bläser [4].
- **Derived CRT and tower baselines (other rows):** The baselines for `f9_t2_f3_r8` and the five composite rings are explicit algebraic baselines obtained from the known exact ranks $\mathbf{R}_{\mathbb{F}_3}(\mathbb{F}_9) = 3$, $\mathbf{R}_{\mathbb{F}_3}(T_2) = 3$, $\mathbf{R}_{\mathbb{F}_3}(T_3) = 5$, $\mathbf{R}_{\mathbb{F}_3}(P_4) = 9$, and the prior $C_6^-$ upper bound $15$ via the Chinese Remainder Theorem:
  - $x^{12} - 1 = (x - 1)^3 (x + 1)^3 (x^2 + 1)^3 \implies 5 + 5 + 15 = 25 \to 24$.
  - $x^{12} + 1 = (x^2 + x + 2)^3 (x^2 + 2x + 2)^3 \implies 15 + 15 = 30 \to 28$.
  - $x^{24} - 1 = (x - 1)^3 (x + 1)^3 (x^2 + 1)^3 (x^2 + x + 2)^3 (x^2 + 2x + 2)^3 \implies 5 + 5 + 3 \cdot 15 = 55 \to 52$.
  - $(x^4 + 1)^2 = (x^2 + x + 2)^2 (x^2 + 2x + 2)^2 \implies 9 + 9 = 18 \to 16$.
  - $(x^8 - 1)^2 = (x - 1)^2 (x + 1)^2 (x^2 + 1)^2 (x^2 + x + 2)^2 (x^2 + 2x + 2)^2 \implies 3 + 3 + 3 \cdot 9 = 33 \to 30$.
- **Lower bounds:** For an associative $\mathbb{F}_3$-algebra $A$ of dimension $d$ with $t$ maximal ideals, Alder and Strassen [5] prove $\mathbf{R}_{\mathbb{F}_3}(A) \ge 2d - t$. No optimality claim is made for any upper bound above.

---

## Explicit Core Bilinear Tensors over $\mathbb{F}_3$

For any algebra $\mathbb{F}_3[x]/(M(x))$ of dimension $d$, a rank-$R$ bilinear tensor $(U, V, W) \in \mathbb{F}_3^{R \times d} \times \mathbb{F}_3^{R \times d} \times \mathbb{F}_3^{R \times d}$ satisfies the exact structure-constant identity
$$\sum_{r=0}^{R-1} U_{r,i} \, V_{r,j} \, W_{r,k} \equiv [x^k]\bigl(x^{i+j} \bmod M(x)\bigr) \pmod{3} \qquad \forall\, 0 \le i, j, k < d.$$

### 1. $C_6^- = \mathbb{F}_3[x]/(x^6 + 1) \cong \mathbb{F}_9[t]/(t^3)$ — Rank $R = 14$

```text
U (14 x 6 over F_3):
  1 2 1 0 0 1
  1 0 2 0 1 1
  0 1 1 2 1 1
  1 2 2 1 1 0
  1 2 0 0 2 1
  1 1 1 0 1 2
  0 1 0 0 0 2
  1 2 1 2 1 0
  0 1 2 0 0 2
  0 1 1 1 0 0
  1 1 2 0 1 2
  1 2 0 2 2 0
  0 1 0 2 0 2
  1 2 2 1 1 1

V (14 x 6 over F_3):
  1 2 1 2 0 0
  1 2 2 1 1 2
  1 0 2 2 1 2
  1 1 2 2 1 1
  1 2 1 0 0 1
  1 0 1 2 0 0
  1 0 1 0 0 0
  1 1 1 0 1 1
  1 0 2 1 0 0
  1 1 0 2 0 1
  1 1 1 2 0 1
  0 1 2 0 2 2
  0 1 0 2 0 1
  1 0 2 0 1 0

W (14 x 6 over F_3):
  1 0 1 2 0 2
  2 2 2 0 1 2
  1 1 1 0 0 2
  1 2 1 1 1 1
  2 2 0 2 1 0
  1 1 2 2 1 1
  0 1 1 2 1 1
  1 0 2 0 1 0
  0 1 0 2 0 1
  1 2 2 1 1 2
  2 2 1 0 2 1
  1 1 2 0 1 2
  0 0 2 2 2 1
  0 0 0 2 2 2
```

### 2. $\mathbb{F}_3[x]/((x^2 + 1)^2) \cong \mathbb{F}_9[t]/(t^2)$ — Rank $R = 8$

```text
U (8 x 4 over F_3):
  1 2 2 1
  0 1 1 0
  1 0 2 2
  0 0 1 2
  1 1 2 2
  1 0 2 0
  0 1 0 2
  1 2 1 1

V (8 x 4 over F_3):
  0 1 1 1
  1 1 2 2
  0 1 0 2
  1 2 2 1
  1 0 0 1
  1 0 0 0
  0 1 0 1
  1 0 2 0

W (8 x 4 over F_3):
  2 2 1 0
  0 0 2 2
  1 2 2 0
  0 2 2 1
  2 0 1 1
  0 1 2 2
  2 2 0 1
  2 2 0 0
```

---

## Independent Verification

Run the standalone zero-dependency Python 3 verifier from the bundle root:

```bash
sha256sum -c SHA256SUMS
python3 verify_f3_bilinear_tensors.py
```

The verifier independently recomputes every modulus from its irreducible factors over $\mathbb{F}_3$, checks all $d^3$ structure constants of every tensor by exact modular contraction (which proves correctness on all $3^{2d}$ input pairs by bilinearity), cross-checks 256 deterministic pseudorandom polynomial products per tensor, confirms no degenerate zero factors exist, and runs fail-closed mutation tests on both $W$ and $U$.

## References

1. C. Wang, *Automated Lower Bounds for Bilinear Complexity over Finite Fields*, arXiv:2603.07280v11 (2026), Table 7.
2. R. Barbulescu, J. Detrey, N. Estibals, and P. Zimmermann, *Finding optimal formulae for bilinear maps*, in *Arithmetic of Finite Fields (WAIFI 2012)*, LNCS 7369, pp. 168–186, Springer, 2012.
3. A. Averbuch, Z. Galil, and S. Winograd, *Classification of all the minimal bilinear algorithms for computing the coefficients of the product of two polynomials modulo a polynomial, Part I: The algebra $G[u]/\langle Q(u)^l \rangle$, $l > 1$*, Theoretical Computer Science 58(1–3):17–56, 1988.
4. M. Bläser, *A complete characterization of the algebras of minimal bilinear complexity*, SIAM Journal on Computing 34(2):277–298, 2005.
5. A. Alder and V. Strassen, *On the algorithmic complexity of associative algebras*, Theoretical Computer Science 15(2):201–211, 1981.
6. H. Randriambololona, *Bilinear complexity of algebras and the Chudnovsky–Chudnovsky interpolation method*, Journal of Complexity 28(4):489–517, 2012.

## License

MIT License — see [`LICENSE`](LICENSE).

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-15T02:35:07Z`
- **Strongest Prior Published Record Checked:** R_{F_3}(C_6^-) = R_{F_3}(F_3[x]/(x^6+1)) ≤ 15 — Barbulescu, Detrey, Estibals, Zimmermann, "Finding optimal formulae for bilinear maps", WAIFI 2012, LNCS 7369, pp. 168–186 (https://eprint.iacr.org/2012/110), as compiled in C. Wang, arXiv:2603.07280v11, Table 7 (https://arxiv.org/html/2603.07280); matched independently by the tower product R_{F_3}(F_9)·R_{F_9}(F_9[t]/(t^3)) = 3·5 = 15. Lower bound 12 from Averbuch–Galil–Winograd (TCS 58, 1988) and Bläser (SICOMP 34(2), 2005). For F_3[x]/((x^2+1)^2) ≅ F_9[t]/(t^2) the strongest published comparable value is 9 (tower 3·3, two-level Karatsuba); Alder–Strassen gives ≥7. No published explicit gate-level or coefficient-level bilinear tensor for either algebra was found in any venue or benchmark repo.
- **Live External Sources Checked:**
  - https://arxiv.org/html/2603.07280 — C. Wang, 'Automated Lower Bounds for Bilinear Complexity over Finite Fields' (v11 current). Verified the paper exists, has Table 7 on negacyclic products over F_3, and that its verbatim Table 1 row for the F_3 full product P_6 lists prior UB 15 attributed to ref [4] (Barbulescu et al. exhaustive searches), corroborating the README's baseline 15. No entry anywhere ≤14 for the length-6 negacyclic product over F_3.
  - https://link.springer.com/chapter/10.1007/978-3-642-31662-3_12 and https://eprint.iacr.org/2012/110 — R. Barbulescu, J. Detrey, N. Estibals, P. Zimmermann, 'Finding Optimal Formulae for Bilinear Maps', WAIFI 2012, LNCS 7369, pp. 168–186. Confirmed existence, authorship and page range; it exhaustively settles the smallest cyclic/truncated cases over F_2 and F_3 and is the source of the 15 upper bound. No rank-14 negacyclic-6 or rank-8 F_9[t]/(t^2) result found.
  - https://github.com/wcgbg/tensor-rank-lower-bound — public benchmark repo accompanying Wang's paper. Read README and problems/ listing: negacyclic F_3 entries cover only C_9^- (≥19); truncated F_3 only T_8/T_9/T_10; cyclic F_3 only C_9. No N=6 negacyclic row, no F_9[t]/(t^3), F_9[t]/(t^2), (x^2+1)^2 or (x^2+1)^3 entries, and no upper-bound tables at all.
  - https://cacr.uwaterloo.ca/techreports/2013/cacr2013-12.pdf — 'Efficient multiplication in characteristic three fields' (CACR 2013-12). Karatsuba/CRT char-3 schemes; notes prior work achieving 15 multiplications in F_3^m via DFT/CRT. Nothing at 14, and no explicit tensor for F_3[x]/(x^6+1).
  - https://arxiv.org/html/1705.07728v3 — 'Improved method for finding optimal formulae for bilinear maps in a finite field' (follow-up to WAIFI 2012). Extends the family of bilinear maps for which all optimal formulae are computable; surfaced no F_3 negacyclic-6 or (x^2+1)^k result that ties or beats 14 / 8.
  - https://en.wikipedia.org/wiki/Negacyclic_convolution and general Chudnovsky-interpolation literature (Randriambololona, J. Complexity 28(4), 2012; arXiv:1409.3440 F_2/F_3 tensor-rank towers) — checked for jet-ring/multiplicity-interpolation bounds applicable to F_9[t]/(t^l); none give an explicit rank ≤14 for C_6^- or ≤8 for F_9[t]/(t^2).
<!-- VERIFYHASH_PRIOR_ART_END -->
