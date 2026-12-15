#!/usr/bin/env python3
"""Standalone zero-dependency verifier for Release #287 F_3 bilinear tensors.

Verifies for every tensor in tensors/index.json:
  1. SHA-256 digest and metadata consistency (rank, dims, nnz, symmetry counts).
  2. Exact modulus factorization over F_3 (including irreducibility of quadratic factors).
  3. All entries lie in {0, 1, 2} and no rank-1 term has an all-zero factor.
  4. Exact bilinear tensor contraction over F_3 across ALL d^3 basis coordinates:
         sum_{r=0}^{R-1} U[r][i] * V[r][j] * W[r][k] == [x^k](x^(i+j) mod M(x))  (mod 3)
  5. Direct polynomial multiplication cross-check on 256 deterministic pseudorandom input pairs.
  6. Fail-closed mutation control: perturbing the last nonzero entry of W (and of U)
     must fail exact tensor contraction.
"""
import hashlib
import json
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def poly_mul_f3(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    res[i + j] = (res[i + j] + x * y) % 3
    return res


def poly_mod_f3(a, m):
    a = list(a)
    d = len(m) - 1
    while len(a) > d:
        c = a.pop() % 3
        if c:
            for i in range(d):
                a[len(a) - d + i] = (a[len(a) - d + i] - c * m[i]) % 3
    while len(a) < d:
        a.append(0)
    return [x % 3 for x in a]


def poly_pow_f3(base, e):
    res = [1]
    for _ in range(e):
        res = poly_mul_f3(res, base)
    return res


def is_irred_quad_f3(q):
    if len(q) != 3 or q[2] != 1:
        return False
    # A quadratic over F_3 is irreducible iff it has no root in {0, 1, 2}.
    return all((q[0] + q[1] * x + q[2] * x * x) % 3 != 0 for x in (0, 1, 2))


def verify_moduli_factorizations(entries_by_id):
    q0 = [1, 0, 1]  # x^2 + 1
    q1 = [2, 1, 1]  # x^2 + x + 2
    q2 = [2, 2, 1]  # x^2 + 2x + 2
    for q in (q0, q1, q2):
        if not is_irred_quad_f3(q):
            raise AssertionError(f"Quadratic {q} is not irreducible over F_3")

    l_m1 = [2, 1]  # x - 1
    l_p1 = [1, 1]  # x + 1

    expected = {
        "c6_neg_f3_r14": poly_pow_f3(q0, 3),
        "f9_t2_f3_r8": poly_pow_f3(q0, 2),
        "c12_f3_r24": poly_mul_f3(poly_mul_f3(poly_pow_f3(l_m1, 3), poly_pow_f3(l_p1, 3)), poly_pow_f3(q0, 3)),
        "c12_neg_f3_r28": poly_mul_f3(poly_pow_f3(q1, 3), poly_pow_f3(q2, 3)),
        "c24_f3_r52": poly_mul_f3(
            poly_mul_f3(poly_pow_f3(l_m1, 3), poly_pow_f3(l_p1, 3)),
            poly_mul_f3(poly_pow_f3(q0, 3), poly_mul_f3(poly_pow_f3(q1, 3), poly_pow_f3(q2, 3))),
        ),
        "f3_x4p1_sq_r16": poly_mul_f3(poly_pow_f3(q1, 2), poly_pow_f3(q2, 2)),
        "f3_x8m1_sq_r30": poly_mul_f3(
            poly_mul_f3(poly_pow_f3(l_m1, 2), poly_pow_f3(l_p1, 2)),
            poly_mul_f3(poly_pow_f3(q0, 2), poly_mul_f3(poly_pow_f3(q1, 2), poly_pow_f3(q2, 2))),
        ),
    }
    for tid, exp_mod in expected.items():
        got = entries_by_id[tid]["modulus_coeffs_low_to_high"]
        if got != exp_mod:
            raise AssertionError(f"{tid}: modulus mismatch {got} != {exp_mod}")


def check_contraction(mod_poly, U, V, W):
    N = len(mod_poly) - 1
    R = len(U)
    rems = []
    for deg in range(2 * N - 1):
        xd = [0] * (deg + 1)
        xd[deg] = 1
        rems.append(poly_mod_f3(xd, mod_poly))

    for i in range(N):
        nz_u = [(r, U[r][i]) for r in range(R) if U[r][i]]
        for j in range(N):
            target = rems[i + j]
            acc = [0] * N
            for r, u_ri in nz_u:
                v_rj = V[r][j]
                if not v_rj:
                    continue
                uv = (u_ri * v_rj) % 3
                wr = W[r]
                for k in range(N):
                    if wr[k]:
                        acc[k] = (acc[k] + uv * wr[k]) % 3
            if acc != target:
                return False
    return True


def check_random_evaluations(mod_poly, U, V, W, count=256, seed=287):
    rng = random.Random(seed)
    N = len(mod_poly) - 1
    R = len(U)
    for _ in range(count):
        a = [rng.randrange(3) for _ in range(N)]
        b = [rng.randrange(3) for _ in range(N)]
        ref = poly_mod_f3(poly_mul_f3(a, b), mod_poly)
        out = [0] * N
        for r in range(R):
            ua = sum(U[r][i] * a[i] for i in range(N)) % 3
            if not ua:
                continue
            vb = sum(V[r][j] * b[j] for j in range(N)) % 3
            if not vb:
                continue
            prod = (ua * vb) % 3
            wr = W[r]
            for k in range(N):
                if wr[k]:
                    out[k] = (out[k] + prod * wr[k]) % 3
        if out != ref:
            return False
    return True


def check_mutation_fails(mod_poly, U, V, W):
    # Perturb the last nonzero entry of W
    W_mut = [list(row) for row in W]
    mutated_w = False
    for r in range(len(W_mut) - 1, -1, -1):
        for k in range(len(W_mut[r]) - 1, -1, -1):
            if W_mut[r][k] != 0:
                W_mut[r][k] = (W_mut[r][k] + 1) % 3
                mutated_w = True
                break
        if mutated_w:
            break
    if not mutated_w or check_contraction(mod_poly, U, V, W_mut):
        return False

    # Perturb the last nonzero entry of U
    U_mut = [list(row) for row in U]
    mutated_u = False
    for r in range(len(U_mut) - 1, -1, -1):
        for i in range(len(U_mut[r]) - 1, -1, -1):
            if U_mut[r][i] != 0:
                U_mut[r][i] = (U_mut[r][i] + 1) % 3
                mutated_u = True
                break
        if mutated_u:
            break
    if not mutated_u or check_contraction(mod_poly, U_mut, V, W):
        return False

    return True


def main():
    index_path = ROOT / "tensors" / "index.json"
    idx = json.loads(index_path.read_text())
    entries = idx["tensors"]
    if len(entries) != idx["count"]:
        raise AssertionError("index.json count mismatch")

    entries_by_id = {e["id"]: e for e in entries}
    verify_moduli_factorizations(entries_by_id)

    for e in entries:
        fpath = ROOT / e["file"]
        raw = fpath.read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        if sha != e["sha256"]:
            raise AssertionError(f"{e['id']}: SHA-256 mismatch")

        d = json.loads(raw.decode("utf-8"))
        if d["field_characteristic"] != 3:
            raise AssertionError(f"{e['id']}: expected characteristic 3")

        mod_poly = d["modulus_coeffs_low_to_high"]
        N = d["dimension"]
        R = d["rank"]
        U, V, W = d["U"], d["V"], d["W"]

        if len(mod_poly) != N + 1 or mod_poly[-1] != 1:
            raise AssertionError(f"{e['id']}: invalid monic modulus")
        if R != e["rank"] or N != e["dimension"]:
            raise AssertionError(f"{e['id']}: index metadata mismatch")
        if len(U) != R or len(V) != R or len(W) != R:
            raise AssertionError(f"{e['id']}: U/V/W row count != R")

        for name, M in (("U", U), ("V", V), ("W", W)):
            for r, row in enumerate(M):
                if len(row) != N:
                    raise AssertionError(f"{e['id']}: {name}[{r}] length != {N}")
                if any(x not in (0, 1, 2) for x in row):
                    raise AssertionError(f"{e['id']}: {name}[{r}] entry outside F_3")
                if not any(row):
                    raise AssertionError(f"{e['id']}: degenerate all-zero factor {name}[{r}]")

        nnz_u = sum(1 for row in U for x in row if x)
        nnz_v = sum(1 for row in V for x in row if x)
        nnz_w = sum(1 for row in W for x in row if x)
        sym_terms = sum(1 for u, v in zip(U, V) if u == v)
        if (nnz_u, nnz_v, nnz_w, nnz_u + nnz_v + nnz_w, sym_terms) != (
            e["nnz_U"], e["nnz_V"], e["nnz_W"], e["nnz_total"], e["symmetric_terms"]
        ):
            raise AssertionError(f"{e['id']}: nnz or symmetry count mismatch")

        if not check_contraction(mod_poly, U, V, W):
            raise AssertionError(f"{e['id']}: exact d^3 tensor contraction FAILED")
        if not check_random_evaluations(mod_poly, U, V, W, count=256):
            raise AssertionError(f"{e['id']}: random polynomial evaluation cross-check FAILED")
        if not check_mutation_fails(mod_poly, U, V, W):
            raise AssertionError(f"{e['id']}: fail-closed mutation control FAILED")

        print(
            f"[PASS] {e['id']:16s} | d={N:2d} ({N**3:5d} coords) | R={R:2d} "
            f"(prior={e['prior_upper_bound']:2d}, delta={e['delta_vs_prior']:+d}, LB={e['lower_bound']:2d}) | "
            f"nnz={e['nnz_total']:4d} | mutation=CAUGHT"
        )

    print(f"ALL {len(entries)} F_3 BILINEAR TENSORS VERIFIED EXACTLY (d^3 contraction + 256 random pairs + fail-closed mutation).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
