#!/usr/bin/env python3
"""
Standalone zero-dependency exact verifier for the rank-53 ternary integer
bilinear decomposition of 5x5 Upper-Triangular x Skew+Diag matrix multiplication (uw-555).

Checks:
  1. Exact 3D integer tensor equality over Z (no modulus) across all 15x15x25 = 5,625
     entries matching Khoruzhii, Gelss, and Pokutta (ISSAC 2026, arXiv:2511.10786 / flip-cpd):
       - u (upper-triangular): A[i,j] independent (+1) for i <= j, A[i,j] = 0 for i > j
       - w (skew+diag):        B[i,i] independent (+1), B[i,j] = -B[j,i] for i != j
       - uw-555: C = A*B (general 5x5 output)
  2. Strict ternary coefficient membership ({-1, 0, +1}) and metadata consistency.
  3. 128 random large-integer structured matrix product cross-checks.
  4. Fail-closed mutation control (single-entry sign flip must fail).
"""

from __future__ import annotations

import copy
import json
import random
from pathlib import Path


def sym_pack(i: int, j: int, n: int) -> int:
    if i > j:
        i, j = j, i
    return (i * (2 * n - i - 1)) // 2 + j


def entry_map_u(r: int, c: int, n: int) -> tuple[int, int]:
    if r <= c:
        return sym_pack(r, c, n), 1
    return -1, 0


def entry_map_w(r: int, c: int, n: int) -> tuple[int, int]:
    return sym_pack(r, c, n), (1 if r <= c else -1)


def build_uw5_tensor() -> list[list[list[int]]]:
    n = 5
    pdim = 15
    T = [[[0] * 25 for _ in range(pdim)] for _ in range(pdim)]
    for i in range(n):
        for k in range(n):
            gamma = i * n + k
            for j in range(n):
                a, sa = entry_map_u(i, j, n)
                b, sb = entry_map_w(j, k, n)
                if a >= 0 and b >= 0:
                    T[a][b][gamma] += sa * sb
    return T


def make_u5(params: list[int]) -> list[list[int]]:
    n = 5
    M = [[0] * n for _ in range(n)]
    for r in range(n):
        for c in range(n):
            idx, sgn = entry_map_u(r, c, n)
            if idx >= 0:
                M[r][c] = sgn * params[idx]
    for r in range(n):
        for c in range(r):
            assert M[r][c] == 0
    return M


def make_w5(params: list[int]) -> list[list[int]]:
    n = 5
    M = [[0] * n for _ in range(n)]
    for r in range(n):
        for c in range(n):
            idx, sgn = entry_map_w(r, c, n)
            M[r][c] = sgn * params[idx]
    for r in range(n):
        for c in range(n):
            if r != c:
                assert M[r][c] == -M[c][r]
    return M


def verify_witness_dict(data: dict, check_meta: bool = True) -> tuple[bool, str]:
    if data["op"] != "uw" or int(data["n"]) != 5 or data["dims"] != [15, 15, 25]:
        return False, "Unexpected format metadata"
    d0, d1, d2 = 15, 15, 25
    U, V, W = data["U"], data["V"], data["W"]
    R = len(U)
    if len(V) != R or len(W) != R:
        return False, "Factor length mismatch"
    if check_meta and int(data["rank"]) != R:
        return False, f"Declared rank {data['rank']} != {R}"

    nnz_u = nnz_v = nnz_w = 0
    max_abs = 0
    T_got = [[[0] * d2 for _ in range(d1)] for _ in range(d0)]
    for r in range(R):
        if len(U[r]) != d0 or len(V[r]) != d1 or len(W[r]) != d2:
            return False, f"Row dimension mismatch on term {r}"
        u_nz = [(a, int(x)) for a, x in enumerate(U[r]) if x]
        v_nz = [(b, int(x)) for b, x in enumerate(V[r]) if x]
        w_nz = [(c, int(x)) for c, x in enumerate(W[r]) if x]
        if not u_nz or not v_nz or not w_nz:
            return False, f"Zero factor on term {r}"
        nnz_u += len(u_nz)
        nnz_v += len(v_nz)
        nnz_w += len(w_nz)
        for lst in (u_nz, v_nz, w_nz):
            for _, val in lst:
                max_abs = max(max_abs, abs(val))
                if val not in (-1, 1):
                    return False, f"Non-ternary coefficient {val} on term {r}"
        for a, ua in u_nz:
            for b, vb in v_nz:
                uv = ua * vb
                row = T_got[a][b]
                for c, wc in w_nz:
                    row[c] += uv * wc

    if check_meta:
        if max_abs != int(data["max_abs_coeff"]) or max_abs != 1:
            return False, f"max_abs_coeff mismatch: {max_abs}"
        if nnz_u + nnz_v + nnz_w != int(data["nnz_total"]):
            return False, f"nnz_total mismatch: {nnz_u + nnz_v + nnz_w}"
        add_u = sum(max(0, sum(1 for x in row if x) - 1) for row in U)
        add_v = sum(max(0, sum(1 for x in row if x) - 1) for row in V)
        add_w = sum(max(0, sum(1 for r in range(R) if W[r][c]) - 1) for c in range(d2))
        if add_u + add_v + add_w != int(data["naive_additions"]):
            return False, f"naive_additions mismatch: {add_u + add_v + add_w}"

    if T_got != build_uw5_tensor():
        return False, "Exact 3D Z tensor mismatch for uw-555"

    rng = random.Random(20261215)
    for _ in range(128):
        pa = [rng.randint(-10**6, 10**6) for _ in range(15)]
        pb = [rng.randint(-10**6, 10**6) for _ in range(15)]
        A = make_u5(pa)
        B = make_w5(pb)
        out = [0] * 25
        for u_r, v_r, w_r in zip(U, V, W):
            p = sum(a * x for a, x in zip(u_r, pa) if a) * sum(b * y for b, y in zip(v_r, pb) if b)
            if p:
                for c, wc in enumerate(w_r):
                    if wc:
                        out[c] += p * wc
        for i in range(5):
            for k in range(5):
                if out[i * 5 + k] != sum(A[i][j] * B[j][k] for j in range(5)):
                    return False, "Random A*B check failed"

    return True, (
        f"EXACT Z PASS | uw-555 (15x15x25) | rank={R} | "
        f"coeffs in {{-1,0,+1}} | nnz={nnz_u+nnz_v+nnz_w} | naive_adds={data['naive_additions']}"
    )


def main() -> int:
    path = Path(__file__).resolve().parent / "tensors" / "uw_555_r53_zt.json"
    data = json.loads(path.read_text())
    ok, msg = verify_witness_dict(data, check_meta=True)
    print(f"[{'PASS' if ok else 'FAIL'}] {path.name}: {msg}")
    if not ok:
        return 1

    mut = copy.deepcopy(data)
    for c, val in enumerate(mut["W"][0]):
        if val != 0:
            mut["W"][0][c] = -val
            break
    mok, _ = verify_witness_dict(mut, check_meta=False)
    if mok:
        print(f"[FAIL] {path.name}: Mutation control unexpectedly passed!")
        return 1
    print(f"[PASS] {path.name}: Mutation control PASS (single-entry sign flip rejected)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
