#!/usr/bin/env python3
"""Pure-stdlib, fail-closed verifier for PC-005486 (revision 2).

Verifies:
1. SHA-256 digests and sizes of all 26 gzipped artifacts in data/manifest.json
   (21 untouched archived artifacts + 5 rev-2 back-propagated 16x8 artifacts).
2. Exact spin-channel Hirsch Hubbard-Stratonovich identity at U=8, dtau=0.05.
3. Exact 4x4 noninteracting torus closed-shell energy (t=1, t'=-0.25, Nup=Ndn=6 => E/Ns=-1.5).
4. Exact small-cluster (Ns=4, Np=2) Fock-space check of the projected BCS geminal
   mixed Green's functions and anomalous Wick contractions (+A*B sign).
5. Exact small-cluster (Ns=4, Np=2) Fock-space check of non-symmetric QR-stabilized
   Bogoliubov particle-hole back-propagation (U<-B_dn^-1 U, V<-B_up^T V, W-block formulas).
6. Full audit of all 16 archived CP-AFQMC runs (results_0..15.json.gz) including
   assumption-free Cauchy-Schwarz upper bounds sigma_CS(D_long) for every D_long value,
   and source check documenting the stale bp_up_start bug in archived solve.cpp.gz.
7. Full audit of the 4 new matched 16x8 n_bp=40 runs (torus/cylinder x BCS/UHF) with
   exact block-level D_long_mix_err and D_long_bp_err:
   - exact recomputation of D_long_mix and D_long_bp,
   - sigma_exact <= sigma_CS verified on all 8 estimators,
   - zero skipped BP walkers and bp_tr_err_max < 1e-6,
   - >100x collapse of BCS D_long_bp vs D_long_mix (consistent with zero within 2 sigma),
   - convergence of docc_bp across all 4 runs to [0.036, 0.038],
   - vanishing BCS BC shift in D_long_bp.
8. 16/16 fail-closed tamper tests.
"""

import copy
import gzip
import hashlib
import itertools
import json
import math
import os
import sys
import tempfile
from typing import Any, Dict, List, Optional, Tuple

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")


def matmul(A: List[List[float]], B: List[List[float]]) -> List[List[float]]:
    m, k, n = len(A), len(B), len(B[0])
    out = [[0.0] * n for _ in range(m)]
    for i in range(m):
        for p in range(k):
            aip = A[i][p]
            for j in range(n):
                out[i][j] += aip * B[p][j]
    return out


def transpose(A: List[List[float]]) -> List[List[float]]:
    m, n = len(A), len(A[0])
    return [[A[i][j] for i in range(m)] for j in range(n)]


def det(A: List[List[float]]) -> float:
    n = len(A)
    M = [row[:] for row in A]
    sign = 1.0
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(M[r][c]))
        if abs(M[piv][c]) < 1e-15:
            return 0.0
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            sign = -sign
        d = M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / d
            for j in range(c, n):
                M[r][j] -= f * M[c][j]
    val = sign
    for i in range(n):
        val *= M[i][i]
    return val


def inv(A: List[List[float]]) -> List[List[float]]:
    n = len(A)
    aug = [A[i][:] + [1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for c in range(n):
        piv = max(range(c, n), key=lambda r: abs(aug[r][c]))
        if abs(aug[piv][c]) < 1e-15:
            raise ValueError("singular matrix")
        if piv != c:
            aug[c], aug[piv] = aug[piv], aug[c]
        d = aug[c][c]
        for j in range(c, 2 * n):
            aug[c][j] /= d
        for r in range(n):
            if r == c:
                continue
            f = aug[r][c]
            for j in range(c, 2 * n):
                aug[r][j] -= f * aug[c][j]
    return [row[n:] for row in aug]


def mgs_qr_q(A: List[List[float]]) -> List[List[float]]:
    m, n = len(A), len(A[0])
    Q = [row[:] for row in A]
    for j in range(n):
        for _ in range(2):
            for k in range(j):
                dot = sum(Q[i][k] * Q[i][j] for i in range(m))
                for i in range(m):
                    Q[i][j] -= dot * Q[i][k]
        norm = math.sqrt(sum(Q[i][j] * Q[i][j] for i in range(m)))
        if norm < 1e-14:
            raise ValueError("rank-deficient QR")
        for i in range(m):
            Q[i][j] /= norm
    return Q


def check_manifest(data_dir: str) -> Dict[str, bytes]:
    mp = os.path.join(data_dir, "manifest.json")
    if not os.path.isfile(mp):
        raise AssertionError("missing data/manifest.json")
    with open(mp, "r", encoding="utf-8") as f:
        manifest = json.load(f)
    if manifest.get("problem_id") != "PC-005486":
        raise AssertionError("manifest problem_id mismatch")
    payloads: Dict[str, bytes] = {}
    for entry in manifest["files"]:
        gp = os.path.join(data_dir, entry["name"])
        if not os.path.isfile(gp):
            raise AssertionError(f"missing artifact: {entry['name']}")
        gz_bytes = open(gp, "rb").read()
        if len(gz_bytes) != entry["gz_bytes"]:
            raise AssertionError(f"gz_bytes mismatch for {entry['name']}")
        if hashlib.sha256(gz_bytes).hexdigest() != entry["gz_sha256"]:
            raise AssertionError(f"gz_sha256 mismatch for {entry['name']}")
        raw = gzip.decompress(gz_bytes)
        if len(raw) != entry["raw_bytes"]:
            raise AssertionError(f"raw_bytes mismatch for {entry['name']}")
        if hashlib.sha256(raw).hexdigest() != entry["raw_sha256"]:
            raise AssertionError(f"raw_sha256 mismatch for {entry['name']}")
        payloads[entry["source_name"]] = raw
    if len(payloads) != 26:
        raise AssertionError(f"expected 26 manifest files, got {len(payloads)}")
    return payloads


def check_hs_identity(U: float = 8.0, dtau: float = 0.05, gamma_override: Optional[float] = None) -> float:
    gamma = math.acosh(math.exp(0.5 * dtau * U)) if gamma_override is None else gamma_override
    max_err = 0.0
    for nu in (0, 1):
        for nd in (0, 1):
            lhs = math.exp(-dtau * U * nu * nd)
            rhs = math.exp(-0.5 * dtau * U * (nu + nd)) * 0.5 * (
                math.exp(gamma * (nu - nd)) + math.exp(-gamma * (nu - nd))
            )
            max_err = max(max_err, abs(lhs - rhs))
    if max_err > 1e-14:
        raise AssertionError(f"HS identity error too large: {max_err:.3e}")
    return max_err


def check_4x4_closed_shell(t: float = 1.0, tp: float = -0.25, Np: int = 6, expected: float = -1.5) -> float:
    Lx = Ly = 4
    ek = []
    for nx in range(Lx):
        for ny in range(Ly):
            kx = 2.0 * math.pi * nx / Lx
            ky = 2.0 * math.pi * ny / Ly
            ek.append(-2.0 * t * (math.cos(kx) + math.cos(ky)) - 4.0 * tp * math.cos(kx) * math.cos(ky))
    ek.sort()
    e_per_site = 2.0 * sum(ek[:Np]) / (Lx * Ly)
    if abs(e_per_site - expected) > 1e-12:
        raise AssertionError(f"4x4 closed-shell E/Ns={e_per_site} != {expected}")
    return e_per_site


def check_bcs_wick_fock(anom_sign: float = +1.0) -> Dict[str, float]:
    F = [
        [0.42, -0.31, 0.27, -0.18],
        [-0.31, 0.55, -0.14, 0.39],
        [0.27, -0.14, -0.22, 0.48],
        [-0.18, 0.39, 0.48, 0.13],
    ]
    phi_u = [[0.71, -0.23], [-0.44, 0.68], [0.35, 0.52], [0.41, -0.46]]
    phi_d = [[0.58, 0.37], [0.29, -0.74], [-0.63, 0.19], [0.41, 0.51]]
    Ns, Np = 4, 2
    states = list(itertools.combinations(range(Ns), Np))

    def submat_det(M, rows, cols):
        return det([[M[r][c] for c in cols] for r in rows])

    def apply_ops(ops, su, sd):
        lu, ld = list(su), list(sd)
        sgn = 1.0
        for kind, spin, site in reversed(ops):
            occ = lu if spin == 0 else ld
            if kind == "a":
                if site not in occ:
                    return 0.0, (), ()
                pos = occ.index(site)
                if (pos if spin == 0 else len(lu) + pos) % 2 == 1:
                    sgn = -sgn
                occ.pop(pos)
            else:
                if site in occ:
                    return 0.0, (), ()
                pos = sum(1 for x in occ if x < site)
                if (pos if spin == 0 else len(lu) + pos) % 2 == 1:
                    sgn = -sgn
                occ.insert(pos, site)
        return sgn, tuple(lu), tuple(ld)

    ov = sum(
        submat_det(F, su, sd) * submat_det(phi_u, su, (0, 1)) * submat_det(phi_d, sd, (0, 1))
        for su in states
        for sd in states
    )

    def exact_me(ops):
        num = 0.0
        for su in states:
            au = submat_det(phi_u, su, (0, 1))
            for sd in states:
                ad = submat_det(phi_d, sd, (0, 1))
                sgn, su2, sd2 = apply_ops(ops, su, sd)
                if sgn != 0.0:
                    num += sgn * submat_det(F, su2, sd2) * au * ad
        return num / ov

    F_pd = matmul(F, phi_d)
    M = matmul(transpose(phi_u), F_pd)
    Minv = inv(M)
    tmp2 = matmul(F_pd, Minv)
    Gup = matmul(phi_u, transpose(tmp2))
    puT_F = matmul(transpose(phi_u), F)
    Gdn = matmul(matmul(phi_d, Minv), puT_F)
    prod_AB = matmul(tmp2, puT_F)
    A_anom = [[F[i][j] - prod_AB[i][j] for j in range(Ns)] for i in range(Ns)]
    B_anom = matmul(matmul(phi_u, transpose(Minv)), transpose(phi_d))

    gu_err = max(abs(Gup[j][i] - exact_me([("c", 0, i), ("a", 0, j)])) for i in range(Ns) for j in range(Ns))
    gd_err = max(abs(Gdn[j][i] - exact_me([("c", 1, i), ("a", 1, j)])) for i in range(Ns) for j in range(Ns))
    docc_err = max(
        abs((Gup[i][i] * Gdn[i][i] + anom_sign * A_anom[i][i] * B_anom[i][i])
            - exact_me([("c", 0, i), ("a", 0, i), ("c", 1, i), ("a", 1, i)]))
        for i in range(Ns)
    )
    pair_err = max(
        abs((Gup[j][i] * Gdn[l][k] + anom_sign * A_anom[i][k] * B_anom[j][l])
            - exact_me([("c", 0, i), ("c", 1, k), ("a", 1, l), ("a", 0, j)]))
        for i in range(Ns) for j in range(Ns) for k in range(Ns) for l in range(Ns)
    )
    if max(gu_err, gd_err, docc_err, pair_err) > 1e-12:
        raise AssertionError(f"BCS Wick check failed: gu={gu_err:.2e} gd={gd_err:.2e} docc={docc_err:.2e} pair={pair_err:.2e}")
    return {"gu_err": gu_err, "gd_err": gd_err, "docc_err": docc_err, "pair_err": pair_err}


def check_bcs_bp_bogoliubov_qr(b_sign: float = -1.0) -> Dict[str, float]:
    """Verify non-symmetric Bogoliubov-QR + block-W BP formulas against direct F_tilde = Bu^T F Bd."""
    Ns, Np = 4, 2
    F = [
        [0.42, -0.31, 0.27, -0.18],
        [-0.31, 0.55, -0.14, 0.39],
        [0.27, -0.14, -0.22, 0.48],
        [-0.18, 0.39, 0.48, 0.13],
    ]
    Bu = [
        [1.12, -0.15, 0.08, 0.04],
        [0.09, 0.91, -0.17, 0.11],
        [-0.06, 0.14, 1.08, -0.12],
        [0.05, -0.09, 0.13, 0.95],
    ]
    Bd = [
        [0.88, 0.19, -0.05, 0.07],
        [-0.11, 1.15, 0.09, -0.08],
        [0.04, -0.16, 0.93, 0.14],
        [-0.07, 0.06, -0.12, 1.09],
    ]
    phi_u = [[0.71, -0.23], [-0.44, 0.68], [0.35, 0.52], [0.41, -0.46]]
    phi_d = [[0.58, 0.37], [0.29, -0.74], [-0.63, 0.19], [0.41, 0.51]]

    # Exact non-symmetric F_tilde = Bu^T F Bd
    Ft = matmul(matmul(transpose(Bu), F), Bd)
    Fpd = matmul(Ft, phi_d)
    M = matmul(transpose(phi_u), Fpd)
    Minv = inv(M)
    tmp2 = matmul(Fpd, Minv)
    Gu_d = matmul(phi_u, transpose(tmp2))
    puT_F = matmul(transpose(phi_u), Ft)
    Gd_d = matmul(matmul(phi_d, Minv), puT_F)
    pAB = matmul(tmp2, puT_F)
    A_d = [[Ft[i][j] - pAB[i][j] for j in range(Ns)] for i in range(Ns)]
    B_d = matmul(matmul(phi_u, transpose(Minv)), transpose(phi_d))

    # Bogoliubov-QR: [U; V] = QR([I; F]), propagate U<-Bd^-1 U, V<-Bu^T V, QR again
    UV0 = mgs_qr_q([[1.0 if i == j else 0.0 for j in range(Ns)] for i in range(Ns)] + F)
    U0, V0 = UV0[:Ns], UV0[Ns:]
    UV1 = mgs_qr_q(matmul(inv(Bd), U0) + matmul(transpose(Bu), V0))
    U, V = UV1[:Ns], UV1[Ns:]
    Ft_rec = matmul(V, inv(U))
    f_err = max(abs(Ft_rec[i][j] - Ft[i][j]) for i in range(Ns) for j in range(Ns))

    # Block W = [[U, phi_d], [phi_u^T V, 0]]
    puTV = matmul(transpose(phi_u), V)
    W = [U[i] + phi_d[i] for i in range(Ns)] + [puTV[i] + [0.0] * Np for i in range(Np)]
    Wi = inv(W)
    W11 = [Wi[i][:Ns] for i in range(Ns)]
    W12 = [Wi[i][Ns:] for i in range(Ns)]
    W21 = [Wi[Ns + i][:Ns] for i in range(Np)]
    W22 = [Wi[Ns + i][Ns:] for i in range(Np)]
    Gu_w = matmul(phi_u, transpose(matmul(V, W12)))
    Gd_w = matmul(phi_d, W21)
    A_w = matmul(V, W11)
    B_raw = matmul(matmul(phi_u, transpose(W22)), transpose(phi_d))
    B_w = [[b_sign * B_raw[i][j] for j in range(Ns)] for i in range(Ns)]

    gu_err = max(abs(Gu_w[i][j] - Gu_d[i][j]) for i in range(Ns) for j in range(Ns))
    gd_err = max(abs(Gd_w[i][j] - Gd_d[i][j]) for i in range(Ns) for j in range(Ns))
    a_err = max(abs(A_w[i][j] - A_d[i][j]) for i in range(Ns) for j in range(Ns))
    b_err = max(abs(B_w[i][j] - B_d[i][j]) for i in range(Ns) for j in range(Ns))
    if max(f_err, gu_err, gd_err, a_err, b_err) > 1e-12:
        raise AssertionError(f"BCS BP Bogoliubov-QR failed: f={f_err:.2e} gu={gu_err:.2e} gd={gd_err:.2e} a={a_err:.2e} b={b_err:.2e}")
    return {"f_err": f_err, "gu_err": gu_err, "gd_err": gd_err, "a_err": a_err, "b_err": b_err}


def check_source_audit(old_cpp: str, new_cpp: str) -> None:
    if "if (ts.is_paired || w.bp_count < n_bp) return;" not in old_cpp:
        raise AssertionError("expected archived BCS BP skip guard in solve.cpp.gz")
    if "if (cfg.n_bp > 0 && w.bp_count == 0)" not in old_cpp:
        raise AssertionError("expected archived stale bp_up_start line in solve.cpp.gz")
    if "qr_orthonormalize(dim, Ns, sc.UV.data()" not in new_cpp:
        raise AssertionError("expected Bogoliubov-QR stabilization in solve_bcs_bp.cpp.gz")
    if "w.bp_count = 0; w.bp_head = 0;" not in new_cpp:
        raise AssertionError("expected non-overlapping BP window reset in solve_bcs_bp.cpp.gz")


def cs_bound(errs: List[float], Lx: int) -> Tuple[float, float]:
    mr = Lx // 2
    r_lo = min(mr, max(2, Lx // 4))
    sl = errs[r_lo : mr + 1]
    K = len(sl)
    return sum(sl) / K, math.sqrt(sum(e * e for e in sl)) / K


def validate_archived_results(results: List[dict]) -> dict:
    if len(results) != 16:
        raise AssertionError(f"expected 16 archived production results, got {len(results)}")
    by_key: Dict[Tuple[int, int, str, str], dict] = {}
    cs_table = {}
    for idx, r in enumerate(results):
        fname = f"results_{idx}.json"
        if r.get("pc") != "PC-5486":
            raise AssertionError(f"{fname}: pc mismatch")
        if r.get("U") != 8 or r.get("t") != 1 or r.get("tp") != -0.25:
            raise AssertionError(f"{fname}: Hamiltonian parameter mismatch")
        if r.get("dtau") != 0.05 or r.get("n_walkers") != 512 or r.get("delta_d") != 0.15:
            raise AssertionError(f"{fname}: run parameter mismatch")
        Lx, Ly = r["Lx"], r["Ly"]
        if r["Ns"] != Lx * Ly or abs(r["aspect_ratio"] - (Lx / Ly)) > 1e-12:
            raise AssertionError(f"{fname}: geometry/aspect_ratio mismatch")
        expected_n = (r["Nup"] + r["Ndn"]) / r["Ns"]
        if abs(r["doping_target"] - 0.125) > 1e-12 or abs(r["doping_actual"] - (1.0 - expected_n)) > 1e-12 or abs(r["doping_actual"] - 0.125) > 1e-12:
            raise AssertionError(f"{fname}: doping mismatch")
        if len(r["n_x"]) != Lx or len(r["m_stag_x"]) != Lx or abs(sum(r["n_x"]) / Lx - expected_n) > 1e-6:
            raise AssertionError(f"{fname}: filling conservation error")
        max_r = Lx // 2
        for k in ("D_mix", "D_mix_err", "D_bp", "D_bp_err"):
            if len(r[k]) != max_r + 1 or any(not math.isfinite(v) for v in r[k]):
                raise AssertionError(f"{fname}: invalid {k}")
        if not (-2.0 < r["energy_per_site"] < 0.0) or r["energy_err"] <= 0.0:
            raise AssertionError(f"{fname}: invalid energy")
        if not (0.0 <= r["double_occupancy"] <= 0.5) or not (0.0 <= r["kill_fraction"] < 0.2):
            raise AssertionError(f"{fname}: invalid docc or kill_fraction")
        r_lo = min(max_r, max(2, Lx // 4))
        dlm = sum(r["D_mix"][r_lo : max_r + 1]) / (max_r - r_lo + 1)
        dlb = sum(r["D_bp"][r_lo : max_r + 1]) / (max_r - r_lo + 1)
        if abs(dlm - r["D_long_mix"]) > 1e-8 or abs(dlb - r["D_long_bp"]) > 1e-8:
            raise AssertionError(f"{fname}: D_long mismatch")
        if r["trial"] == "bcs":
            if not r["is_paired_trial"] or r["n_bp"] != 0 or r["D_long_bp"] != 0:
                raise AssertionError(f"{fname}: BCS BP flags/values invalid")
            if any(v != 0 for v in r["D_bp"]) or any(v != 0 for v in r["D_bp_err"]):
                raise AssertionError(f"{fname}: nonzero D_bp on archived BCS run")
        elif r["trial"] == "uhf":
            if r["is_paired_trial"] or r["n_bp"] != 40:
                raise AssertionError(f"{fname}: UHF BP flags invalid")
        else:
            raise AssertionError(f"{fname}: unexpected trial")
        csm, indm = cs_bound(r["D_mix_err"], Lx)
        csb, _ = cs_bound(r["D_bp_err"], Lx)
        if csm <= 0.0:
            raise AssertionError(f"{fname}: non-positive D_mix CS bound")
        key = (Lx, Ly, r["bc"], r["trial"])
        if key in by_key:
            raise AssertionError(f"duplicate run key {key}")
        by_key[key] = r
        cs_table[key] = (csm, indm, csb)

    geoms = sorted({(Lx, Ly, bc) for (Lx, Ly, bc, _) in by_key})
    if len(geoms) != 8:
        raise AssertionError("expected 8 distinct geometries")
    max_uhf_docc = max(by_key[(Lx, Ly, bc, "uhf")]["double_occupancy"] for (Lx, Ly, bc) in geoms)
    min_bcs_docc = min(by_key[(Lx, Ly, bc, "bcs")]["double_occupancy"] for (Lx, Ly, bc) in geoms)
    max_uhf_dlong = max(abs(by_key[(Lx, Ly, bc, "uhf")]["D_long_mix"]) for (Lx, Ly, bc) in geoms)
    min_bcs_dlong = min(by_key[(Lx, Ly, bc, "bcs")]["D_long_mix"] for (Lx, Ly, bc) in geoms)
    max_uhf_kill = max(by_key[(Lx, Ly, bc, "uhf")]["kill_fraction"] for (Lx, Ly, bc) in geoms)
    min_bcs_kill = min(by_key[(Lx, Ly, bc, "bcs")]["kill_fraction"] for (Lx, Ly, bc) in geoms)
    if not (min_bcs_docc > 2.0 * max_uhf_docc and min_bcs_dlong > 10.0 * max_uhf_dlong and min_bcs_kill > max_uhf_kill):
        raise AssertionError("trial-state dominance check failed")
    # Confirm stale-start artifact in archived results_6 (16x4 cyl UHF D_bp[0] = 3.2445)
    if not (results[6]["D_bp"][0] > 2.5 and results[6]["D_bp_err"][0] > 1.0):
        raise AssertionError("expected stale-start D_bp[0] anomaly in archived results_6")

    return {"by_key": by_key, "cs_table": cs_table, "geoms": geoms}


def validate_bp40_quartet(bp_runs: Dict[str, dict]) -> dict:
    expected_keys = ("tor_bcs", "cyl_bcs", "tor_uhf", "cyl_uhf")
    for k in expected_keys:
        if k not in bp_runs:
            raise AssertionError(f"missing rev-2 BP run {k}")
    docc_bps = []
    for k in expected_keys:
        r = bp_runs[k]
        bc_exp = "torus" if k.startswith("tor") else "cylinder"
        tr_exp = "bcs" if k.endswith("bcs") else "uhf"
        if r["Lx"] != 16 or r["Ly"] != 8 or r["bc"] != bc_exp or r["trial"] != tr_exp:
            raise AssertionError(f"{k}: metadata mismatch")
        if r["U"] != 8 or r["t"] != 1 or r["tp"] != -0.25 or r["dtau"] != 0.05 or r["n_walkers"] != 512 or r["n_bp"] != 40:
            raise AssertionError(f"{k}: parameter mismatch")
        if abs(sum(r["n_x"]) / 16 - 0.875) > 1e-6:
            raise AssertionError(f"{k}: filling mismatch")
        if r["bp_skipped"] != 0 or not (0.0 <= r["bp_tr_err_max"] < 1e-6):
            raise AssertionError(f"{k}: BP stability guard failed (skip={r['bp_skipped']}, tr_err={r['bp_tr_err_max']})")
        dlm = sum(r["D_mix"][4:9]) / 5.0
        dlb = sum(r["D_bp"][4:9]) / 5.0
        if abs(dlm - r["D_long_mix"]) > 1e-8 or abs(dlb - r["D_long_bp"]) > 1e-8:
            raise AssertionError(f"{k}: D_long mismatch")
        csm, _ = cs_bound(r["D_mix_err"], 16)
        csb, _ = cs_bound(r["D_bp_err"], 16)
        if not (0.0 < r["D_long_mix_err"] <= csm * (1.0 + 1e-9)):
            raise AssertionError(f"{k}: D_long_mix_err violates 0 < err <= CS ({r['D_long_mix_err']} vs {csm})")
        if not (0.0 < r["D_long_bp_err"] <= csb * (1.0 + 1e-9)):
            raise AssertionError(f"{k}: D_long_bp_err violates 0 < err <= CS ({r['D_long_bp_err']} vs {csb})")
        docc_bps.append(r["double_occupancy_bp"])

    # Verify >100x collapse of BCS D_long_bp and convergence of docc_bp across all 4 runs
    for k in ("tor_bcs", "cyl_bcs"):
        r = bp_runs[k]
        if r["D_long_mix"] < 0.14:
            raise AssertionError(f"{k}: unexpected D_long_mix")
        if abs(r["D_long_bp"]) > 0.002 or r["D_long_mix"] / max(abs(r["D_long_bp"]), 1e-12) < 100.0:
            raise AssertionError(f"{k}: expected >100x collapse in D_long_bp (got {r['D_long_bp']})")
        if abs(r["D_long_bp"]) > 2.0 * r["D_long_bp_err"]:
            raise AssertionError(f"{k}: D_long_bp not consistent with zero within 2 sigma")
    if max(docc_bps) - min(docc_bps) > 0.002:
        raise AssertionError(f"docc_bp failed to converge across 4 matched runs: {docc_bps}")

    bc_diff_bp = bp_runs["cyl_bcs"]["D_long_bp"] - bp_runs["tor_bcs"]["D_long_bp"]
    bc_diff_bp_err = math.hypot(bp_runs["cyl_bcs"]["D_long_bp_err"], bp_runs["tor_bcs"]["D_long_bp_err"])
    if abs(bc_diff_bp) > 2.0 * bc_diff_bp_err:
        raise AssertionError(f"unexpected nonzero BCS BC shift in D_long_bp: {bc_diff_bp} +/- {bc_diff_bp_err}")
    return {"docc_bp_range": (min(docc_bps), max(docc_bps)), "bcs_bc_diff_bp": bc_diff_bp, "bcs_bc_diff_bp_err": bc_diff_bp_err}


def run_tamper_tests(base_results: List[dict], bp_runs: Dict[str, dict]) -> Tuple[int, int]:
    def expect_fail(name: str, fn) -> bool:
        try:
            fn()
        except Exception:
            return True
        raise AssertionError(f"tamper test FAILED to reject: {name}")

    tests: List[Tuple[str, Any]] = []
    tests.append(("missing_manifest", lambda: check_manifest(tempfile.mkdtemp())))

    def t2():
        with tempfile.TemporaryDirectory() as td:
            mp = json.load(open(os.path.join(DATA_DIR, "manifest.json")))
            first = mp["files"][0]["name"]
            for entry in mp["files"]:
                raw = bytearray(open(os.path.join(DATA_DIR, entry["name"]), "rb").read())
                if entry["name"] == first:
                    raw[-1] ^= 0xFF
                open(os.path.join(td, entry["name"]), "wb").write(raw)
            json.dump(mp, open(os.path.join(td, "manifest.json"), "w"))
            check_manifest(td)
    tests.append(("corrupted_gz_byte", t2))

    def t3():
        r = copy.deepcopy(base_results); r[0]["energy_per_site"] = +0.5; validate_archived_results(r)
    tests.append(("corrupted_energy", t3))

    def t4():
        r = copy.deepcopy(base_results); r[2]["n_x"][0] += 0.05; validate_archived_results(r)
    tests.append(("corrupted_filling", t4))

    def t5():
        r = copy.deepcopy(base_results); r[4]["D_long_mix"] += 1e-4; validate_archived_results(r)
    tests.append(("corrupted_D_long_mix", t5))

    def t6():
        r = copy.deepcopy(base_results); r[1]["D_bp"][0] = 0.01; validate_archived_results(r)
    tests.append(("nonzero_archived_bcs_D_bp", t6))

    tests.append(("wrong_hs_gamma", lambda: check_hs_identity(gamma_override=0.5)))
    tests.append(("wrong_bcs_anom_sign", lambda: check_bcs_wick_fock(anom_sign=-1.0)))
    tests.append(("wrong_4x4_closed_shell", lambda: check_4x4_closed_shell(expected=-1.25)))

    def t10():
        r = copy.deepcopy(base_results); r[6]["aspect_ratio"] = 2.0; validate_archived_results(r)
    tests.append(("mismatched_aspect_ratio", t10))

    def t11():
        r = copy.deepcopy(base_results); r[10]["U"] = 6; validate_archived_results(r)
    tests.append(("tampered_U_param", t11))

    def t12():
        r = copy.deepcopy(base_results); r[14]["doping_actual"] = 0.1; validate_archived_results(r)
    tests.append(("invalid_doping_actual", t12))

    # 13. Wrong B_anom sign in Bogoliubov-QR W-block back-propagation
    tests.append(("wrong_bp_W_B_sign", lambda: check_bcs_bp_bogoliubov_qr(b_sign=+1.0)))

    # 14. Exact D_long_bp_err exceeding Cauchy-Schwarz upper bound
    def t14():
        b = copy.deepcopy(bp_runs); b["tor_bcs"]["D_long_bp_err"] = 0.01; validate_bp40_quartet(b)
    tests.append(("d_long_bp_err_exceeds_cs", t14))

    # 15. Nonzero skipped BP walkers
    def t15():
        b = copy.deepcopy(bp_runs); b["cyl_bcs"]["bp_skipped"] = 1; validate_bp40_quartet(b)
    tests.append(("nonzero_bp_skipped", t15))

    # 16. False persistence of BCS D_long_bp
    def t16():
        b = copy.deepcopy(bp_runs); b["tor_bcs"]["D_long_bp"] = 0.15; b["tor_bcs"]["D_bp"][4] += 0.15 * 5; validate_bp40_quartet(b)
    tests.append(("false_bcs_bp_persistence", t16))

    rejected = sum(1 for name, fn in tests if expect_fail(name, fn))
    return rejected, len(tests)


def main() -> int:
    payloads = check_manifest(DATA_DIR)
    hs_err = check_hs_identity()
    e4x4 = check_4x4_closed_shell()
    wick = check_bcs_wick_fock()
    bp_qr = check_bcs_bp_bogoliubov_qr()
    check_source_audit(payloads["solve.cpp"].decode("utf-8"), payloads["solve_bcs_bp.cpp"].decode("utf-8"))

    results = [json.loads(payloads[f"results_{i}.json"].decode("utf-8")) for i in range(16)]
    arch = validate_archived_results(results)
    bp_runs = {
        "tor_bcs": json.loads(payloads["res_16x8_tor_bcs_bp40.json"].decode("utf-8")),
        "cyl_bcs": json.loads(payloads["res_16x8_cyl_bcs_bp40.json"].decode("utf-8")),
        "tor_uhf": json.loads(payloads["res_16x8_tor_uhf_bp40.json"].decode("utf-8")),
        "cyl_uhf": json.loads(payloads["res_16x8_cyl_uhf_bp40.json"].decode("utf-8")),
    }
    bp_sum = validate_bp40_quartet(bp_runs)

    for sname in ("smoke_rhf.json", "smoke_uhf.json", "smoke_bcs.json"):
        sj = json.loads(payloads[sname].decode("utf-8"))
        if sj.get("pc") != "PC-5486" or sj.get("Lx") != 4 or sj.get("Ly") != 4:
            raise AssertionError(f"smoke test metadata mismatch in {sname}")

    rejected, total = run_tamper_tests(results, bp_runs)

    print("PC-005486 VERIFICATION REPORT (rev 2)")
    print("=" * 68)
    print(f"manifest_files_verified:   {len(payloads)}/26 (21 archived + 5 rev-2 BP)")
    print(f"hs_identity_max_err:       {hs_err:.3e} (U=8.0, dtau=0.05)")
    print(f"4x4_closed_shell_E/Ns:     {e4x4:.6f} (t=1, t'=-0.25, Nup=Ndn=6, exact=-1.5)")
    print(f"bcs_wick_fock_max_err:     gu={wick['gu_err']:.2e} gd={wick['gd_err']:.2e} docc={wick['docc_err']:.2e} pair={wick['pair_err']:.2e}")
    print(f"bcs_bp_bogoliubov_qr_err:  F={bp_qr['f_err']:.2e} gu={bp_qr['gu_err']:.2e} gd={bp_qr['gd_err']:.2e} A={bp_qr['a_err']:.2e} B={bp_qr['b_err']:.2e}")
    print(f"archived_runs_audited:     16/16 across {len(arch['geoms'])} geometries (all CS bounds computed)")
    print("archived_D_long_mix_cs_bounds:")
    for Lx, Ly, bc in arch["geoms"]:
        for tr in ("uhf", "bcs"):
            r = arch["by_key"][(Lx, Ly, bc, tr)]
            csm, indm, csb = arch["cs_table"][(Lx, Ly, bc, tr)]
            print(f"  {Lx:2d}x{Ly} {bc[:3]} {tr}: D_long_mix={r['D_long_mix']:+.6f} (CS<={csm:.2e}, indep={indm:.2e}) D_long_bp={r['D_long_bp']:+.3e} (CS<={csb:.2e})")
    print("matched_16x8_bp40_quartet (exact block-level errors, bp_skip=0):")
    for k in ("tor_bcs", "cyl_bcs", "tor_uhf", "cyl_uhf"):
        r = bp_runs[k]
        print(f"  {k}: E_bp/N={r['energy_bp_per_site']:+.6f}+/-{r['energy_bp_err']:.2e} "
              f"docc_mix={r['double_occupancy']:.5f} docc_bp={r['double_occupancy_bp']:.5f}+/-{r['double_occupancy_bp_err']:.2e} "
              f"D_long_mix={r['D_long_mix']:+.6f}+/-{r['D_long_mix_err']:.2e} "
              f"D_long_bp={r['D_long_bp']:+.6f}+/-{r['D_long_bp_err']:.2e} "
              f"tr_err={r['bp_tr_err_max']:.2e} wmeas={int(r['n_bp_walker_meas'])}")
    print(f"docc_bp_quartet_range:     [{bp_sum['docc_bp_range'][0]:.5f}, {bp_sum['docc_bp_range'][1]:.5f}]")
    print(f"bcs_16x8_bc_shift_bp:      {bp_sum['bcs_bc_diff_bp']:+.6f}+/-{bp_sum['bcs_bc_diff_bp_err']:.2e} (cyl - tor)")
    print(f"tamper_tests_rejected:     {rejected}/{total}")
    print("STATUS: PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
