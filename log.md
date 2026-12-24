# Verification Log — PC-005486

## Revision 1 (archived 16-run audit)
- Deterministically compressed 21 source artifacts (`problem.json`, `solve.cpp`, `smoke_rhf.json`, `smoke_uhf.json`, `smoke_bcs.json`, `results_0.json`–`results_15.json`) into `data/` using `gzip -9 -n` (`mtime=0`) and recorded SHA-256 digests and byte sizes in `data/manifest.json`.
- Verified Hirsch HS identity (`max_err = 0.000e+00`), $4\times 4$ noninteracting closed-shell check (`-1.500000`), and exact $N_s=4, N_p=2$ Fock-space BCS Wick contractions ($\le 3.33\times 10^{-16}$).
- Audited all 16 production CP-AFQMC runs across 8 geometries and verified 6 literature references.

## Revision 2 (exact QR-stabilized BCS back-propagation, fixed BP windows, exact `D_long` error bars)
- Audited `data/solve.cpp.gz` and identified two BP issues: (1) BCS BP skipped at line 915 (`if (ts.is_paired || w.bp_count < n_bp) return;`), and (2) `w.bp_up_start`/`w.bp_dn_start` only updated when `w.bp_count == 0` (lines 1123–1126), freezing the start determinant at $t=0$ in all archived UHF runs (explaining `D_bp[0] = 3.2445 ± 2.0234` in `results_6.json.gz` and `143×–1538×` blown-up endpoint errors).
- Derived and implemented exact QR-stabilized Bogoliubov particle-hole back-propagation (`U <- B_dn^-1 U, V <- B_up^T V`, block matrix `W = [[U, phi_d], [phi_u^T V, 0]]`), fixed non-overlapping `n_bp`-step BP window resets, added exact block-level `D_long_mix_err` and `D_long_bp_err`, and accelerated with BLAS/LAPACK (`solve_bcs_bp.cpp.gz`).
- Verified the Bogoliubov-QR `W`-block formulas to $\le 3.33\times 10^{-16}$ against direct non-symmetric $\tilde{F} = B_\uparrow^T F B_\downarrow$ (pure stdlib in `verify.py`) and to $\le 2.76\times 10^{-13}$ against 50-digit `mpmath` at `n_bp = 40` on $4\times 4$.
- Ran the full matched `16×8` quartet (`torus/cylinder × BCS/UHF`, `n_bp = 40`, `U/t = 8, t'/t = -0.25, delta = 1/8, dtau = 0.05, N_w = 512, eq = 400, wall = 1440 s` each, `bp_skip = 0`, `bp_tr_err_max ≤ 7.23e-8`), archived alongside the 21 untouched original files (`26` total in `data/manifest.json`).
- Confirmed >100× collapse of BCS `D_long_bp` (torus: `0.155518 → +0.001261 ± 8.51e-4`; cylinder: `0.146019 → +0.000146 ± 3.83e-4`), vanishing BC shift in `D_long_bp` (`-0.001114 ± 0.000933`), and convergence of `docc_bp` across all 4 runs to `[0.03634, 0.03744]`.
- Added rigorous Cauchy–Schwarz upper bounds `σ_CS(D_long)` for all 16 archived runs (and verified `σ_exact ≤ σ_CS` on all 8 estimators of the new quartet).
- Updated `verify.py` (26/26 manifest, 16/16 fail-closed tamper tests) and confirmed byte-identical output across two consecutive runs of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`.
