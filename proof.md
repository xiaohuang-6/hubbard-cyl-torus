# PC-005486: Matched Cylinder and Torus Comparison of $d$-Wave Pairing in the Hole-Doped Square-Lattice $t$-$t'$ Hubbard Model

Partial, machine-verified computational and analytical contribution to Physics Commons problem **`PC-005486`** (*Matched cylinder and torus comparison of d-wave pairing in the hole-doped square-lattice Hubbard model*).

---

## 1. Scope and Summary of Verified Results (Revision 2)

We analyze sixteen archived constrained-path AFQMC runs (`results_0.json.gz`–`results_15.json.gz`, 8 geometries) alongside the archived solver (`solve.cpp.gz`), **and** present a **new matched `16×8` quartet (`torus/cylinder × BCS/UHF`) with exact back-propagation (`n_bp = 40`) and exact block-level statistical error bars** (`solve_bcs_bp.cpp.gz`, `res_16x8_*_bp40.json.gz`) at the canonical benchmark point:

$$U/t = 8, \qquad t'/t = -0.25, \qquad \delta = 1 - \frac{N_\uparrow + N_\downarrow}{N_s} = \frac{1}{8}.$$

**Core verified findings (without overclaiming thermodynamic-limit closure):**

1. **Exactness of the algebraic kernels (including non-symmetric Bogoliubov-QR BCS back-propagation):**
   - Discrete spin-channel Hirsch HS transform: max error `0.000e+00` at $U=8, \Delta\tau=0.05$.
   - Noninteracting $4\times 4$ torus closed-shell check ($N_\uparrow=N_\downarrow=6$): exact $E/N_s = -3/2 = -1.500000$.
   - Projected BCS geminal mixed Green's functions and anomalous generalized Wick contractions (`+A_ik B_jl` sign) verified against exact $N_s=4, N_\uparrow=N_\downarrow=2$ Fock-space enumeration ($\le 3.33\times 10^{-16}$).
   - **New:** QR-stabilized Bogoliubov particle-hole back-propagation (`U <- B_dn^{-1} U, V <- B_up^T V`, block matrix `W = [[U, phi_d], [phi_u^T V, 0]]`) verified against direct non-symmetric $\tilde{F} = B_\uparrow^T F B_\downarrow$ ($\le 3.33\times 10^{-16}$ in `verify.py` and $\le 2.76\times 10^{-13}$ against 50-digit `mpmath` at $n_{\mathrm{bp}} = 40$ on $4\times 4$).
2. **New matched `16×8` back-propagated (`n_bp = 40`) quartet — complete collapse of BCS trial bias:**
   - All four matched runs used identical $U/t = 8, t'/t = -0.25, \delta = 1/8, \Delta\tau = 0.05, N_w = 512, n_{\mathrm{bp}} = 40$, exact non-overlapping BP windows, exact block-level `D_long_mix_err` and `D_long_bp_err`, with **`bp_skip = 0`** and **`bp_tr_err_max ≤ 7.23e-8`** across all walkers:
     - **`16×8` torus BCS** (`100,053` BP walker meas.): `D_long_mix = +0.155518 ± 2.35e-4` $\longrightarrow$ **`D_long_bp = +0.001261 ± 8.51e-4`** (**123× collapse, 1.48σ from 0**); `docc_mix = 0.09699` $\longrightarrow$ **`docc_bp = 0.03660 ± 2.57e-4`**.
     - **`16×8` cylinder BCS** (`105,017` BP walker meas.): `D_long_mix = +0.146019 ± 7.84e-4` $\longrightarrow$ **`D_long_bp = +0.000146 ± 3.83e-4`** (**998× collapse, 0.38σ from 0**); `docc_mix = 0.09649` $\longrightarrow$ **`docc_bp = 0.03687 ± 2.32e-4`**.
     - **`16×8` torus UHF** (`15,821` BP walker meas.): `D_long_mix = -2.06e-6 ± 1.26e-5` $\longrightarrow$ **`D_long_bp = -1.43e-4 ± 7.51e-5`** (1.91σ from 0); `docc_bp = 0.03634 ± 7.41e-4`.
     - **`16×8` cylinder UHF** (`8,161` BP walker meas.): `D_long_mix = +1.46e-5 ± 2.18e-5` $\longrightarrow$ **`D_long_bp = +5.14e-5 ± 2.00e-4`** (0.26σ from 0); `docc_bp = 0.03744 ± 5.69e-4`.
   - The $>2\times$ double-occupancy mismatch (`0.097` vs `0.045`) **completely vanishes** under back-propagation: all four runs converge to **`docc_bp ∈ [0.03634, 0.03744]`** (agreeing within `< 1σ` between BCS and UHF on both BCs!).
   - The apparent `-5.6%` (`-0.00950 ± 0.00082`) boundary-condition shift in BCS `D_long_mix` **vanishes in the pure estimator**: `ΔD_long_bp(cyl − tor) = -0.001114 ± 0.000933` (`1.19σ` from 0).
3. **Complete uncertainty coverage on all 16 archived runs (rigorous Cauchy–Schwarz bounds):**
   - For every archived run (where only per-$r$ `D_mix_err[r]` and `D_bp_err[r]` were stored without cross-$r$ covariances), `verify.py` computes the assumption-free Cauchy–Schwarz upper bound $\sigma_{\mathrm{CS}}(D_{\mathrm{long}}) = \frac{1}{K}\sum_{r=r_{\mathrm{lo}}}^{r_{\max}} \sigma(D(r))$ alongside uncorrelated $\sigma_{\mathrm{indep}}$ (and verifies $\sigma_{\mathrm{exact}} \le \sigma_{\mathrm{CS}}$ on all 8 estimators of the new quartet).
   - Every finite-size trend in archived `D_long_mix` sits far above $\sigma_{\mathrm{CS}}$ — confirming those flat/growing BCS trends are real features of the *mixed* estimator, not statistical noise, while our new `16×8` `n_bp = 40` runs prove that the large BCS `D_long_mix` signal is overwhelmingly trial-state bias rather than intrinsic pairing.
4. **Forensic bug audit of archived `solve.cpp.gz`:**
   - **Missing BCS BP:** Line 915 skipped paired states (`if (ts.is_paired || w.bp_count < n_bp) return;`) and archived BCS runs passed `n_bp = 0`.
   - **Stale `bp_up_start` in archived UHF runs:** Lines 1123–1126 & 1176–1180 only saved `w.bp_up_start` when `w.bp_count == 0`, so after the first 40 steps `bp_up_start` remained frozen at $t=0$ while `bp_fields` kept overwriting — explaining the blown-up archived UHF `D_bp` variance (`D_bp[0] = 3.2445 ± 2.0234` in `results_6.json.gz`, and `143×–1538×` inflated endpoint error bars). Fixing this with non-overlapping BP window resets in `solve_bcs_bp.cpp` shrinks `16×8` UHF `D_long_bp` uncertainty by **38× (torus)** and **88× (cylinder)** with 100× fewer steps!

---

## 2. Hamiltonian, Algorithm, and QR-Stabilized Bogoliubov Back-Propagation

### 2.1 Model Hamiltonian and Observables
On an $L_x \times L_y$ lattice ($N_s = L_x L_y$) with PBC$_y$ and PBC$_x$ (`torus`) or OBC$_x$ (`cylinder`):
$$H = K + U \sum_{i=1}^{N_s} n_{i\uparrow} n_{i\downarrow}, \qquad K = -t \sum_{\langle i,j\rangle,\sigma} c_{i\sigma}^\dagger c_{j\sigma} - t' \sum_{\langle\langle i,j\rangle\rangle,\sigma} c_{i\sigma}^\dagger c_{j\sigma}.$$
The $d_{x^2-y^2}$ singlet pair operator is $\Delta_i = \sum_\delta g_\delta c_{i\uparrow} c_{i+\delta,\downarrow}$ ($g_{\pm\hat{x}} = +1$, $g_{\pm\hat{y}} = -1$), $D(r) = N_{\mathrm{orig}}(r)^{-1}\sum_{x,y}\langle\Delta_{(x,y)}^\dagger \Delta_{(x+r,y)}\rangle$, and $D_{\mathrm{long}}$ averages $D(r)$ over $r \in [r_{\mathrm{lo}}, r_{\max}]$ with $r_{\max} = L_x/2$, $r_{\mathrm{lo}} = \min(r_{\max}, \max(2, L_x/4))$.

### 2.2 Discrete HS Identity and $4\times 4$ Closed-Shell Check
Symmetric Trotter propagation uses the spin-channel Hirsch identity $e^{-\Delta\tau U n_{i\uparrow}n_{i\downarrow}} = e^{-\Delta\tau U(n_{i\uparrow}+n_{i\downarrow})/2}\cdot\frac{1}{2}\sum_{x_i=\pm 1} e^{\gamma x_i(n_{i\uparrow}-n_{i\downarrow})}$ with $\cosh\gamma = e^{\Delta\tau U/2}$ (max error `0.000e+00` at $U=8, \Delta\tau=0.05$). On the $4\times 4$ torus at $t=1, t'=-0.25, U=0, N_\uparrow=N_\downarrow=6$, the lowest 6 energies per spin are $\{-3, -2, -2, -2, -2, -1\}$, giving exact $E/N_s = -3/2 = -1.500000$.

### 2.3 Projected BCS Geminal Mixed Estimators and Exact Back-Propagation
For $|\Psi_T\rangle = \frac{1}{N!}(\sum_{ij} F_{ij} c_{i\uparrow}^\dagger c_{j\downarrow}^\dagger)^N |0\rangle$ with $F = V U^{-1}$ from positive-energy BdG eigenstates ($\Delta_d = 0.15$, on-site nodal lift $\eta = 10^{-2}\Delta_d = 0.0015$), and a walker $|\phi\rangle = |\phi_\uparrow\rangle \otimes |\phi_\downarrow\rangle$, the four-point mixed correlator carries the positive anomalous sign $\langle c_{i\uparrow}^\dagger c_{k\downarrow}^\dagger c_{l\downarrow} c_{j\uparrow}\rangle = G^\uparrow_{ji} G^\downarrow_{lk} + A_{ik} B_{jl}$ (verified to $\le 3.33\times 10^{-16}$ against exact $N_s=4, N_p=2$ Fock-space enumeration).

**Why naive BCS back-propagation fails numerically:** Propagating $\langle\Psi_T| B_{n_{\mathrm{bp}}}\cdots B_1$ transforms $F \mapsto \tilde{F} = B_\uparrow^T F B_\downarrow$ (non-symmetric since $B_\uparrow \ne B_\downarrow$). Because $\mathrm{cond}(F) \approx 2.28\times 10^7$ (from $\eta = 0.0015$) and $\mathrm{cond}(e^{-2K}) \approx 8.89\times 10^6$ on `16×8`, forming $\tilde{F}$ directly at $n_{\mathrm{bp}} = 40$ gives $\mathrm{cond}(\tilde{F}) \approx 2.9\times 10^{20}$ and destroys projector idempotency ($\|G^{\uparrow 2} - G^\uparrow\| \approx 0.21$).

**Exact QR-stabilized Bogoliubov particle-hole back-propagation (`solve_bcs_bp.cpp`):** Writing $\tilde{F} = V U^{-1}$ in terms of the $2N_s \times N_s$ orthonormal BdG frame $\begin{pmatrix} U_0 \\ V_0 \end{pmatrix}$, each slice $B_s = B_{\uparrow,s} \otimes B_{\downarrow,s}$ acts as
$$U \leftarrow B_{\downarrow,s}^{-1} U = e^{+\Delta\tau K/2}\operatorname{diag}(e^{+\gamma x_s})e^{+\Delta\tau K/2} U, \qquad V \leftarrow B_{\uparrow,s}^T V = e^{-\Delta\tau K/2}\operatorname{diag}(e^{+\gamma x_s})e^{-\Delta\tau K/2} V.$$
Orthonormalizing $\begin{pmatrix} U \\ V \end{pmatrix}$ via Householder QR every 5 slices multiplies on the right by $R^{-1}$, which leaves $\tilde{F} = V U^{-1}$ **identically invariant** while maintaining $\mathrm{cond}([U;V]) = 1.000$. Forming the $(N_s + N_\uparrow)\times(N_s + N_\downarrow)$ block matrix
$$W = \begin{pmatrix} U & \phi_{\downarrow 0} \\ \phi_{\uparrow 0}^T V & 0 \end{pmatrix}, \qquad W^{-1} = \begin{pmatrix} W_{11} & W_{12} \\ W_{21} & W_{22} \end{pmatrix},$$
yields (via the Schur complement of $U$, with $M = \phi_{\uparrow 0}^T V U^{-1} \phi_{\downarrow 0}$):
$$G^\uparrow = \phi_{\uparrow 0} (V W_{12})^T, \qquad G^\downarrow = \phi_{\downarrow 0} W_{21}, \qquad A = V W_{11}, \qquad B = -\phi_{\uparrow 0} W_{22}^T \phi_{\downarrow 0}^T.$$
This reproduces exact Fock-space / direct $\tilde{F}$ expectations to $\le 3.33\times 10^{-16}$ (`verify.py`, $N_s=4, N_p=2$), $\le 2.76\times 10^{-13}$ against 50-digit `mpmath` at $n_{\mathrm{bp}} = 40$ ($4\times 4$), and keeps live `bp_tr_err_max ≤ 7.23e-8` with `bp_skip = 0` across all `100,000+` walker measurements on `16×8`.

### 2.4 Rigorous Error Bounds for Archived `D_long`
For any archived run storing per-$r$ block standard errors $\sigma(D(r))$ without cross-$r$ covariances, the exact block standard error of $D_{\mathrm{long}} = K^{-1}\sum_{r=r_{\mathrm{lo}}}^{r_{\max}} D(r)$ satisfies the assumption-free Cauchy–Schwarz (triangle-inequality) upper bound:
$$\sigma_{\mathrm{exact}}(D_{\mathrm{long}}) = \frac{1}{K}\sqrt{\sum_{r,r'} \mathrm{Cov}(D(r), D(r'))} \le \frac{1}{K}\sum_{r=r_{\mathrm{lo}}}^{r_{\max}} \sigma(D(r)) \equiv \sigma_{\mathrm{CS}}(D_{\mathrm{long}}).$$
In the new `solve_bcs_bp.cpp` runs, $\sigma_{\mathrm{exact}}$ is accumulated directly per block (preserving all cross-$r$ covariances), and `verify.py` verifies $0 < \sigma_{\mathrm{exact}} \le \sigma_{\mathrm{CS}}$ on all 8 estimators.

---

## 3. New Matched `16×8` Back-Propagated (`n_bp = 40`) Quartet (`solve_bcs_bp.cpp`)

Parameters: $U/t = 8$, $t'/t = -0.25$, $\delta = 0.125$, $\Delta_d = 0.15$, $\Delta\tau = 0.05$, $N_w = 512$, `n_eq = 400`, `n_bp = 40`, exact non-overlapping BP windows, Cray LibSci BLAS/LAPACK, 32 OpenMP threads per run (`walltime = 1440 s` each).

| File | BC | Trial | Steps | BP Blocks | BP wmeas | Kill % | $E_{\mathrm{mix}}/N_s$ | $E_{\mathrm{bp}}/N_s$ | $\langle n_\uparrow n_\downarrow\rangle_{\mathrm{mix}}$ | $\langle n_\uparrow n_\downarrow\rangle_{\mathrm{bp}}$ | $D_{\mathrm{long}}^{\mathrm{mix}}$ | $D_{\mathrm{long}}^{\mathrm{bp}}$ | `tr_err` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `res_16x8_tor_bcs_bp40.json.gz` | tor | bcs | 8442 | 41 | 100,053 | 3.179% | `-0.74907 ± 1.89e-4` | `-0.76912 ± 2.52e-3` | `0.09699 ± 3.1e-5` | **`0.03660 ± 2.57e-4`** | `+0.155518 ± 2.35e-4` | **`+0.001261 ± 8.51e-4`** | `2.25e-8` |
| `res_16x8_cyl_bcs_bp40.json.gz` | cyl | bcs | 8816 | 43 | 105,017 | 2.814% | `-0.73432 ± 2.03e-4` | `-0.75522 ± 2.76e-3` | `0.09649 ± 2.9e-5` | **`0.03687 ± 2.32e-4`** | `+0.146019 ± 7.84e-4` | **`+0.000146 ± 3.83e-4`** | `7.23e-8` |
| `res_16x8_tor_uhf_bp40.json.gz` | tor | uhf | 1632 | 7 | 15,821 | 0.317% | `-0.72287 ± 2.34e-3` | `-0.74026 ± 1.54e-2` | `0.04448 ± 1.5e-4` | **`0.03634 ± 7.41e-4`** | `-0.000002 ± 1.26e-5` | **`-0.000143 ± 7.51e-5`** | `3.41e-13` |
| `res_16x8_cyl_uhf_bp40.json.gz` | cyl | uhf | 1030 | 4 | 8,161 | 0.328% | `-0.70649 ± 4.21e-3` | `-0.73038 ± 1.22e-2` | `0.04455 ± 1.3e-4` | **`0.03744 ± 5.69e-4`** | `+0.000015 ± 2.18e-5` | **`+0.000051 ± 2.00e-4`** | `3.62e-13` |

*(Cauchy–Schwarz cross-check: exact `D_long_mix_err` / `D_long_bp_err` lie strictly below `σ_CS` on all 8 estimators: tor BCS `3.73e-4 / 1.49e-3`, cyl BCS `8.66e-4 / 8.46e-4`, tor UHF `2.66e-5 / 1.80e-4`, cyl UHF `6.41e-5 / 2.59e-4`. Note `UHF` completed fewer steps than `BCS` in the same walltime due to smaller-matrix OMP/LibSci overhead, yet still reduced `D_long_bp` uncertainty by `38×–88×` over the stale-start archived runs.)*

**Physical conclusions on `16×8` (`n_bp = 40`):**
- **BCS pairing tail collapse:** Switching from mixed to back-propagated eliminates **99.2%** of torus BCS $D_{\mathrm{long}}$ (`0.155518 → +0.001261 ± 0.000851`, **123× drop**, `1.48σ` from 0) and **99.9%** of cylinder BCS $D_{\mathrm{long}}$ (`0.146019 → +0.000146 ± 0.000383`, **998× drop**, `0.38σ` from 0).
- **Real-space decay of $D^{\mathrm{bp}}(r)$ (`r = 0..8`):**
  - `16×8` tor BCS `D_bp`: `[1.0423, 0.0982, 0.0240, 0.0002, -0.0004, 0.0021, 0.0034, 0.0008, 0.0004]`
  - `16×8` cyl BCS `D_bp`: `[1.0194, 0.0888, 0.0296, 0.0023, -0.0002, 0.0015, 0.0004, -0.0006, -0.0003]`
- **Boundary-condition shift vanishes in pure estimator:** `ΔD_long_mix(cyl − tor) = -0.00950 ± 0.00082` (BCS, `11.6σ`), whereas **`ΔD_long_bp(cyl − tor) = -0.00111 ± 0.00093`** (`1.19σ` from 0).
- **Double-occupancy agreement:** `docc_bp` agrees across **both trials and both boundary conditions** (`0.03660 ± 0.00026` tor BCS vs `0.03634 ± 0.00074` tor UHF, `0.34σ`; `0.03687 ± 0.00023` cyl BCS vs `0.03744 ± 0.00057` cyl UHF, `0.93σ`).
- **Residual energy note:** Even under `n_bp = 40`, BCS `E_bp/N_s` remains lower than UHF by `-0.0289 ± 0.0156` (torus) and `-0.0248 ± 0.0125` (cylinder) alongside `~10×` higher kill fraction (`2.8%–3.2%` vs `0.32%–0.33%`), illustrating that constrained-path mixed/BP energies are not guaranteed variational bounds when comparing trials of different nodal structures.

---

## 4. Complete Archived 16-Run Dataset with Rigorous Cauchy–Schwarz Bounds (`results_0..15.json.gz`)

All sixteen original runs are preserved untouched ($U/t = 8, t'/t = -0.25, \delta = 0.125, \Delta\tau = 0.05, N_w = 512, \Delta_d = 0.15$). Asterisk (`*`) flags archived UHF `D_long_bp` as affected by the stale `bp_up_start` bug described in Sec. 1.

| File | Geom | BC | AR | Trial | $E/N_s$ | $\sigma_E$ | $\langle n_\uparrow n_\downarrow\rangle$ | $D_{\mathrm{long}}^{\mathrm{mix}}$ | $\sigma_{\mathrm{CS}}^{\mathrm{mix}}$ | $\sigma_{\mathrm{indep}}^{\mathrm{mix}}$ | $D_{\mathrm{long}}^{\mathrm{bp}*}$ | $\sigma_{\mathrm{CS}}^{\mathrm{bp}*}$ | Kill % | Blocks |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `results_0.json.gz` | 8×8 | tor | 1.0 | uhf | -0.732696 | 2.70e-5 | 0.0453 | +0.005764 | 1.03e-5 | 6.90e-6 | +6.020e-3 | 8.38e-3 | 0.177% | 5659 |
| `results_1.json.gz` | 8×8 | tor | 1.0 | bcs | -0.751859 | 9.48e-6 | 0.0980 | +0.165942 | 1.93e-5 | 1.12e-5 | 0 (off) | — | 1.320% | 5525 |
| `results_14.json.gz` | 12×12 | tor | 1.0 | uhf | -0.714252 | 5.07e-5 | 0.0456 | -0.000832 | 5.22e-5 | 2.67e-5 | -9.367e-3 | 1.03e-2 | 0.421% | 1031 |
| `results_15.json.gz` | 12×12 | tor | 1.0 | bcs | -0.750663 | 2.09e-5 | 0.0971 | +0.156591 | 3.95e-5 | 1.98e-5 | 0 (off) | — | 3.653% | 1144 |
| `results_2.json.gz` | 16×16 | tor | 1.0 | uhf | -0.718947 | 8.05e-5 | 0.0447 | -0.000022 | 3.06e-5 | 2.19e-5 | -5.744e-5 | 7.17e-4 | 0.485% | 255 |
| `results_3.json.gz` | 16×16 | tor | 1.0 | bcs | -0.750861 | 4.00e-5 | 0.0970 | +0.153972 | 7.47e-5 | 3.34e-5 | 0 (off) | — | 7.260% | 350 |
| `results_4.json.gz` | 16×8 | tor | 2.0 | uhf | -0.723840 | 4.18e-5 | 0.0446 | +0.000007 | 3.59e-6 | 1.64e-6 | +1.013e-3 | 2.82e-3 | 0.328% | 1373 |
| `results_5.json.gz` | 16×8 | tor | 2.0 | bcs | -0.749165 | 1.82e-5 | 0.0970 | +0.155312 | 3.72e-5 | 1.67e-5 | 0 (off) | — | 3.192% | 1530 |
| `results_12.json.gz` | 16×8 | cyl | 2.0 | uhf | -0.704901 | 4.29e-5 | 0.0444 | +0.000008 | 1.72e-5 | 8.76e-6 | -1.593e-2 | 1.76e-2 | 0.346% | 1399 |
| `results_13.json.gz` | 16×8 | cyl | 2.0 | bcs | -0.734106 | 1.85e-5 | 0.0965 | +0.146631 | 6.27e-5 | 2.83e-5 | 0 (off) | — | 2.806% | 1502 |
| `results_6.json.gz` | 16×4 | cyl | 4.0 | uhf | -0.719067 | 2.84e-5 | 0.0450 | -0.000056 | 8.29e-6 | 4.74e-6 | -5.562e-3 | 9.36e-3 | 0.175% | 5651 |
| `results_7.json.gz` | 16×4 | cyl | 4.0 | bcs | -0.747217 | 9.65e-6 | 0.1007 | +0.088847 | 1.64e-5 | 7.33e-6 | 0 (off) | — | 0.837% | 5377 |
| `results_8.json.gz` | 24×6 | cyl | 4.0 | uhf | -0.711913 | 4.82e-5 | 0.0448 | +0.000016 | 1.62e-5 | 1.20e-5 | -1.067e-4 | 2.59e-4 | 0.334% | 1033 |
| `results_9.json.gz` | 24×6 | cyl | 4.0 | bcs | -0.737875 | 2.12e-5 | 0.0978 | +0.130779 | 9.30e-5 | 3.56e-5 | 0 (off) | — | 3.103% | 1147 |
| `results_10.json.gz` | 32×8 | cyl | 4.0 | uhf | -0.705123 | 8.47e-5 | 0.0439 | -0.000000 | 2.12e-6 | 1.08e-6 | -2.439e-6 | 1.66e-5 | 0.570% | 254 |
| `results_11.json.gz` | 32×8 | cyl | 4.0 | bcs | -0.741583 | 3.78e-5 | 0.0969 | +0.148136 | 2.13e-4 | 7.20e-5 | 0 (off) | — | 6.186% | 361 |

*(All `AR=1` torus BCS and `AR=4` cylinder BCS finite-size shifts in `D_long_mix` exceed `30σ` even under `σ_CS`, confirming they are genuine features of the mixed estimator — which our new `16×8` `n_bp = 40` runs identify as trial-state bias.)*

---

## 5. Open-Scope Limitations

1. **Back-propagation length & remaining geometries:** The new exact `n_bp = 40` ($\beta_{\mathrm{bp}} = 2.0/t$) quartet resolves `16×8` torus vs. cylinder; extending QR-stabilized Bogoliubov-W BP to larger `n_bp`, `16×16`, `32×8`, and $\Delta\tau \to 0, N_w \to \infty$ extrapolations remains open.
2. **Constrained-path approximation:** Even back-propagated CP-AFQMC retains the constrained-path nodal bias of the trial state $|\Psi_T\rangle$. Resolving whether weak quasi-long-range or thermodynamic-limit 2D $d$-wave pairing survives at $U/t = 8, t'/t = -0.25, \delta = 1/8$ requires release-constraint or systematically converged multi-reference / DMRG+QMC comparisons across both BCs and system sizes.
3. **Single parameter point:** Only $U/t = 8, t'/t = -0.25, \delta = 1/8, \Delta_d = 0.15, \Delta\tau = 0.05, N_w = 512$ are studied.

---

## 6. References

1. S. Zhang, J. Carlson, and J. E. Gubernatis, *Constrained path Monte Carlo method for fermion ground states*, Phys. Rev. B **55**, 7464 (1997), DOI: `10.1103/PhysRevB.55.7464` (arXiv:cond-mat/9503055).
2. C. Roth et al., *Superconductivity in the two-dimensional Hubbard model revealed by neural quantum states*, [arXiv:2511.07566](https://arxiv.org/abs/2511.07566) (2025).
3. H.-C. Jiang, T. P. Devereaux, and S. A. Kivelson, *Competition between charge-density-wave and superconducting orders on eight-leg square Hubbard cylinders*, npj Quantum Mater. **11**, 80 (2026), [arXiv:2511.18644](https://arxiv.org/abs/2511.18644).
4. J. H. Cho, *Topological Melting of Magnetic Stripes and the Emergence of Macroscopic d-wave Superconductivity in the 2D Hubbard Model*, [arXiv:2606.07634](https://arxiv.org/abs/2606.07634) (2026).
5. *Extreme competition between stripes and superconductivity in the hole-doped Hubbard model*, [arXiv:2610.30321](https://arxiv.org/abs/2610.30321) (2026).
6. *Multi-reference variational states resolve stripe selection and local d-wave pairing in the Hubbard model*, [arXiv:2611.16430](https://arxiv.org/abs/2611.16430) (2026).
