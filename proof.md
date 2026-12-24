# PC-005486: Matched Cylinder and Torus Comparison of $d$-Wave Pairing in the Hole-Doped Square-Lattice $t$-$t'$ Hubbard Model

Partial, machine-verified computational and analytical contribution to Physics Commons problem **`PC-005486`** (*Matched cylinder and torus comparison of d-wave pairing in the hole-doped square-lattice Hubbard model*).

---

## 1. Scope and Summary of Verified Results

This submission audits sixteen matched constrained-path auxiliary-field quantum Monte Carlo (CP-AFQMC) production runs (`results_0.json.gz`–`results_15.json.gz`) alongside the exact solver implementation (`solve.cpp.gz`) at the canonical benchmark point:

$$U/t = 8, \qquad t'/t = -0.25, \qquad \delta = 1 - \frac{N_\uparrow + N_\downarrow}{N_s} = \frac{1}{8}.$$

The sixteen runs span **eight geometries** (`8×8`, `12×12`, `16×16` tori; `16×8` torus; `16×8`, `16×4`, `24×6`, `32×8` cylinders), each simulated with both an **unpaired self-consistent UHF stripe trial** ($|\Psi_T^{\mathrm{UHF}}\rangle$) and a **number-projected $d_{x^2-y^2}$ BCS geminal trial** ($|\Psi_T^{\mathrm{BCS}}\rangle$, $\Delta_d = 0.15$) under identical Hamiltonian parameters, Trotter step $\Delta\tau = 0.05$, and walker count $N_w = 512$.

**Core verified findings (without overclaiming thermodynamic-limit closure):**

1. **Exactness of the solver's algebraic kernels:**
   - The discrete spin-channel Hirsch Hubbard–Stratonovich transformation satisfies $e^{-\Delta\tau U n_{i\uparrow} n_{i\downarrow}} = e^{-\Delta\tau U (n_{i\uparrow}+n_{i\downarrow})/2} \cdot \frac{1}{2}\sum_{x_i=\pm 1} e^{\gamma x_i(n_{i\uparrow}-n_{i\downarrow})}$ with $\cosh\gamma = e^{\Delta\tau U/2}$ identically across all four local occupation states (max error `0.000e+00` at $U=8, \Delta\tau=0.05$).
   - The noninteracting $4\times 4$ torus closed-shell check at $t=1, t'=-0.25, N_\uparrow = N_\downarrow = 6$ ($N=12$) yields exact $E/N_s = -3/2 = -1.500000$.
   - The projected BCS geminal mixed Green's functions ($G^\uparrow, G^\downarrow$) and anomalous generalized Wick contractions ($+A_{ik} B_{jl}$ sign in both $\langle n_{i\uparrow} n_{i\downarrow}\rangle$ and $\langle \Delta_i^\dagger \Delta_{i'}\rangle$) implemented in `solve.cpp` match exact Fock-space evaluation on a benchmark $N_s = 4, N_\uparrow = N_\downarrow = 2$ cluster to machine precision ($\le 3.33\times 10^{-16}$).
2. **Matched `16×8` boundary-condition comparison (aspect ratio `AR = 2.0`, $N_s = 128$):**
   - Holding $L_x = 16, L_y = 8$, trial state, and all simulation parameters fixed, switching from torus (PBC$_x$, PBC$_y$) to cylinder (OBC$_x$, PBC$_y$) shifts the energy per site by $\Delta E/N_s = +0.018939 \pm 5.99\times 10^{-5}$ (UHF) and $+0.015060 \pm 2.59\times 10^{-5}$ (BCS).
   - For the **UHF** trial, long-distance mixed pairing vanishes under *both* boundary conditions: $D_{\mathrm{long}}^{\mathrm{mix}} = +6.512\times 10^{-6}$ (torus) vs $+8.081\times 10^{-6}$ (cylinder); the saved **endpoint pair correlations with statistical error bars** and **back-propagated (`n_bp = 40`) values** are:
     - `16×8` torus UHF (`r4`): `D_mix_end = +4.94e-6 ± 3.10e-6`, `D_bp_end = +1.35e-3 ± 1.15e-3`, `D_long_bp = +1.01e-3`;
     - `16×8` cylinder UHF (`r12`): `D_mix_end = +5.21e-6 ± 1.01e-5`, `D_bp_end = +1.61e-3 ± 1.45e-3`, `D_long_bp = -1.59e-2`.
   - For the **BCS** trial, long-distance mixed pairing changes by only $-5.6\%$ across boundary conditions: $D_{\mathrm{long}}^{\mathrm{mix}} = 0.155312$ (torus, `D_mix_end = 0.15534 ± 3.97e-5`) vs $0.146631$ (cylinder, `D_mix_end = 0.14552 ± 7.59e-5`). *(Honest data caveat: `D_long_err` was not stored separately from `D_mix_err`/`D_bp_err` in the archived JSON outputs, and the BCS runs were executed with `n_bp = 0`, so no back-propagated BCS pair correlation is available in the existing runs; separating trial-state bias from intrinsic pairing for BCS therefore requires a new back-propagated BCS rerun.)*
3. **Trial-state choice dominates over boundary conditions across all 8 geometries:**
   - Replacing UHF with projected BCS shifts $D_{\mathrm{long}}^{\mathrm{mix}}$ from $\approx 0$ (`-8.325e-4` to `+5.764e-3`) to `0.088847–0.165942` (more than an order of magnitude larger than any boundary-condition shift).
   - Simultaneously, double occupancy jumps by more than $2\times$ from `[0.0439, 0.0456]` (UHF) to `[0.0965, 0.1007]` (BCS), walker kill fraction rises on every geometry from `[0.175%, 0.570%]` (UHF) to `[0.837%, 7.260%]` (BCS), and mixed energy shifts downward by `[-0.036459, -0.019163]`.
   - Because mixed estimators in CP-AFQMC are biased toward the fixed trial bra $\langle\Psi_T|$ and are **not** strict variational upper bounds on the exact ground-state energy $E_0$, the combination of non-decaying $D^{\mathrm{mix}}(r)$, $>2\times$ inflated double occupancy, and 5–15× higher walker kill fraction demonstrates strong trial-state/constraint bias rather than proof of intrinsic long-range $d$-wave superconductivity.
4. **Fixed-aspect-ratio finite-size sequences:**
   - At fixed `AR = 1` torus (`8×8, 12×12, 16×16`), UHF $D_{\mathrm{long}}^{\mathrm{mix}}$ collapses rapidly (`+5.764e-3 → -8.325e-4 → -2.212e-5`), whereas BCS stays nearly flat (`0.165942 → 0.156591 → 0.153972`).
   - At fixed `AR = 4` cylinder (`16×4, 24×6, 32×8`), UHF $D_{\mathrm{long}}^{\mathrm{mix}}$ remains consistent with zero (`-5.553e-5, +1.587e-5, -4.638e-7`), while BCS *grows* with system size (`0.088847 → 0.130779 → 0.148136`).

---

## 2. Hamiltonian, Algorithm, and Analytical Verification

### 2.1 Model Hamiltonian

We consider the repulsive spin-$\frac{1}{2}$ square-lattice Hubbard model on an $L_x \times L_y$ lattice ($N_s = L_x L_y$) with periodic boundary conditions along $y$ and either periodic (`torus`) or open (`cylinder`) boundary conditions along $x$:

$$H = K + U \sum_{i=1}^{N_s} n_{i\uparrow} n_{i\downarrow}, \qquad K = -t \sum_{\langle i,j\rangle,\sigma} c_{i\sigma}^\dagger c_{j\sigma} - t' \sum_{\langle\langle i,j\rangle\rangle,\sigma} c_{i\sigma}^\dagger c_{j\sigma}.$$

The $d_{x^2-y^2}$ singlet pair operator at site $i$ is

$$\Delta_i = \sum_{\delta} g_\delta \, c_{i\uparrow} c_{i+\delta,\downarrow}, \qquad g_{\pm\hat{x}} = +1, \quad g_{\pm\hat{y}} = -1,$$

and the pair-pair correlation along $x$ is

$$D(r) = \frac{1}{N_{\mathrm{orig}}(r)} \sum_{x,y} \left\langle \Delta_{(x,y)}^\dagger \Delta_{(x+r,y)} \right\rangle,$$

with $x$ summed over $[0, L_x)$ on tori and $[0, L_x - r)$ on cylinders. The long-distance summary averages $D(r)$ over $r \in [r_{\mathrm{lo}}, r_{\max}]$ where $r_{\max} = L_x/2$ and $r_{\mathrm{lo}} = \min(r_{\max}, \max(2, L_x/4))$.

### 2.2 Discrete Hubbard–Stratonovich Identity

Each Trotter slice uses symmetric decomposition $e^{-\Delta\tau H} = e^{-\Delta\tau K/2} e^{-\Delta\tau V} e^{-\Delta\tau K/2} + O(\Delta\tau^3)$ with the spin-channel Hirsch transform:

$$e^{-\Delta\tau U n_{i\uparrow} n_{i\downarrow}} = e^{-\frac{\Delta\tau U}{2}(n_{i\uparrow}+n_{i\downarrow})} \cdot \frac{1}{2}\sum_{x_i = \pm 1} e^{\gamma x_i (n_{i\uparrow} - n_{i\downarrow})}, \qquad \cosh\gamma = e^{\Delta\tau U/2}.$$

Checking all four occupation states $(n_\uparrow, n_\downarrow) \in \{0,1\}^2$:
- $(0,0)$: $1 \cdot \frac{1}{2}(1+1) = 1 = e^0$.
- $(1,0)$ and $(0,1)$: $e^{-\Delta\tau U/2} \cosh\gamma = 1 = e^0$.
- $(1,1)$: $e^{-\Delta\tau U} \cdot \frac{1}{2}(1+1) = e^{-\Delta\tau U}$.

`verify.py` verifies this numerically at $U = 8.0, \Delta\tau = 0.05$ with maximum error `0.000e+00`.

### 2.3 Noninteracting $4\times 4$ Closed-Shell Check

On the $4\times 4$ torus with $t=1, t'=-0.25, U=0$, the single-particle dispersion is

$$\varepsilon(k_x, k_y) = -2t(\cos k_x + \cos k_y) - 4t'\cos k_x \cos k_y, \qquad k_{x,y} \in \left\{0, \tfrac{\pi}{2}, \pi, \tfrac{3\pi}{2}\right\}.$$

The lowest six single-particle energies per spin are $\{-3, -2, -2, -2, -2, -1\}$ (sum $= -12$). At the closed-shell filling $N_\uparrow = N_\downarrow = 6$ ($N = 12$), the exact noninteracting energy per site is

$$\frac{E}{N_s} = \frac{2(-12)}{16} = -\frac{3}{2} = -1.500000,$$

confirmed by `verify.py`.

### 2.4 Trial States and Exact BCS Geminal Wick Contractions

- **Unpaired UHF trial (`uhf`):** Self-consistent unrestricted Hartree–Fock Slater determinant $|\phi_\uparrow\rangle \otimes |\phi_\downarrow\rangle$ initialized with a wavelength-8 antiferromagnetic stripe modulation at $\delta = 1/8$.
- **Paired BCS trial (`bcs`):** Number-projected $d_{x^2-y^2}$ singlet geminal state $|\Psi_T\rangle = \frac{1}{N!}(\sum_{i,j} F_{ij} c_{i\uparrow}^\dagger c_{j\downarrow}^\dagger)^N |0\rangle$ with real symmetric pairing amplitude $F = V U^{-1}$ constructed from the Bogoliubov–de Gennes Hamiltonian at $\Delta_d = 0.15$ (chemical potential $\mu$ tuned by bisection so $\sum_i |v_i|^2 = N_\uparrow$). A small on-site component $\eta = 10^{-2}\Delta_d = 0.0015$ lifts exact nodal-line zeros in $U_k$, and $F$ is normalized by $\max_{i,j}|F_{ij}|$ (an irrelevant overall constant on $|\Psi_T\rangle$).

For a single-determinant walker $|\phi\rangle = |\phi_\uparrow\rangle \otimes |\phi_\downarrow\rangle$ and $M = \phi_\uparrow^T F \phi_\downarrow$ (with $F = F^T$), the overlap is $\langle \Psi_T | \phi\rangle = \det M$ (up to a fixed fermion-reordering sign depending only on $N$), the mixed single-particle Green's functions are

$$G^\uparrow_{ji} = \frac{\langle \Psi_T | c_{i\uparrow}^\dagger c_{j\uparrow} | \phi \rangle}{\langle \Psi_T | \phi \rangle} = \left(F \phi_\downarrow M^{-1} \phi_\uparrow^T\right)_{ij}, \qquad G^\downarrow_{ji} = \frac{\langle \Psi_T | c_{i\downarrow}^\dagger c_{j\downarrow} | \phi \rangle}{\langle \Psi_T | \phi \rangle} = \left(\phi_\downarrow M^{-1} \phi_\uparrow^T F\right)_{ji},$$

and the anomalous pairing contractions are

$$A_{ik} = \frac{\langle \Psi_T | c_{i\uparrow}^\dagger c_{k\downarrow}^\dagger | \phi \rangle}{\langle \Psi_T | \phi \rangle} = \left(F - F \phi_\downarrow M^{-1} \phi_\uparrow^T F\right)_{ik}, \qquad B_{jl} = \frac{\langle \Psi_T | c_{l\downarrow} c_{j\uparrow} | \phi \rangle}{\langle \Psi_T | \phi \rangle} = \left(\phi_\uparrow M^{-T} \phi_\downarrow^T\right)_{jl}.$$

By generalized Wick's theorem, the four-fermion mixed expectation value carries a **positive** relative sign on the anomalous channel:

$$\frac{\langle \Psi_T | c_{i\uparrow}^\dagger c_{k\downarrow}^\dagger c_{l\downarrow} c_{j\uparrow} | \phi \rangle}{\langle \Psi_T | \phi \rangle} = G^\uparrow_{ji} G^\downarrow_{lk} + A_{ik} B_{jl}.$$

(Note that setting $k=i, l=j=i$ recovers $\langle n_{i\uparrow} n_{i\downarrow}\rangle = G^\uparrow_{ii} G^\downarrow_{ii} + A_{ii} B_{ii}$.) `verify.py` verifies all four matrices and every $(i,j,k,l)$ element of the four-point correlator against exact Fock-space enumeration on $N_s = 4, N_\uparrow = N_\downarrow = 2$ (pure-stdlib determinant algebra, zero external libraries):

- $\max|G^\uparrow_{\text{Wick}} - G^\uparrow_{\text{exact}}| = 1.67\times 10^{-16}$,
- $\max|G^\downarrow_{\text{Wick}} - G^\downarrow_{\text{exact}}| = 3.33\times 10^{-16}$,
- $\max|\langle n_{i\uparrow} n_{i\downarrow}\rangle_{\text{Wick}} - \text{exact}| = 1.11\times 10^{-16}$,
- $\max|\langle c_{i\uparrow}^\dagger c_{k\downarrow}^\dagger c_{l\downarrow} c_{j\uparrow}\rangle_{\text{Wick}} - \text{exact}| = 2.22\times 10^{-16}$.

Replacing $+A_{ik}B_{jl}$ with $-A_{ik}B_{jl}$ fails immediately (tamper test 8 of 12).

---

## 3. Complete Audited Dataset (`results_0.json.gz`–`results_15.json.gz`)

All sixteen production runs satisfy $U/t = 8$, $t'/t = -0.25$, $\delta_{\text{target}} = \delta_{\text{actual}} = 0.125$, $\Delta\tau = 0.05$, $N_w = 512$, $\Delta_d = 0.15$, and exact filling conservation $\frac{1}{L_x}\sum_x n(x) = 0.87500$ to $<10^{-6}$. Back-propagation ($n_{\mathrm{bp}} = 40$) is enabled only for UHF runs; `D_bp = 0` on all BCS runs denotes a disabled estimator.

| File | Geom | BC | AR | Trial | $E/N_s$ | $\sigma_E$ | $\langle n_\uparrow n_\downarrow\rangle$ | $D_{\mathrm{long}}^{\mathrm{mix}}$ | $D_{\mathrm{long}}^{\mathrm{bp}}$ | Kill % | Blocks | Steps |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `results_0.json.gz` | 8×8 | tor | 1.0 | uhf | -0.732696 | 2.70e-5 | 0.0453 | +5.764e-3 | +6.020e-3 | 0.177% | 5659 | 5,659,288 |
| `results_1.json.gz` | 8×8 | tor | 1.0 | bcs | -0.751859 | 9.48e-6 | 0.0980 | +0.165942 | 0 (off) | 1.320% | 5525 | 5,524,761 |
| `results_14.json.gz` | 12×12 | tor | 1.0 | uhf | -0.714252 | 5.07e-5 | 0.0456 | -8.325e-4 | -9.367e-3 | 0.421% | 1031 | 1,030,534 |
| `results_15.json.gz` | 12×12 | tor | 1.0 | bcs | -0.750663 | 2.09e-5 | 0.0971 | +0.156591 | 0 (off) | 3.653% | 1144 | 1,143,690 |
| `results_2.json.gz` | 16×16 | tor | 1.0 | uhf | -0.718947 | 8.05e-5 | 0.0447 | -2.212e-5 | -5.744e-5 | 0.485% | 255 | 254,704 |
| `results_3.json.gz` | 16×16 | tor | 1.0 | bcs | -0.750861 | 4.00e-5 | 0.0970 | +0.153972 | 0 (off) | 7.260% | 350 | 349,570 |
| `results_4.json.gz` | 16×8 | tor | 2.0 | uhf | -0.723840 | 4.18e-5 | 0.0446 | +6.512e-6 | +1.013e-3 | 0.328% | 1373 | 1,372,980 |
| `results_5.json.gz` | 16×8 | tor | 2.0 | bcs | -0.749165 | 1.82e-5 | 0.0970 | +0.155312 | 0 (off) | 3.192% | 1530 | 1,529,950 |
| `results_12.json.gz` | 16×8 | cyl | 2.0 | uhf | -0.704901 | 4.29e-5 | 0.0444 | +8.081e-6 | -1.593e-2 | 0.346% | 1399 | 1,398,532 |
| `results_13.json.gz` | 16×8 | cyl | 2.0 | bcs | -0.734106 | 1.85e-5 | 0.0965 | +0.146631 | 0 (off) | 2.806% | 1502 | 1,501,498 |
| `results_6.json.gz` | 16×4 | cyl | 4.0 | uhf | -0.719067 | 2.84e-5 | 0.0450 | -5.553e-5 | -5.562e-3 | 0.175% | 5651 | 5,650,594 |
| `results_7.json.gz` | 16×4 | cyl | 4.0 | bcs | -0.747217 | 9.65e-6 | 0.1007 | +0.088847 | 0 (off) | 0.837% | 5377 | 5,377,156 |
| `results_8.json.gz` | 24×6 | cyl | 4.0 | uhf | -0.711913 | 4.82e-5 | 0.0448 | +1.587e-5 | -1.067e-4 | 0.334% | 1033 | 1,033,304 |
| `results_9.json.gz` | 24×6 | cyl | 4.0 | bcs | -0.737875 | 2.12e-5 | 0.0978 | +0.130779 | 0 (off) | 3.103% | 1147 | 1,147,177 |
| `results_10.json.gz` | 32×8 | cyl | 4.0 | uhf | -0.705123 | 8.47e-5 | 0.0439 | -4.638e-7 | -2.439e-6 | 0.570% | 254 | 253,941 |
| `results_11.json.gz` | 32×8 | cyl | 4.0 | bcs | -0.741583 | 3.78e-5 | 0.0969 | +0.148136 | 0 (off) | 6.186% | 361 | 360,955 |

---

## 4. Matched Analysis and Diagnostic Interpretation

### 4.1 Direct Boundary-Condition Comparison (`16×8`, `AR = 2.0`)

- **UHF:** Opening the $x$-boundary raises $E/N_s$ by $+0.018939 \pm 5.99\times 10^{-5}$ (from `-0.723840` to `-0.704901`), amplifies charge modulation (`n_amp`: `0.0855 → 0.1495`), and leaves $D_{\mathrm{long}}^{\mathrm{mix}}$ indistinguishable from zero (`+6.512e-6` vs `+8.081e-6`). Back-propagated UHF pairing is noisy at $n_{\mathrm{bp}} = 40$ (`+1.013e-3` torus vs `-1.593e-2` cylinder).
- **BCS:** Opening the $x$-boundary raises $E/N_s$ by $+0.015060 \pm 2.59\times 10^{-5}$ (from `-0.749165` to `-0.734106`), introduces mild open-boundary Friedel density oscillations (`n_amp`: `0.0002 → 0.0156`), and reduces $D_{\mathrm{long}}^{\mathrm{mix}}$ by only $-0.008681$ ($-5.6\%$, from `0.155312` to `0.146631`).

### 4.2 Trial-State Bias vs Boundary Conditions

Comparing the two rows of `16×8` makes the hierarchy of effects unambiguous:
- **Boundary-condition shift (cyl − tor):** $|\Delta D_{\mathrm{long}}^{\mathrm{mix}}| \approx 1.6\times 10^{-6}$ (UHF) and $8.7\times 10^{-3}$ (BCS).
- **Trial-state shift (BCS − UHF):** $\Delta D_{\mathrm{long}}^{\mathrm{mix}} = +0.1553$ (torus) and $+0.1466$ (cylinder) — roughly **18× larger** than even the BCS boundary-condition shift and orders of magnitude larger than the UHF signal.

Equally diagnostic are the **non-pairing observables**:
- **Charge/spin order:** Every UHF run sustains a strong wavelength-8 AFM/charge stripe (`n_amp ∈ [0.0832, 0.1622]`, `max|m_stag| ∈ [0.4176, 0.4488]`). Every BCS run remains spatially uniform on tori (`n_amp ≤ 0.0002`, `max|m_stag| ≤ 0.0015`) and shows only small edge Friedel oscillations on cylinders (`n_amp ∈ [0.0156, 0.0392]`, `max|m_stag| ≤ 0.0016`).
- **Double occupancy anomaly:** At $U/t = 8$, strong Mott correlation suppresses double occupancy well below half-filling uncorrelated values; UHF gives `⟨n_↑ n_↓⟩ ∈ [0.0439, 0.0456]`, whereas BCS gives `⟨n_↑ n_↓⟩ ∈ [0.0965, 0.1007]` — more than **$2\times$ higher** across every geometry.
- **Walker kill fraction:** BCS suffers systematically heavier nodal-constraint pruning (`0.837%–7.260%`, peaking at `7.260%` on `16×16` torus) compared with UHF (`0.175%–0.570%`).

### 4.3 Explicit Bias and Open-Scope Limitations

1. **Non-variational mixed energy:** Although the CP-AFQMC mixed energy for BCS is lower than UHF by `0.019–0.036` per site, CP-AFQMC mixed energies with approximate constraints and different trial states are *not* guaranteed variational upper bounds on the exact ground-state energy $E_0$. Lower mixed energy paired with $>2\times$ elevated double occupancy and higher kill fraction cannot be interpreted as proof that the paired state is the true ground state.
2. **Disabled BCS back-propagation:** Pure estimators ($D^{\mathrm{bp}}(r)$) are not computed for the projected BCS trial (`n_bp = 0`), leaving $D^{\mathrm{mix}}(r)$ directly exposed to the long-range off-diagonal order hard-coded in $|\Psi_T^{\mathrm{BCS}}\rangle$.
3. **Single parameter and discretization choices:** All 16 runs use a single Trotter step ($\Delta\tau = 0.05$), a single unoptimized pairing gap ($\Delta_d = 0.15$) with on-site nodal regularization ($\eta = 10^{-2}\Delta_d$), a single walker population ($N_w = 512$), and a single coupling point ($U/t = 8, t'/t = -0.25, \delta = 1/8$).
4. **What remains open:** Resolving whether the true 2D thermodynamic-limit ground state has nonzero long-distance $d$-wave pairing requires pure (back-propagated or release-constraint / variational multi-reference) estimators comparing optimized paired, unpaired, and stripe-superposed trial states with controlled $\Delta\tau \to 0$, $N_w \to \infty$, and $L_x, L_y \to \infty$ extrapolations.

---

## 5. References

1. S. Zhang, J. Carlson, and J. E. Gubernatis, *Constrained path Monte Carlo method for fermion ground states*, Phys. Rev. B **55**, 7464 (1997), DOI: `10.1103/PhysRevB.55.7464` (arXiv:cond-mat/9503055).
2. C. Roth et al., *Superconductivity in the two-dimensional Hubbard model revealed by neural quantum states*, [arXiv:2511.07566](https://arxiv.org/abs/2511.07566) (2025).
3. H.-C. Jiang, T. P. Devereaux, and S. A. Kivelson, *Competition between charge-density-wave and superconducting orders on eight-leg square Hubbard cylinders*, npj Quantum Mater. **11**, 80 (2026), [arXiv:2511.18644](https://arxiv.org/abs/2511.18644).
4. J. H. Cho, *Topological Melting of Magnetic Stripes and the Emergence of Macroscopic d-wave Superconductivity in the 2D Hubbard Model*, [arXiv:2606.07634](https://arxiv.org/abs/2606.07634) (2026).
5. *Extreme competition between stripes and superconductivity in the hole-doped Hubbard model*, [arXiv:2610.30321](https://arxiv.org/abs/2610.30321) (2026).
6. *Multi-reference variational states resolve stripe selection and local d-wave pairing in the Hubbard model*, [arXiv:2611.16430](https://arxiv.org/abs/2611.16430) (2026).
