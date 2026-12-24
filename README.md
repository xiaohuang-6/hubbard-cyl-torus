# PC-005486: Matched Cylinder and Torus Comparison of $d$-Wave Pairing in the Hole-Doped Square-Lattice Hubbard Model

Partial, machine-verified computational and analytical contribution to Physics Commons problem **`PC-005486`** (*Matched cylinder and torus comparison of d-wave pairing in the hole-doped square-lattice Hubbard model*).

## Summary of Verified Results (Revision 2)

1. **Exact solver-kernel verification (pure stdlib, zero external deps):**
   - Hirsch spin-channel HS identity (`max_err = 0.000e+00` at $U=8, \Delta\tau=0.05$).
   - Noninteracting $4\times 4$ torus closed-shell energy ($E/N_s = -1.500000$).
   - Projected BCS geminal mixed Green's functions and anomalous Wick contractions (`+A_ik B_jl`, $\le 3.33\times 10^{-16}$ vs. exact $N_s=4, N_p=2$ Fock space).
   - **New:** Non-symmetric QR-stabilized Bogoliubov particle-hole back-propagation (`W`-block formulas, $\le 3.33\times 10^{-16}$ in `verify.py` and $\le 2.76\times 10^{-13}$ vs. 50-digit `mpmath` at $n_{\mathrm{bp}} = 40$).
2. **New matched `16×8` back-propagated (`n_bp = 40`) quartet with exact block-level error bars (`res_16x8_*_bp40.json.gz`):**
   - **`16×8` torus BCS:** `D_long_mix = +0.155518 ± 2.35e-4` → **`D_long_bp = +0.001261 ± 8.51e-4`** (**123× collapse**, `1.48σ` from 0); `docc_bp = 0.03660 ± 2.57e-4`.
   - **`16×8` cylinder BCS:** `D_long_mix = +0.146019 ± 7.84e-4` → **`D_long_bp = +0.000146 ± 3.83e-4`** (**998× collapse**, `0.38σ` from 0); `docc_bp = 0.03687 ± 2.32e-4`.
   - **`16×8` torus UHF:** `D_long_bp = -0.000143 ± 7.51e-5` (`1.91σ` from 0); `docc_bp = 0.03634 ± 7.41e-4`.
   - **`16×8` cylinder UHF:** `D_long_bp = +0.000051 ± 2.00e-4` (`0.26σ` from 0); `docc_bp = 0.03744 ± 5.69e-4`.
   - All four runs converge to the same Mott double occupancy `[0.03634, 0.03744]`, `bp_skip = 0`, `bp_tr_err_max ≤ 7.23e-8`, and the BCS boundary-condition shift vanishes in the pure estimator (`ΔD_long_bp = -0.001114 ± 0.000933`, `1.19σ` from 0).
3. **Complete uncertainty coverage & forensic audit on all 16 archived runs (`results_0..15.json.gz`):**
   - Assumption-free Cauchy–Schwarz upper bounds $\sigma_{\mathrm{CS}}(D_{\mathrm{long}})$ (and $\sigma_{\mathrm{indep}}$) reported for every archived run; verified $\sigma_{\mathrm{exact}} \le \sigma_{\mathrm{CS}}$ on all 8 estimators of the new quartet.
   - Documented both the missing BCS BP (`solve.cpp` line 915) and the stale `bp_up_start` bug in archived UHF runs (lines 1123–1126, explaining `D_bp[0] = 3.24 ± 2.02` in `results_6.json.gz` and `38×–88×` wider error bars).
   - **No thermodynamic-limit claim of presence or absence of $d$-wave superconductivity is made.**

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verifies **26/26** manifest artifacts (21 untouched archived + 5 rev-2 BP files), exact kernel checks, Cauchy–Schwarz bounds, matched `16×8` `n_bp = 40` quartet, and **16/16 fail-closed tamper tests**.

## Repository Contents

- `proof.md` — derivations, QR-stabilized Bogoliubov-W BP proof, matched `16×8` `n_bp=40` quartet, archived 16-run table with Cauchy–Schwarz bounds, forensic bug audit, references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 16/16 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `candidate.json` — machine-readable summary
- `log.md` — revision and verification log
- `data/` — 21 untouched archived `.gz` artifacts, 5 rev-2 BP `.gz` artifacts, and `data/manifest.json`
- `trace/events.jsonl` — sanitized trace
