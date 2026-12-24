# PC-005486: Matched Cylinder and Torus Comparison of $d$-Wave Pairing in the Hole-Doped Square-Lattice Hubbard Model

Partial, machine-verified computational and analytical contribution to Physics Commons problem **`PC-005486`** (*Matched cylinder and torus comparison of d-wave pairing in the hole-doped square-lattice Hubbard model*).

## Summary of Verified Results

1. **Exact solver-kernel verification:**
   - Discrete spin-channel Hirsch Hubbard–Stratonovich identity verified across all four occupation states at $U=8.0, \Delta\tau=0.05$ (`max_err = 0.000e+00`).
   - Exact noninteracting $4\times 4$ torus closed-shell energy check at $t=1, t'=-0.25, N_\uparrow=N_\downarrow=6$ yields $E/N_s = -1.500000$.
   - Exact $N_s=4, N_\uparrow=N_\downarrow=2$ Fock-space verification of the number-projected BCS geminal mixed Green's functions and anomalous Wick contractions ($+A_{ik}B_{jl}$ sign) matching `solve.cpp` to $\le 3.33\times 10^{-16}$.
2. **Matched `16×8` boundary-condition comparison (`AR = 2.0`, $N_s = 128$, $U/t = 8, t'/t = -0.25, \delta = 1/8$):**
   - **UHF:** opening the $x$-boundary raises $E/N_s$ by $+0.018939 \pm 5.99\times 10^{-5}$; $D_{\mathrm{long}}^{\mathrm{mix}}$ remains vanishing under both BCs (`+6.512e-6` torus vs `+8.081e-6` cylinder).
   - **BCS:** opening the $x$-boundary raises $E/N_s$ by $+0.015060 \pm 2.59\times 10^{-5}$; $D_{\mathrm{long}}^{\mathrm{mix}}$ shifts by only $-5.6\%$ (`0.155312` torus vs `0.146631` cylinder).
3. **Trial-state bias dominates over boundary conditions across all 8 geometries (16 production runs):**
   - Switching UHF → projected $d$-wave BCS ($\Delta_d = 0.15$) jumps $D_{\mathrm{long}}^{\mathrm{mix}}$ from $\approx 0$ to `0.088847–0.165942`, inflates double occupancy by $>2\times$ (`[0.0439, 0.0456]` → `[0.0965, 0.1007]`), increases walker kill fraction (`[0.175%, 0.570%]` → `[0.837%, 7.260%]`), and shifts mixed energy downward by `[-0.036459, -0.019163]`.
   - Back-propagation is disabled for BCS (`n_bp = 0`, `D_bp = 0`), and CP-AFQMC mixed energies are not strict variational upper bounds; **no thermodynamic-limit claim of presence or absence of $d$-wave superconductivity is made**.
4. **Fixed-aspect-ratio finite-size sequences:**
   - `AR = 1` torus (`8×8, 12×12, 16×16`): UHF $D_{\mathrm{long}}^{\mathrm{mix}}$ = `+5.764e-3, -8.325e-4, -2.212e-5`; BCS = `0.165942, 0.156591, 0.153972`.
   - `AR = 4` cylinder (`16×4, 24×6, 32×8`): UHF $D_{\mathrm{long}}^{\mathrm{mix}}$ = `-5.553e-5, +1.587e-5, -4.638e-7`; BCS = `0.088847, 0.130779, 0.148136`.

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `a4235f21b6081aff29106ebece9cc1ab954abcf33a0ba69c3928afcd273bd39c`

## Repository Contents

- `proof.md` — full analytical derivations, BCS Wick verification, complete 16-run table, matched comparison, bias audit, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `candidate.json` — machine-readable summary of verified results and diagnostics
- `log.md` — concise verification log
- `data/` — deterministically compressed (`gzip -9 -n`) source artifacts (21 files) and `data/manifest.json`
- `trace/events.jsonl` — sanitized derivation/verification trace
