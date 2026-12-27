# PC-001951 — Foster–Chebyshev Dispersion No-Go, Coupled-Array Overlapping Nonlocality, Dissipative Loss–Delay Bounds, and Spaceplate Literature Audit

**Claim:** `partial result` for [PC-1951 / PC-001951](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1951) (*Propagation-length compression in multimode waveguides and waveguide arrays*).

This package is strictly complementary to accepted issue `#7054` (narrowband 2-mode $\mathrm{TE}_{10}/\mathrm{TE}_{01}$ PEC guide) and `arXiv:2503.00519v2`. See [proof.md](proof.md) for complete statements, proofs, tables, and scope limitations.

## Main Results

1. **Theorem 1 (Foster–Chebyshev multimode dispersion no-go):** For *any* $M \ge 3$ distinct propagating $\mathrm{TE}_{m0}$ modes and *any* causal passive lossless Herglotz–Foster orthotropic medium realizing impedance-matched axial compression ($\varepsilon_y = \mu_x = R, \mu_z = 1/R$), exact first-order delay matching is unconditionally impossible, with sharp lower bound $\max_m |\Delta\tau_m(\omega_c) - \tau_0| \ge \frac{L_{\mathrm{eff}}(R-1)}{2c_0}\max_{1<k<M}\frac{(n_1-n_k)(n_k-n_M)}{n_1 n_k n_M}$ (attained to $<10^{-70}$ by an explicit causal Drude–Lorentz medium, improving $20.84\times$ over nondispersive $\mu_x = R$ for $M=3, a=2\lambda_c$).
2. **Theorem 2 (Guided-wave differential delay, phase budget & coupled $N$-waveguide array nonlocality):** Formulates common-phase-invariant differential modal delay bounds and the core-index-corrected resonator phase budget $\frac{2L_{\mathrm{eff}}}{\lambda_0}(\sqrt{n_b^2-\mathrm{NA}_1^2}-\sqrt{n_b^2-\mathrm{NA}_M^2}) \le n$ (paraxial $\frac{L_{\mathrm{eff}}}{\lambda_0}\frac{\mathrm{NA}_M^2-\mathrm{NA}_1^2}{n_b} \le n$; `0.6358 pi` exact at $n_b=3.48,\mathrm{NA}_1=0.5,\mathrm{NA}_M=2,L_{\mathrm{eff}}/\lambda_0=8/15$), distinguishes them from continuum beam-displacement limits, and proves exact DST-I synthesis, Bessel spreading moments/tails, overlapping nonlocality $C_\varepsilon(\phi)$ via 40-dps SVD (matching $C_{\mathrm{eff}} \sim 4\phi/\pi$), negative evanescent-coupler dispersion $\alpha_\kappa = -5.6805$ ($\mathrm{Si}/\mathrm{SiO}_2$), the uniform infinite-array speed limit (with finite-array recurrence counterexamples $N=2, \phi=\pi+0.1, R=32.42$ and $N=3, \phi=\sqrt{2}\pi+0.1, R=45.43$), supermode delay-bandwidth bounds ($\Delta\omega/\omega_c \le 0.02239$ single-res), and MZI-mesh break-even length ($R = 0.2044 < 1$ at $N=16, \phi=4$).
3. **Theorem 3 (Passivity, crosstalk fidelity & dissipative Fano/FP global ceilings):** Proves exact operator-norm and modal-interference fidelity bounds for arbitrary passive $T^\dagger T \preceq I_M$ and the exact global maximum group delay over all detunings and couplings (over- and undercoupled) at fixed $T_{\min}$ and $Q_i$: Fano($N_r=1$) $>$ Fano($N_r=10$) $>$ Beer–Lambert $>$ FP($N_r=1$), giving $Q_i \ge 1.957$ (positive-delay single Fano) for the common-phase-invariant differential delay $\Delta\tau = 1.253\;\mathrm{fs}$ of Pagé's $L_{\mathrm{eff}}=2.6\;\mathrm{mm}$, $\mathrm{NA}=0.017$, $3.3\;\mathrm{dB}$ spec.
4. **Theorem 4 (Published-table & 25-layer TMM audit):** Audits all 7 rows of Shastri et al. (`arXiv:2201.11340v2` Table 1), reconciles unrounded inputs for $b_2, b_3, d$, verifies Reshef's 25-layer $\mathrm{Si}/\mathrm{SiO}_2$ stack (`arXiv:2002.06791v1`, `TAB:layers`) by two independent TMM formulations ($R_{\mathrm{fit}} = 4.7259$, $\mathrm{IL}_{\max} = 22.62\;\mathrm{dB}$ TE lossy), audits $\mathrm{PF}$ across Guo/Pagé/Díaz-Fernández (noting Guo `c1` raw $\mathrm{PF} = 0.01767 > 0.01$ and Pagé `NA=0.43` $\mathrm{PF} = 1.0563 > 1$), flags the calcite $o$-ray mismatch in `2002.06791v1` line 157, and documents the `Miller:2023` DOI typo in `2503.00519v2`.

## Verification

Requires Python 3 with `sympy`, `mpmath`, and `python-flint`.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 python3 verify.py --tamper
```

Expected runtime: `~2 s` single-core for `verify.sh`, rejecting `19/19` independent tamper mutations under `--tamper`.

## Files

- `proof.md` — full theorems, proofs, tables, and primary-source comparisons
- `log.md` — chronological research log including sign/convention fixes caught by SymPy
- `verify.py`, `verify.sh` — independent SymPy / `mpmath` / `python-flint` Arb verifier and 19/19 tamper suite
- `data/theorem1_foster_chebyshev.json`, `data/theorem2_waveguide_array.json`, `data/theorem3_loss_fidelity.json`, `data/theorem4_literature_audit.json` — certified outputs
- `summary.json`, `check_output.txt`, `manifest.json` — canonical summary, verifier stdout, and SHA-256 inventory
- `trace/events.jsonl` — redacted research tool trajectory for this problem
