# Foster–Chebyshev Dispersion No-Go, Coupled-Array Overlapping Nonlocality, Dissipative Loss–Delay Bounds, and Spaceplate Literature Audit for PC-001951

**Problem:** [PC-1951 / PC-001951](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1951) (*Propagation-length compression in multimode waveguides and waveguide arrays*)
**Claim:** **partial result**

---

## 0. Scope, Prior Work, and Non-Overlap

The open question posed in the photonic nonlocality roadmap (`arXiv:2503.00519v2`, Section *Nonlocal metasurfaces for space compression*, Long, Guo & Fan, line 76 of `Contributions/Long/Long.tex`) asks:

> *Can we compress the propagation length in waveguide arrays or in multimode waveguides?*

Accepted prior submission `#7054` (QingyunQian, closed) treats a single narrowband homogeneous anisotropic insert of length $L = L_{\mathrm{eff}}/2$ between perfect electric conductor (PEC) walls for two modes ($\mathrm{TE}_{10}$ and $\mathrm{TE}_{01}$), reporting relative phase matching within $0.05\;\mathrm{rad}$ across $0.999 \le x \le 1.001$ (sampled error $0.00808\;\mathrm{rad}$ vs. reference drift $0.00525\;\mathrm{rad}$, differential group delays $13.258/\omega_0$ in the insert vs. $5.237/\omega_0$ in the reference) and explicitly leaving integrated realization, broader modal/array theory, dispersion bounds, insertion loss, and mode-conversion tolerances open.

### Delineation from Prior Literature and Accepted Issue `#7054`

This submission is strictly complementary to `#7054` and derives four exact, general analytical results together with certified SymPy, 80-dps `mpmath`, and `python-flint` Arb computations:

1. **Theorem 1 (Multimode Foster–Chebyshev dispersion no-go & exact delay-matching obstruction):** Applies to *all* $M \ge 2$ propagating modes, *all* compression ratios $R = L_{\mathrm{eff}}/L > 1$, and *all* passive causal lossless Herglotz–Foster anisotropic transformation-optics (TO) media realizing impedance-matched axial compression. It proves (i) exact first-order delay matching is achievable for $M = 2$ only with a strictly positive excess common delay $\tau_0 \ge L_{\mathrm{eff}}(R-1)(n_1^{-1} + n_2^{-1})/c_0$ and boosted transverse magnetic dispersion $\alpha_m \ge 2(R-1)(1 + (n_1 n_2)^{-1})$, and (ii) for *every* $M \ge 3$ distinct modes, exact first-order delay matching is unconditionally impossible, with a sharp closed-form Chebyshev lower bound attained to machine/Arb precision by an explicit causal Drude–Lorentz realization.
2. **Theorem 2 (Discrete multimode waveguide & coupled $N$-waveguide array bounds):** Formulates common-phase-invariant differential modal delay bounds and the core-index-corrected Chen–Monticone resonator phase budget (`arXiv:2012.08613`, Eq. `eq:trade-off-n`) for discrete step-index guided modes (explicitly distinguishing them from the continuum beam-displacement Shastri–Miller limit, `arXiv:2201.11340v2`), together with exact DST-I synthesis, exact Bessel spreading moments and tail bounds, high-precision SVD computation of Miller overlapping nonlocality $C_\varepsilon(\phi)$ (`arXiv:2209.03552` / `arXiv:2503.00519v2`, matching $C_{\mathrm{eff}}(\phi) \ge 4\phi/\pi$), exact evanescent-coupler dispersion sign ($\alpha_\kappa < 0$ for $\mathrm{Si}/\mathrm{SiO}_2$ slabs), the uniform infinite-array speed limit (contrasted with exact finite-array recurrence counterexamples such as $N=2$, $\phi=\pi+0.1$, $R \approx 32.42$), supermode delay-bandwidth bounds, and the MZI-mesh break-even footprint condition ($R = 0.204 < 1$ at $\phi = 4$ for $N = 16$).
3. **Theorem 3 (Passivity, insertion-loss, crosstalk fidelity, and dissipative Fano/Fabry–Pérot ceilings):** Relaxes unitarity to arbitrary passive sub-unitary $T(\omega) = S_{21}(\omega)$ with $T^\dagger T \preceq I_M$, establishing exact operator-norm and modal-interference fidelity bounds, and proves the exact global maximum group delay over *all* detunings $\Delta\omega \in \mathbb{R}$ and *all* radiative coupling rates $\gamma_r > 0$ (both overcoupled and undercoupled) at fixed minimum power transmittance $T_{\min}$ and intrinsic loss rate $\gamma_i = \omega_0/(2Q_i)$, yielding the strict chain Fano($N_r=1$) $>$ Fano($N_r=10$) $>$ Beer–Lambert $>$ Fabry–Pérot($N_r=1$); applied to the common-phase-invariant differential delay $\Delta\tau = 1.253\;\mathrm{fs}$ of Pagé's $\mathrm{NA}=0.017$ spaceplate (`arXiv:2106.12106`), this gives $Q_i \ge 1.957$ (positive-delay single Fano).
4. **Theorem 4 (Certified audit of published spaceplate literature & 25-layer TMM verification):** Independently audits all 7 rows of Table 1 in Shastri et al. (`arXiv:2201.11340v2`), reverse-engineering the exact unrounded background-index and bandwidth inputs behind rows $b_2$, $b_3$, and $d$; evaluates the exact 25-layer $\mathrm{Si}/\mathrm{SiO}_2$ metamaterial stack of Reshef et al. (`arXiv:2002.06791v1`, Table `TAB:layers`) by two independent transfer-matrix formulations (revealing $22.62\;\mathrm{dB}$ peak TE insertion loss); audits Chen–Monticone performance factors $\mathrm{PF} = \mathrm{NA}^2 L_{\mathrm{eff}}/\lambda_0$ across Guo (`arXiv:2003.06918`), Pagé (`arXiv:2106.12106`), and Díaz-Fernández (`arXiv:2403.04425`); identifies the calcite $o$-ray inconsistency in `arXiv:2002.06791v1` line 157; and documents the truncated DOI typo for `Miller:2023` in `arXiv:2503.00519v2` (`references.bib` line 5272: `10.1126/science.ade339` $\to$ `10.1126/science.ade3395`).

No claim is made of fabricating a broadband integrated multimode compressor or settling general microstructural realizability in non-homogeneous waveguides; therefore this submission is strictly classified as a **partial result**.

---

## 1. Conventions and State-Space Setup

All harmonic fields use the physics time convention $e^{-i\omega t}$ with forward propagation along $+z$ given by $e^{+i\beta(\omega) z}$ ($\operatorname{Re}\beta > 0$, $\operatorname{Im}\beta \ge 0$ for passive media). In this convention:

- A causal linear response has poles strictly in the lower half-plane $\operatorname{Im}\omega < 0$ (and lossless real-axis poles approached from $\operatorname{Im}\omega > 0$).
- Physical modal phase is $\phi_m(\omega) = \arg t_m(\omega)$ and group delay is $\tau_m(\omega) = \partial_\omega \phi_m(\omega) = \operatorname{Im}\bigl(t_m'(\omega)/t_m(\omega)\bigr)$.
- A lossy passive isotropic medium has $\operatorname{Im} n(\omega) > 0$.
- For a target propagation length $L_{\mathrm{eff}} > L > 0$ and compression ratio $R := L_{\mathrm{eff}}/L > 1$, the reference $M$-mode lossless guide has real propagation constants $\beta_1^{(0)}(\omega) > \beta_2^{(0)}(\omega) > \dots > \beta_M^{(0)}(\omega) > 0$ with normalized modal indices $n_m := \beta_m^{(0)}(\omega_c)/k_0 \in (0, 1]$, where $k_0 = \omega_c/c_0$ (vacuum-core reference; for core index $n_b$, replace $c_0 \to c_b = c_0/n_b$ and $k_0 \to k_b = n_b k_0$ when applying to a dielectric core).
- A lossless passive reciprocal/matched one-port or all-pass channel $t_m(\omega)$ with $|t_m(\omega)| = 1$ on $\mathbb{R}$ admits a causal Blaschke–inner factorization
  $$t_m(\omega) = e^{i\omega(\tau_{m,\infty} + L/c_0)} \prod_j \frac{\omega - z_{m,j}^*}{\omega - z_{m,j}}, \qquad \tau_{m,\infty} \ge 0,\quad \operatorname{Im} z_{m,j} < 0.$$
  Writing $z_{m,j} = a_j - i b_j$ with $b_j > 0$, its phase is $-2\arctan\bigl(b_j/(\omega - a_j)\bigr)$ (up to a constant), so its group delay is identically
  $$\tau_m(\omega) = \frac{L}{c_0} + \tau_{m,\infty} + \sum_j \frac{2 b_j}{(\omega - a_j)^2 + b_j^2} \ge \frac{L}{c_0}.$$
  This exact identity is verified symbolically in `verify.py`. Note that causality alone allows perfect broadband phase matching $\phi_m(\omega) = \beta_m^{(0)}(\omega) L_{\mathrm{eff}} + \phi_0(\omega)$ whenever $\tau_m^{(0)}(\omega) + \phi_0'(\omega) \ge L/c_0$ for all $m$. Genuine obstructions arise from the *physical constitutive dispersion* (Theorem 1), *finite delay-bandwidth and overlapping-nonlocality capacity* (Theorem 2), and *intrinsic dissipation/passivity* (Theorem 3).

---

## 2. Theorem 1 — Foster–Chebyshev Dispersion No-Go for Multimode Transformation-Optics Compressors

### Statement

Let a uniform air-filled rectangular PEC waveguide (width $a$, transverse wavenumbers $k_{x,m} = m\pi/a$, $m = 1, \dots, M$, $k_{x,M} < k_0$) carry $M \ge 2$ propagating $\mathrm{TE}_{m0}$ modes ($E_y, H_x, H_z$) with reference dispersion $\beta_m^{(0)}(\omega) = \sqrt{\omega^2/c_0^2 - k_{x,m}^2}$ and modal phase indices $n_m = \beta_m^{(0)}(\omega_c)/k_0$ satisfying $1 > n_1 > n_2 > \dots > n_M > 0$.

Suppose a compression insert of length $L = L_{\mathrm{eff}}/R$ ($R > 1$) is filled with a causal, passive, lossless, spatially local orthotropic medium whose principal permittivity/permeability components $\varepsilon_y(\omega), \mu_x(\omega), \mu_z(\omega)$ admit a Nevanlinna–Herglotz (Foster) representation on a transparency window containing $\omega_c$:
$$\chi(\omega) = \chi_\infty + \int_{[0,\infty)} \frac{d\sigma(s)}{s - \omega^2}, \qquad \chi_\infty \ge 1,\quad d\sigma(s) \ge 0,$$
and satisfies the exact impedance-matched transformation-optics axial-compression conditions at $\omega_c$:
$$\varepsilon_y(\omega_c) = \mu_x(\omega_c) = R, \qquad \mu_z(\omega_c) = \frac{1}{R}$$
(the dual statement for $\mathrm{TM}$ modes replaces $(\varepsilon_y, \mu_x, \mu_z)$ with $(\mu_y, \varepsilon_x, \varepsilon_z)$). Define the logarithmic dispersions $\alpha_e := \omega_c\varepsilon_y'(\omega_c)/\varepsilon_y(\omega_c)$, $\alpha_m := \omega_c\mu_x'(\omega_c)/\mu_x(\omega_c)$, and $\alpha_z := \omega_c\mu_z'(\omega_c)/\mu_z(\omega_c)$.

Then:

1. **(Exact modal matching & zero reflection at $\omega_c$):** For all $m = 1, \dots, M$, the exact dispersion is $\beta_m^2(\omega) = (\omega/c_0)^2\varepsilon_y(\omega)\mu_x(\omega) - k_{x,m}^2 \mu_x(\omega)/\mu_z(\omega)$, giving $\beta_m(\omega_c) = R\beta_m^{(0)}(\omega_c)$, exact phase matching $\beta_m(\omega_c)L = \beta_m^{(0)}(\omega_c)L_{\mathrm{eff}}$, exact wave-impedance matching $Z_m(\omega_c) = \omega_c\mu_0\mu_x(\omega_c)/\beta_m(\omega_c) = Z_m^{(0)}(\omega_c)$, and zero mode conversion at the PEC walls.
2. **(Universal Herglotz–Foster inequality):** Every Herglotz–Foster constituent satisfies $\omega\chi'(\omega) \ge 0$ and
   $$\omega\chi'(\omega) - 2\bigl(1 - \chi(\omega)\bigr) = 2(\chi_\infty - 1) + \int_{[0,\infty)} \frac{2s}{(s - \omega^2)^2}\,d\sigma(s) \ge 0.$$
   Hence $\alpha_e \ge 0$, $\alpha_m \ge 0$, and—because $\mu_z(\omega_c) = 1/R < 1$—
   $$\alpha_z \ge 2\left(\frac{1}{\mu_z(\omega_c)} - 1\right) = 2(R - 1) > 0,$$
   with equality iff $\mu_z(\omega) = 1 - (1 - R^{-1})(\omega_c/\omega)^2$ (a single lossless Drude pole at $s = 0$ with $\chi_\infty = 1$).
3. **(Exact excess group delay):** Letting $\Delta\tau_m(\omega_c) := L\beta_m'(\omega_c) - L_{\mathrm{eff}}\beta_m^{(0)\prime}(\omega_c)$,
   $$\Delta\tau_m(\omega_c) = \frac{L_{\mathrm{eff}}}{2c_0}\left[\frac{\alpha_e + \alpha_z}{n_m} + (\alpha_m - \alpha_z)\,n_m\right].$$
4. **(Exact $M = 2$ delay-matching threshold):** Exact first-order relative delay matching $\Delta\tau_1(\omega_c) = \Delta\tau_2(\omega_c) = \tau_0$ is attainable if and only if $\alpha_m - \alpha_z = (\alpha_e + \alpha_z)/(n_1 n_2)$, which forces
   $$\alpha_m \ge 2(R - 1)\!\left(1 + \frac{1}{n_1 n_2}\right), \qquad \tau_0 \ge \frac{L_{\mathrm{eff}}(R - 1)}{c_0}\!\left(\frac{1}{n_1} + \frac{1}{n_2}\right).$$
5. **(Exact $M \ge 3$ Chebyshev impossibility bound):** For *every* $M \ge 3$ distinct modes, exact first-order delay matching is impossible. For *every* common delay offset $\tau_0 \in \mathbb{R}$ and *every* passive causal lossless choice of $(\varepsilon_y, \mu_x, \mu_z)$ satisfying the hypotheses,
   $$\max_{1 \le m \le M} \bigl|\Delta\tau_m(\omega_c) - \tau_0\bigr| \ge \frac{L_{\mathrm{eff}}(R - 1)}{2c_0} \max_{1 < k < M} \frac{(n_1 - n_k)(n_k - n_M)}{n_1 n_k n_M} > 0.$$
   Moreover, this lower bound is **sharp**: it is attained identically (for any triple, or when the single maximizing $n_k$ dominates) by the explicit causal passive medium $\varepsilon_y \equiv R$ ($\alpha_e = 0$), Drude $\mu_z(\omega) = 1 - (1 - R^{-1})(\omega_c/\omega)^2$ ($\alpha_z = 2(R-1)$), and single-pole Lorentz $\mu_x(\omega) = 1 + f_L/(\omega_1^2 - \omega^2)$ tuned to $\mu_x(\omega_c) = R$ and $\alpha_m = \alpha_z\bigl(1 + (n_1 n_M)^{-1}\bigr)$:
   $$\frac{\omega_1}{\omega_c} = \sqrt{1 + \frac{2(R - 1)}{R\alpha_m}}, \qquad \frac{f_L}{\omega_c^2} = (R - 1)\!\left(\frac{\omega_1^2}{\omega_c^2} - 1\right).$$

### Proof

**(1)** From Maxwell's curl equations with $e^{i\beta z - i\omega t}$ and $\partial_y = 0$, $H_x = -\beta E_y/(\omega\mu_0\mu_x)$ and $H_z = \partial_x E_y/(i\omega\mu_0\mu_z)$. Substituting into $\partial_z H_x - \partial_x H_z = -i\omega\varepsilon_0\varepsilon_y E_y$ and using $\partial_x^2 E_y = -k_{x,m}^2 E_y$ gives $\beta_m^2 = (\omega/c_0)^2\varepsilon_y\mu_x - k_{x,m}^2\mu_x/\mu_z$. Plugging $\varepsilon_y = \mu_x = R$ and $\mu_z = 1/R$ yields $\beta_m(\omega_c) = R\beta_m^{(0)}(\omega_c)$ and $Z_m(\omega_c) = \omega_c\mu_0 R/(R\beta_m^{(0)}(\omega_c)) = Z_m^{(0)}(\omega_c)$. The tangential field $E_y \propto \sin(m\pi x/a)$ matches mode-by-mode at the interface and vanishes on $x = 0, a$.

**(2)** Differentiating the Herglotz–Foster integral (valid away from the support of $\sigma$) gives $\omega\chi'(\omega) = \int_{[0,\infty)} \frac{2\omega^2}{(s-\omega^2)^2}\,d\sigma(s) \ge 0$. Adding $2\chi(\omega) - 2 = 2(\chi_\infty - 1) + \int \frac{2(s - \omega^2)}{(s-\omega^2)^2}\,d\sigma(s)$ cancels the $-\omega^2$ term and leaves $2(\chi_\infty - 1) + \int \frac{2s}{(s-\omega^2)^2}\,d\sigma(s) \ge 0$ (verified symbolically in `verify.py`). Dividing by $\mu_z(\omega_c) = 1/R$ gives $\alpha_z \ge 2(R - 1)$, with equality iff $\chi_\infty = 1$ and $\sigma$ is supported solely at $s = 0$.

**(3)** Differentiating $\beta_m^2(\omega)$ at $\omega_c$ gives
$$2\beta_m\beta_m' = \frac{2\omega_c}{c_0^2} R^2\!\left(1 + \frac{\alpha_e + \alpha_m}{2}\right) - \frac{k_{x,m}^2 R^2}{\omega_c}(\alpha_m - \alpha_z).$$
Using $L\beta_m' = (L_{\mathrm{eff}}/R)\beta_m'$, $\beta_m(\omega_c) = R\beta_m^{(0)}(\omega_c)$, $L_{\mathrm{eff}}\beta_m^{(0)\prime} = L_{\mathrm{eff}}\omega_c/(c_0^2\beta_m^{(0)})$, $k_{x,m}^2 = k_0^2 - (\beta_m^{(0)})^2$, and $n_m = \beta_m^{(0)}/k_0$ yields
$$\Delta\tau_m(\omega_c) = \frac{L_{\mathrm{eff}}}{2c_0}\left[\frac{\alpha_e + \alpha_m}{n_m} - \frac{1 - n_m^2}{n_m}(\alpha_m - \alpha_z)\right] = \frac{L_{\mathrm{eff}}}{2c_0}\left[\frac{\alpha_e + \alpha_z}{n_m} + (\alpha_m - \alpha_z)n_m\right].$$

**(4)** Setting $\Delta\tau_1(\omega_c) = \Delta\tau_2(\omega_c)$ yields $(\alpha_e + \alpha_z)(n_1^{-1} - n_2^{-1}) = (\alpha_m - \alpha_z)(n_2 - n_1)$, so $\alpha_m - \alpha_z = (\alpha_e + \alpha_z)/(n_1 n_2) > 0$. Substituting back gives $\tau_0 = \frac{L_{\mathrm{eff}}}{2c_0}(\alpha_e + \alpha_z)(n_1^{-1} + n_2^{-1})$. Applying $\alpha_e \ge 0$ and $\alpha_z \ge 2(R-1)$ yields both inequalities.

**(5)** Define $g(n) := c_1/n + B n$ with $c_1 := \alpha_e + \alpha_z \ge 2(R-1) > 0$ and $B := \alpha_m - \alpha_z \in \mathbb{R}$. Since $g''(n) = 2c_1/n^3 > 0$, $g$ is strictly convex on $(0, \infty)$. Consider any triple $n_M < n_k < n_1$. For any affine constant $t \in \mathbb{R}$, denote $e_j := g(n_j) - t$. By strict convexity, $g(n_k)$ lies strictly below the secant joining $(n_M, g(n_M))$ and $(n_1, g(n_1))$: writing $n_k = (1-\lambda)n_M + \lambda n_1$ with $\lambda = (n_k - n_M)/(n_1 - n_M) \in (0,1)$,
$$\max(e_1, e_M) - e_k \ge (1-\lambda)e_M + \lambda e_1 - e_k = c_1\left(\frac{1-\lambda}{n_M} + \frac{\lambda}{n_1} - \frac{1}{n_k}\right) = c_1 \frac{(n_1 - n_k)(n_k - n_M)}{n_1 n_k n_M}.$$
Because $2\max(|e_1|, |e_k|, |e_M|) \ge \max(e_1, e_M) - e_k$, dividing by $2$, multiplying by $L_{\mathrm{eff}}/(2c_0)$, using $c_1 \ge 2(R-1)$, and taking $\max_{1 < k < M}$ yields the stated bound. When $B = c_1/(n_1 n_M)$, $g(n_1) = g(n_M)$ (Chebyshev equioscillation), and since $g$ is strictly convex on $[n_M, n_1]$, its unique minimum on $[n_M, n_1]$ lies inside $(n_M, n_1)$, so $\max_m |g(n_m) - t^*|$ equals exactly $\frac{1}{2}(g(n_1) - \min_k g(n_k)) = \frac{c_1}{2}\max_k \frac{(n_1 - n_k)(n_k - n_M)}{n_1 n_k n_M}$. The Lorentz–Drude realization achieves $\alpha_e = 0$ (quasistatic limit $\omega_1 \to \infty$ of a positive high-index dielectric $\varepsilon_y = R$), $\alpha_z = 2(R-1)$ (Drude $\mu_z$), and solves $f_L/(\omega_1^2 - \omega_c^2) = R - 1$ together with $2\omega_c^2 f_L/(R(\omega_1^2 - \omega_c^2)^2) = \alpha_m$ to give the stated $(\omega_1, f_L)$ with $\omega_1 > \omega_c$ strictly above the operating band. $\square$

*Remark (non-impedance-matched relaxation):* If impedance matching is dropped, one may satisfy $\varepsilon_y\mu_x = R^2$ and $\mu_x/\mu_z = R^2$ with $\mu_z \ge 1$ only by forcing $\mu_x \ge R^2$, which makes $\alpha_z \ge 0$ rather than $2(R-1)$—at the expense of a large interface impedance mismatch $Z_m/Z_m^{(0)} = \mu_x/R \ge R$ (power reflectance $|r|^2 = ((R-1)/(R+1))^2$ per interface, e.g., $44.4\%$ per interface at $R = 5$) unless additional broadband anti-reflection sections are inserted.

### Certified Arb Benchmarks (`data/theorem1_foster_chebyshev.json`)

For air-filled $\mathrm{TE}_{m0}$ guides of width $a = 2\lambda_c$ ($M = 3$, $n_1 = \sqrt{15}/4$, $n_2 = \sqrt{3}/2$, $n_3 = \sqrt{7}/4$) and $a = 3\lambda_c$ ($M = 5$, $n_m = \sqrt{1 - m^2/36}$), 80-dps `python-flint` Arb evaluation gives (delays in units of $L_{\mathrm{eff}}/c_0$; half-bandwidths for first-order phase tolerance $0.05\;\mathrm{rad}$ at $L_{\mathrm{eff}} = 10\lambda_c$; exact finite-band relative phase error $E_{\mathrm{rel}} = \frac{1}{2}(\max_m \tilde{\phi}_m - \min_m \tilde{\phi}_m)$ at $x = \omega/\omega_c = 1.001$):

| Case | $R$ | $k^*$ | Lower bound $\Delta\tau_{\mathrm{err}}$ | Naive Drude-$\mu_z$ ($\alpha_m=0$) | Naive/Opt | Ref. DGD span | Half-BW opt ($0.05\;\mathrm{rad}$) | Exact $E_{\mathrm{rel}}(1.001)$ opt | Exact $E_{\mathrm{rel}}(1.001)$ naive |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $M=3, a=2\lambda_c$ | 2 | 2 | `0.018853052540` | `0.392935170917` | `20.842x` | `0.479062333048` | `0.0422093300` | `0.0012710446` | `0.0245273556` |
| $M=3, a=2\lambda_c$ | 5 | 2 | `0.075412210161` | `1.571740683668` | `20.842x` | `0.479062333048` | `0.0105523325` | `0.0054401918` | `0.0973279013` |
| $M=3, a=2\lambda_c$ | 10 | 2 | `0.169677472863` | `3.536416538253` | `20.842x` | `0.479062333048` | `0.0046899256` | `0.0136041006` | `0.2161218133` |
| $M=5, a=3\lambda_c$ | 2 | 4 | `0.057042734563` | `0.614062730292` | `10.765x` | `0.794882961792` | `0.0139505008` | `0.0038318477` | `0.0382768836` |
| $M=5, a=3\lambda_c$ | 5 | 4 | `0.228170938251` | `2.456250921166` | `10.765x` | `0.794882961792` | `0.0034876252` | `0.0163541479` | `0.1516815320` |

In all five cases the causal Lorentz–Drude realization attains the Chebyshev lower bound identically (residual $< 10^{-70}$). For $M = 3, R = 2$ ($a = 2\lambda_c$), the optimal Lorentz pole sits at $\omega_1/\omega_c = 1.0932532595823$ with $f_L/\omega_c^2 = 0.19520268958726$ (strictly transparent and positive-index across $x \in [0.99, 1.01]$), reducing the delay mismatch by $20.842\times$ relative to a nondispersive $\mu_x = R$ core with Drude $\mu_z$. For the $M = 2$ subcase ($\mathrm{TE}_{10}, \mathrm{TE}_{20}$ at $a = 2\lambda_c, R = 2$), exact zero-DGD matching requires $\alpha_m \ge 4.3851391759998$ and common excess delay $\tau_0/(L_{\mathrm{eff}}/c_0) \ge 2.1874960973679$ (verified to residual $3.36 \times 10^{-80}$).

---

## 3. Theorem 2 — Guided-Wave Bandwidth Limits and Coupled $N$-Waveguide Array Overlapping Nonlocality

### Statement

**(a) Discrete multimode slab waveguide (differential modal delay & core-index resonator phase budget).**
Consider a step-index multimode waveguide with dispersionless core index $n_b$, cladding index $n_{\mathrm{cl}}$, core wave speed $c_b = c_0/n_b$, core wavelength $\lambda_c = \lambda_0/n_b$, and guided modes $m = 1, \dots, M$ with bounce angles $\theta_m = \arcsin(k_{\perp,m}/k_b)$ and numerical apertures $0 \le \mathrm{NA}_1 < \dots < \mathrm{NA}_M \le \mathrm{NA}_{\mathrm{wg}} \le \sqrt{n_b^2 - n_{\mathrm{cl}}^2}$ ($\mathrm{NA}_m = n_b \sin\theta_m$). When the target transfer $U(\omega) = e^{i\phi_0(\omega)}\operatorname{diag}\bigl(e^{i\beta_m^{(0)}(\omega)L_{\mathrm{eff}}}\bigr)$ is specified only up to an arbitrary common phase $e^{i\phi_0(\omega)}$:
- **(Differential modal delay & bandwidth):** Unlike a free-space spaceplate supporting a continuous angular spectrum (where a laterally localized wavepacket at angle $\theta_M$ must undergo physical transverse displacement $\Delta s_M = (L_{\mathrm{eff}} - L)\tan\theta_M$), discrete guided modes impose **no** beam-displacement condition; only the differential modal phases $L_{\mathrm{eff}}(\beta_m^{(0)} - \beta_1^{(0)})$ and differential group delays
  $$\Delta\tau_{M,1}^{(0)} = L_{\mathrm{eff}}\bigl(\beta_M^{(0)\prime}(\omega_c) - \beta_1^{(0)\prime}(\omega_c)\bigr) = \frac{L_{\mathrm{eff}}}{c_b}\left(\frac{1}{\cos\theta_M} - \frac{1}{\cos\theta_1}\right) = \frac{L_{\mathrm{eff}}}{c_b}\left(\frac{1}{\sqrt{1 - \mathrm{NA}_M^2/n_b^2}} - \frac{1}{\sqrt{1 - \mathrm{NA}_1^2/n_b^2}}\right)$$
  are prescribed. In particular, two nearly degenerate modes ($\mathrm{NA}_M \to \mathrm{NA}_1$) require vanishing differential delay $\Delta\tau_{M,1}^{(0)} \to 0$ regardless of $R$ or $\mathrm{NA}_M$. Vacuum causality ($\tau_1 \ge L/c_0$) forces only $\tau_M - L/c_0 \ge \Delta\tau_{M,1}^{(0)}$. Under the *additional* bare-core baseline assumption $\tau_1 = L/(c_b\cos\theta_1)$ (mode $1$ neither advanced below its bare-core transit nor delayed) and a bare-core background guide of length $L$, the remaining excess differential delay to synthesize is $\Delta\tau_{\mathrm{diff}} = (R - 1)\frac{L}{c_b}(\sec\theta_M - \sec\theta_1)$. Any delay-bandwidth ceiling $\Delta\tau_{\mathrm{diff}}\Delta\omega \le \kappa$ then gives
  $$\frac{\Delta\omega}{\omega_c} \le \frac{\kappa}{2\pi(R - 1)(L/\lambda_c)}\left(\frac{1}{\sqrt{1 - \mathrm{NA}_M^2/n_b^2}} - \frac{1}{\sqrt{1 - \mathrm{NA}_1^2/n_b^2}}\right)^{-1}$$
  (e.g., $\kappa = 2$ for a single causal resonance supplying $\Delta\tau_{\mathrm{diff}}$), and for a transversely invariant (mode-decoupled, $z$-layered/graded) TE dielectric insert obeying Miller's angle-scaled 1D limit $\kappa_M = \frac{\pi}{\sqrt{3}}\frac{L}{\lambda_c}\frac{\eta_{\max}}{\cos\theta_M}$ with $\eta_{\max} = |\varepsilon_{\max} - \varepsilon_{\min}|/n_b^2$,
  $$\frac{\Delta\omega}{\omega_c} \le \frac{\eta_{\max}}{2\sqrt{3}(R - 1)\bigl(1 - \cos\theta_M/\cos\theta_1\bigr)},$$
  both of which diverge as $\mathrm{NA}_M \to \mathrm{NA}_1$. By contrast, the Shastri–Miller beam-displacement formula $\Delta T_M = \frac{L}{v_{gx,M}\cos\theta_M}\max(R\sin\theta_M - v_{gx,M}/c_b, 0)$ (`arXiv:2201.11340v2`, Eqs. (2)–(3)) applies **only** to the continuum wavepacket limit (a dense spectrum spanning $[0, \mathrm{NA}_{\mathrm{wg}}]$ with prescribed lateral shift $\Delta s_M$), not to discrete guided modes.
- **(Resonator phase-budget condition with core index $n_b$):** For $n$ cascaded single-pass resonators providing a monotonic (unwrapped) total phase range $\le n\pi$ (`arXiv:2012.08613`, Eq. `eq:trade-off-n`), covering the discrete modes $1, \dots, M$ up to the highest covered mode $\mathrm{NA}_M$ (without modulo-$2\pi$ wrapping) requires the exact differential phase span bound
  $$\frac{2 L_{\mathrm{eff}}}{\lambda_0}\left(\sqrt{n_b^2 - \mathrm{NA}_1^2} - \sqrt{n_b^2 - \mathrm{NA}_M^2}\right) \le n,$$
  whose paraxial expansion ($\mathrm{NA}_M \ll n_b$) gives the necessary condition
  $$\frac{L_{\mathrm{eff}}}{\lambda_0}\frac{\mathrm{NA}_M^2 - \mathrm{NA}_1^2}{n_b} \le n$$
  (strictly weaker than the exact square-root condition because $x \mapsto \sqrt{n_b^2 - x}$ is strictly concave).

**(b) Coupled $N$-waveguide array (exact DST-I synthesis, Bessel spreading, Miller overlapping nonlocality, and evanescent-coupler bandwidth bound).**
Consider a uniform nearest-neighbor coupled array of $N$ identical single-mode waveguides under tight-binding coupled-mode theory:
$$-i\frac{d\mathbf{a}}{dz} = (\beta_0(\omega) I_N + \kappa_c(\omega) A_N)\mathbf{a}, \qquad (A_N)_{j,\ell} = \delta_{j,\ell+1} + \delta_{j,\ell-1}, \qquad \kappa_c > 0.$$
Define the dimensionless propagation parameter $\phi := \kappa_c(\omega_c) L_{\mathrm{eff}}$ and target unitary $U_N(\phi) := e^{i\phi A_N}$ (removing the common phase $e^{i\beta_0 L_{\mathrm{eff}}}$). Then:

1. **(Exact monochromatic synthesis):** The DST-I matrix $(Q_N)_{j,m} = \sqrt{\frac{2}{N+1}}\sin\!\bigl(\frac{jm\pi}{N+1}\bigr)$ ($j, m = 1, \dots, N$) satisfies $Q_N^T = Q_N$, $Q_N^2 = I_N$, and diagonalizes $U_N(\phi)$ identically:
   $$U_N(\phi) = Q_N \operatorname{diag}\!\Bigl(e^{2i\phi\cos(m\pi/(N+1))}\Bigr)_{m=1}^N Q_N.$$
   Thus exact lossless single-frequency compression at *arbitrary* $R$ is realizable via DST-I $\to$ $N$ uncoupled phase shifters (differential span $\Delta\Phi_{\mathrm{span}} = 4\phi\cos\frac{\pi}{N+1}$) $\to$ DST-I, or via an $N$-layer Reck/Clements MZI mesh of length $L_{\mathrm{mesh}} \approx 2N\ell_{\mathrm{MZI}} + L_{\mathrm{ps}}$ (giving compression $R > 1$ only when $L_{\mathrm{eff}} > L_{\mathrm{mesh}}$).
2. **(Exact infinite-array impulse response, moments, and unconditional tail bound):** As $N \to \infty$ (bulk site $j, \ell \in \mathbb{Z}$), $U_{j,\ell}(\phi) = i^{|j-\ell|} J_{|j-\ell|}(2\phi)$ satisfies exact Parseval unitarity $J_0^2 + 2\sum_{r=1}^\infty J_r^2 = 1$, exact second moment $2\sum_{r=1}^\infty r^2 J_r(2\phi)^2 = 2\phi^2$, and the unconditional tail ceiling
   $$|J_r(2\phi)| \le \frac{\phi^r}{r!}\exp\!\left(\frac{\phi^2}{r+1}\right) \qquad \forall\, r \ge 0,\; \phi > 0.$$
3. **(Miller overlapping nonlocality bound):** For an even cut separating waveguides $\{1,\dots,N/2\}$ and $\{N/2+1,\dots,N\}$, let $U_{\mathrm{LR}}$ be the $N/2 \times N/2$ off-diagonal quadrant and $C_\varepsilon(\phi) := 2\operatorname{rank}_\varepsilon(U_{\mathrm{LR}})$ (by reciprocity $U_{\mathrm{RL}} = U_{\mathrm{LR}}^T$). Since $\|U_{\mathrm{LR}}\|_2 \le \|U_N(\phi)\|_2 = 1$,
   $$\|U_{\mathrm{LR}}\|_F^2 \le r_\varepsilon + \bigl(\tfrac{N}{2} - r_\varepsilon\bigr)\varepsilon^2 \implies C_\varepsilon(\phi) \ge 2\frac{\|U_{\mathrm{LR}}\|_F^2 - (N/2)\varepsilon^2}{1 - \varepsilon^2}.$$
   In the bulk limit $N \to \infty$, $\|U_{\mathrm{LR}}\|_F^2 = \sum_{r=1}^\infty r J_r(2\phi)^2 \sim \frac{2\phi}{\pi}$ as $\phi \to \infty$, so the effective overlapping nonlocality grows linearly with compressed length: $C_{\mathrm{eff}}(\phi) := 2\|U_{\mathrm{LR}}\|_F^2 \sim 4\phi/\pi$.
4. **(Infinite-array speed limit, finite-array recurrences & supermode delay-bandwidth bound):** In a *uniform infinite* nearest-neighbor array ($N \to \infty$) with constant coupling $0 < \kappa \le \kappa_{\max}$, matching $e^{i\kappa L A_\infty} = e^{i\theta_0} e^{i\phi A_\infty}$ forces $R = L_{\mathrm{eff}}/L \le \kappa_{\max}/\kappa_c$ (and allowing arbitrary $z$-dependent nearest-neighbor couplings $|\kappa_j(z)| \le \kappa_{\max}$ still forces $R \le \sqrt{2}\kappa_{\max}/\kappa_c$ via the second moment in (b.2)). **This speed limit does not hold for arbitrary finite arrays at a single frequency**, because boundary reflections produce exact recurrences (phase wrapping modulo $2\pi$ across the discrete spectrum): for example, at $N = 2$ ($A_2 = \sigma_x$), $U_2(\pi + 0.1) = e^{i\pi} U_2(0.1)$ equals a length with $\phi = 0.1$ up to common phase $e^{i\pi} = -1$, achieving $R = (\pi + 0.1)/0.1 = 10\pi + 1 \approx 32.41592654$ at $\kappa = \kappa_c$ (and similarly for $N = 3$, $U_3(\sqrt{2}\pi + 0.1) = U_3(0.1)$ gives $R = 10\sqrt{2}\pi + 1 \approx 45.42882938$). Independently of common phase, in a DST + phase-shifter realization matching first-order supermode dispersion with logarithmic coupling dispersion $\alpha_\kappa := \omega_c\kappa_c'(\omega_c)/\kappa_c(\omega_c)$, the required differential supermode group delay is $\Delta\tau_{\mathrm{super}} = 4\phi|\alpha_\kappa|\cos\bigl(\frac{\pi}{N+1}\bigr)/\omega_c$, yielding
   $$\frac{\Delta\omega}{\omega_c} \le \frac{\kappa}{4\phi|\alpha_\kappa|\cos\!\bigl(\pi/(N+1)\bigr)},$$
   with $\kappa = 2$ (single-resonance phase shifters) or $\kappa = \frac{\pi}{\sqrt{3}}\frac{L_{\mathrm{ps}}}{\lambda_b}\eta_{\max}$ (Miller limit on phase-shifter bank length $L_{\mathrm{ps}}$).

### Proof

**(a)** For a dispersionless-core step-index slab, $k_{z,m}(\omega) = k_b\cos\theta_m = (\omega/c_0)\sqrt{n_b^2 - \mathrm{NA}_m^2}$, so removing any common phase $e^{i\phi_0(\omega)}$ leaves the differential modal phase $\Delta\phi_{1,M}(\omega) = L_{\mathrm{eff}}(k_{z,1} - k_{z,M})$ and differential group delay $\Delta\tau_{M,1}^{(0)} = \partial_\omega\Delta\phi_{1,M}|_{\omega_c} = \frac{L_{\mathrm{eff}}}{c_b}(\sec\theta_M - \sec\theta_1)$. Since causality enforces $\tau_1 \ge L/c_0$, we have $\tau_M - L/c_0 \ge \Delta\tau_{M,1}^{(0)}$ unconditionally; subtracting the bare-core differential delay $\frac{L}{c_b}(\sec\theta_M - \sec\theta_1)$ under the baseline assumption $\tau_1 = L/(c_b\cos\theta_1)$ leaves $\Delta\tau_{\mathrm{diff}} = \frac{(R-1)L}{c_b\cos\theta_M}(1 - \cos\theta_M/\cos\theta_1)$. Applying $\Delta\tau_{\mathrm{diff}}\Delta\omega \le \kappa$ with $\omega_c = 2\pi c_b/\lambda_c$ yields the single-resonance bound, and inserting Miller's angle-scaled limit $\kappa_M = \frac{\pi}{\sqrt{3}}\frac{L}{\lambda_c}\frac{\eta_{\max}}{\cos\theta_M}$ cancels $L/\cos\theta_M$ to give $\frac{\Delta\omega}{\omega_c} \le \frac{\eta_{\max}}{2\sqrt{3}(R-1)(1 - \cos\theta_M/\cos\theta_1)}$. (The Shastri–Miller beam-displacement formula of `arXiv:2201.11340v2`, Eqs. (2)–(3), additionally enforces the continuous lateral-shift condition $\partial\phi/\partial k_\perp = (L_{\mathrm{eff}} - L)\tan\theta$, which is absent for discrete guided modes.) For the resonator phase budget, imposing $\Delta\phi_{1,M} = \frac{2\pi L_{\mathrm{eff}}}{\lambda_0}(\sqrt{n_b^2 - \mathrm{NA}_1^2} - \sqrt{n_b^2 - \mathrm{NA}_M^2}) \le n\pi$ and dividing by $\pi$ gives the exact condition; by the mean value theorem applied to the strictly concave function $x \mapsto \sqrt{n_b^2 - x}$ on $[\mathrm{NA}_1^2, \mathrm{NA}_M^2]$, $\sqrt{n_b^2 - \mathrm{NA}_1^2} - \sqrt{n_b^2 - \mathrm{NA}_M^2} = \frac{\mathrm{NA}_M^2 - \mathrm{NA}_1^2}{2\sqrt{n_b^2 - \xi}} > \frac{\mathrm{NA}_M^2 - \mathrm{NA}_1^2}{2n_b}$ for $\xi \in (\mathrm{NA}_1^2, \mathrm{NA}_M^2)$, yielding the strictly weaker paraxial necessary condition $\frac{L_{\mathrm{eff}}}{\lambda_0}\frac{\mathrm{NA}_M^2 - \mathrm{NA}_1^2}{n_b} \le n$. (If modulo-$2\pi$ phase wrapping is permitted for monochromatic discrete modes, only $\beta_m^{(0)}L_{\mathrm{eff}} \bmod 2\pi$ is constrained.)

**(b.1)** Direct substitution verifies $(A_N Q_N)_{j,m} = 2\cos\frac{m\pi}{N+1}(Q_N)_{j,m}$ using $\sin\frac{(j-1)m\pi}{N+1} + \sin\frac{(j+1)m\pi}{N+1} = 2\cos\frac{m\pi}{N+1}\sin\frac{jm\pi}{N+1}$ and $\sin 0 = \sin(m\pi) = 0$. Orthogonality and symmetry give $Q_N^2 = I_N$, yielding the exact spectral factorization.

**(b.2)** From the Jacobi–Anger generating function $e^{i 2\phi\cos k} = \sum_{r=-\infty}^\infty i^r J_r(2\phi) e^{i r k}$, the Fourier coefficient of $e^{i\phi A_\infty}$ is $U_{j,\ell}(\phi) = i^{|j-\ell|}J_{|j-\ell|}(2\phi)$. Parseval yields $\sum_r J_r(2\phi)^2 = 1$, and Parseval on the derivative $\partial_k(e^{i 2\phi\cos k}) = -2i\phi\sin k\,e^{i 2\phi\cos k}$ yields $\sum_r r^2 J_r(2\phi)^2 = \frac{1}{2\pi}\int_{-\pi}^\pi 4\phi^2\sin^2 k\,dk = 2\phi^2$. For the tail bound, in the power series $J_r(2\phi) = \sum_{k=0}^\infty \frac{(-1)^k \phi^{r+2k}}{k!(r+k)!}$, the inequality $(r+k)! \ge r!(r+1)^k$ for all $k \ge 0$ implies $|J_r(2\phi)| \le \frac{\phi^r}{r!}\sum_{k=0}^\infty \frac{(\phi^2/(r+1))^k}{k!} = \frac{\phi^r}{r!}\exp\bigl(\frac{\phi^2}{r+1}\bigr)$.

**(b.3)** Every singular value of a submatrix $U_{\mathrm{LR}}$ of a unitary matrix satisfies $\sigma_j \le \|U_N\|_2 = 1$. If $r_\varepsilon$ singular values exceed $\varepsilon$ and the remaining $N/2 - r_\varepsilon$ are $\le \varepsilon$, then $\|U_{\mathrm{LR}}\|_F^2 = \sum_j \sigma_j^2 \le r_\varepsilon + (N/2 - r_\varepsilon)\varepsilon^2$, rearranging directly to the lower bound on $C_\varepsilon = 2r_\varepsilon$. In the bulk limit, each lag $r \ge 1$ appears exactly $r$ times in the infinite Hankel quadrant ($j \le 0 < \ell$, $\ell - j = r$), giving $\|U_{\mathrm{LR}}\|_F^2 = \sum_{r=1}^\infty r J_r(2\phi)^2$. Under the semiclassical discrete-diffraction density (group displacement $r \approx 2\phi\sin k$), $\sum_{r\ge 1} r J_r(2\phi)^2 \sim \frac{1}{2}\cdot\frac{1}{2\pi}\int_{-\pi}^\pi 2\phi|\sin k|\,dk = \frac{2\phi}{\pi}$.

**(b.4)** For a uniform infinite nearest-neighbor array with constant coupling $\kappa \le \kappa_{\max}$, the Bloch dispersion is $2\kappa\cos k$ for all $k \in [-\pi, \pi]$, so $e^{i\kappa L A_\infty} = e^{i\theta_0} e^{i\phi A_\infty}$ demands $2(\kappa L - \phi)\cos k - \theta_0 \in 2\pi\mathbb{Z}$ for all $k$; by continuity, $\kappa L = \phi$, i.e., $R = \kappa/\kappa_c \le \kappa_{\max}/\kappa_c$. Allowing arbitrary $z$-dependent nearest-neighbor couplings $|\kappa_j(z)| \le \kappa_{\max}$ and on-site potentials $\beta_j(z) \in \mathbb{R}$, the Heisenberg bound gives $\frac{d}{dz}\sqrt{\langle\hat{x}^2\rangle} = \operatorname{Re}\langle\hat{x}\,i[\hat{x},H]\rangle/\sqrt{\langle\hat{x}^2\rangle} \le \|i[\hat{x},H]\|_2 \le 2\kappa_{\max}$; comparing with the infinite-array target's exact second moment $\sqrt{2}\phi$ from (b.2) gives $R \le \sqrt{2}\kappa_{\max}/\kappa_c$. For finite $N = 2$, $U_2(\phi) = \cos\phi\,I_2 + i\sin\phi\,\sigma_x$ satisfies $U_2(\pi + 0.1) = -U_2(0.1) = e^{i\pi}U_2(0.1)$, achieving $R = (\pi + 0.1)/0.1 = 10\pi + 1 = 32.4159265359$ at $\kappa = \kappa_c$ (and for $N = 3$, eigenvalues $\{\sqrt{2}, 0, -\sqrt{2}\}$ give exact recurrence $U_3(\sqrt{2}\pi + 0.1) = U_3(0.1)$, $R = 45.4288293816$). Finally, differentiating $\beta_m(\omega) = \beta_0(\omega) + 2\kappa_c(\omega)\cos\frac{m\pi}{N+1}$ gives the common-phase-invariant differential supermode delay $\tau_1^{(0)} - \tau_N^{(0)} = 4\kappa_c'(\omega_c)L_{\mathrm{eff}}\cos\frac{\pi}{N+1}$ (since $\cos\frac{N\pi}{N+1} = -\cos\frac{\pi}{N+1}$), and applying $\Delta\tau_{\mathrm{super}}\Delta\omega \le \kappa$ gives the stated bandwidth bound. $\square$

### Certified Numerical Tables (`data/theorem2_waveguide_array.json`)

**Infinite-array Bessel identities and tail bounds (80-dps `mpmath`):**

| $\phi$ | Parseval err | $2\phi^2$ | 2nd-moment err | $\|U_{\mathrm{LR}}\|_F^2$ | $2\phi/\pi$ | Ratio | $r_0=2\phi+10$ | $|J_{r_0}(2\phi)|$ | Uncond. bound |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | `2.1e-81` | 2 | `4.2e-81` | `0.63635380317` | `0.63661977237` | `0.999582` | 12 | `1.933e-9` | `2.255e-9` |
| 2 | `0.0` | 8 | `8.4e-81` | `1.24425935088` | `1.27323954474` | `0.977239` | 14 | `1.436e-7` | `2.454e-7` |
| 4 | `0.0` | 32 | `3.4e-80` | `2.54348080210` | `2.54647908947` | `0.998823` | 18 | `4.538e-6` | `2.491e-5` |
| 6 | `2.1e-81` | 72 | `1.3e-79` | `3.82254350908` | `3.81971863421` | `1.000740` | 22 | `2.315e-5` | `5.602e-4` |
| 8 | `2.1e-81` | 128 | `2.7e-79` | `5.08793399584` | `5.09295817894` | `0.999014` | 26 | `6.253e-5` | `8.020e-3` |

**Finite-$N$ DST-I synthesis & overlapping nonlocality (40-dps `mpmath` SVD, unitarity error $< 2\times 10^{-40}$):**

| $N$ | $\phi$ | $\sigma_{\max}(U_{\mathrm{LR}})$ | $\|U_{\mathrm{LR}}\|_F^2$ | $C_{\mathrm{eff}} = 2\|U_{\mathrm{LR}}\|_F^2$ | $r_{10^{-2}}$ | $r_{10^{-3}}$ | $r_{10^{-6}}$ | $C_{10^{-3}}$ | $\Delta\Phi_{\mathrm{span}}\;(\mathrm{rad})$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1 | `0.793492` | `0.636353` | `1.272707` | 2 | 3 | 4 | 6 | `3.75877` |
| 8 | 2 | `0.987370` | `1.244557` | `2.489114` | 3 | 4 | 4 | 8 | `7.51754` |
| 8 | 4 | `0.999902` | `2.478339` | `4.956679` | 4 | 4 | 4 | 8 | `15.0351` |
| 16 | 1 | `0.793493` | `0.636354` | `1.272708` | 2 | 3 | 4 | 6 | `3.93189` |
| 16 | 2 | `0.987396` | `1.244259` | `2.488519` | 3 | 4 | 5 | 8 | `7.86378` |
| 16 | 4 | `0.999990` | `2.543476` | `5.086953` | 4 | 5 | 7 | 10 | `15.7276` |
| 16 | 6 | `1.000000` | `3.823428` | `7.646856` | 6 | 7 | 8 | 14 | `23.5914` |
| 24 | 2 | `0.987396` | `1.244259` | `2.488519` | 3 | 4 | 5 | 8 | `7.93691` |
| 24 | 4 | `0.999990` | `2.543481` | `5.086962` | 4 | 5 | 7 | 10 | `15.8738` |
| 24 | 6 | `1.000000` | `3.822544` | `7.645087` | 6 | 7 | 9 | 14 | `23.8107` |
| 24 | 8 | `1.000000` | `5.087953` | `10.175906` | 7 | 8 | 10 | 16 | `31.7476` |

**Concrete integrated silicon benchmark (symmetric $\mathrm{Si}/\mathrm{SiO}_2$ slab array, $n_1 = 3.48$, $n_2 = 1.44$, $\lambda_c = 1.55\;\mu\mathrm{m}$, core width $w = 0.22\;\mu\mathrm{m}$, gap $g = 0.40\;\mu\mathrm{m}$):**
Solving the exact $\mathrm{TE}_0$ transcendental equation $u\tan u = \sqrt{V^2 - u^2}$ gives $n_{\mathrm{eff}} = 2.8513563451$, decay constant $\gamma = 9.97616904689\;\mu\mathrm{m}^{-1}$, evanescent coupling $\kappa_c = 0.0301036432159\;\mu\mathrm{m}^{-1}$ ($L_{\pi/2} = 52.1796088111\;\mu\mathrm{m}$), and **strictly negative** logarithmic coupling dispersion $\alpha_\kappa = -5.68054207431$ (stronger confinement at higher frequency shrinks evanescent overlap, so the symmetric $m=1$ supermode has *smaller* group delay than the antisymmetric $m=N$ supermode). For $N = 16$, $\phi = 4$ ($L_{\mathrm{eff}} = 132.874282734\;\mu\mathrm{m}$):
- An MZI-mesh DST realization ($2N\ell_{\mathrm{MZI}} + L_{\mathrm{ps}} = 650.0\;\mu\mathrm{m}$ at $\ell_{\mathrm{MZI}} = 20\;\mu\mathrm{m}, L_{\mathrm{ps}} = 10\;\mu\mathrm{m}$) achieves $R = 0.2044219734 < 1$ (no footprint compression until $L_{\mathrm{eff}} > 650\;\mu\mathrm{m}$, i.e., $\phi > 19.57$).
- Supermode delay-bandwidth bounds give $\Delta\omega/\omega_c \le 0.02238610823$ (single-resonance phase shifters, $\kappa = 2$) and $\Delta\omega/\omega_c \le 0.9129330480$ (Miller limit on $L_{\mathrm{ps}} = 10\;\mu\mathrm{m}$ with $\eta_{\max} = (3.48^2 - 1.44^2)/1.44^2 = 4.84028$).

**Discrete-mode step-index silicon waveguide checks ($n_b = 3.48$, $n_{\mathrm{cl}} = 1.44$, $\mathrm{NA}_{\max} = 3.16809$, $\eta_{\mathrm{Si/SiO_2}} = 0.828775$, $\eta_{\mathrm{Si/air}} = 0.917426$):**
1. *Resonator phase-budget benchmark:* At $n_b = 3.48$, $\mathrm{NA}_1 = 0.5$, $\mathrm{NA}_M = 2.0$, $L_{\mathrm{eff}}/\lambda_0 = 8/15$, and $n = 1$, omitting $n_b$ would give $\frac{8}{15}(2^2 - 0.5^2) = 2 > 1$ (falsely declaring $n = 1$ impossible), whereas the corrected paraxial LHS is $2/3.48 = 0.574712643678 \le 1$ and the exact phase span is $\Delta\phi_{1,M}/\pi = \frac{16}{15}(\sqrt{3.48^2 - 0.25} - \sqrt{3.48^2 - 4}) = 0.635751193635 \le 1$ (feasible with $n = 1$).
2. *Differential modal delay (common-phase-invariant):* For two nearly degenerate modes ($\mathrm{NA}_1 = 0.5, \mathrm{NA}_M = 0.51$), $\sec\theta_M - \sec\theta_1 = 4.305\times 10^{-4}$ and $1 - \cos\theta_M/\cos\theta_1 = 4.259\times 10^{-4}$, so even at $R = 10$ the bare-core Miller differential-delay bound is $\Delta\omega/\omega_c \le 62.42$ ($\mathrm{Si}/\mathrm{SiO}_2$; single-resonance excess bound $8.215$ at $L = 10\lambda_c$), imposing no practical restriction. For widely separated modes ($\mathrm{NA}_1 = 0.5, \mathrm{NA}_M = 2.0$), $\sec\theta_M - \sec\theta_1 = 0.211479$ and $1 - \cos\theta_M/\cos\theta_1 = 0.173065$, giving bare-core Miller bounds $\Delta\omega/\omega_c \le 1.382, 0.3456, 0.1536$ for $\mathrm{Si}/\mathrm{SiO}_2$ ($1.530, 0.3826, 0.1700$ for $\mathrm{Si}/\mathrm{air}$) and single-resonance excess bounds $0.1505, 0.03763, 0.01672$ at $L = 10\lambda_c$ for $R = 2, 5, 10$, respectively (explicitly conditional on the bare-core baseline $\tau_1 = L/(c_b\cos\theta_1)$).

**Finite-array recurrence counterexamples (`80`-dps `mpmath.expm`):**
At $\phi_{\mathrm{dev}} = 0.1$ and $\kappa = \kappa_c$, $N = 2$ with $\phi_{\mathrm{target}} = \pi + 0.1 = 3.24159265359$ matches $e^{i\pi}U_2(0.1)$ to error $1.07\times 10^{-81}$ ($R = 10\pi + 1 = 32.4159265359$), and $N = 3$ with $\phi_{\mathrm{target}} = \sqrt{2}\pi + 0.1 = 4.54288293816$ matches $U_3(0.1)$ to error $1.71\times 10^{-81}$ ($R = 10\sqrt{2}\pi + 1 = 45.4288293816$).

---

## 4. Theorem 3 — Passivity, Insertion-Loss, Crosstalk Fidelity, and Dissipative Fano/Fabry–Pérot Ceilings

### Statement

**(a) Non-unitary passivity and modal-interference fidelity.**
Let $T \in \mathbb{C}^{M \times M}$ be any passive transmission matrix ($T^\dagger T \preceq I_M$, singular values $1 \ge \sigma_1 \ge \dots \ge \sigma_M \ge 0$), let $U$ be the target unitary, let $\eta_{\mathrm{XT}} := \max_m \sum_{n \ne m} |T_{nm}|^2$ be the worst-case column crosstalk power, and let $\epsilon := \min_{\phi_0 \in \mathbb{R}} \|T - e^{i\phi_0} U\|_2$. Then:

1. **Exact optimal global-phase Frobenius error:**
   $$\min_{\phi_0 \in \mathbb{R}} \|T - e^{i\phi_0} U\|_F^2 = \|T\|_F^2 + M - 2\bigl|\operatorname{Tr}(U^\dagger T)\bigr|,$$
   attained at $\phi_0^* = \arg\operatorname{Tr}(U^\dagger T)$.
2. **Exact operator-norm and diagonal insertion-loss floors:**
   $$\epsilon \ge \max\!\Bigl(1 - \sigma_M(T),\; \sqrt{\eta_{\mathrm{XT}}}\Bigr), \qquad |T_{mm}| \le \sqrt{1 - \sum_{n \ne m}|T_{nm}|^2}, \qquad \mathrm{IL}_{mm} \ge -10\log_{10}\!\left(1 - \sum_{n \ne m}|T_{nm}|^2\right).$$
   (For diagonal target $U = \operatorname{diag}(e^{i\beta_m L_{\mathrm{eff}}})$, $\sqrt{\eta_{\mathrm{XT}}} \le \|T - e^{i\phi_0}U\|_2$ holds since off-diagonal columns of $T - e^{i\phi_0}U$ equal those of $T$.)
3. **Exact worst-case modal-interference fidelity:** Whenever $\epsilon < 1$, for *every* normalized input superposition $|\psi\rangle \in \mathbb{C}^M$,
   $$\operatorname{Re}\!\bigl(e^{-i\phi_0^*}\langle U\psi | T\psi\rangle\bigr) \ge 1 - \epsilon, \qquad \frac{|\langle U\psi | T\psi\rangle|}{\|U\psi\|\,\|T\psi\|} \ge \sqrt{1 - \epsilon^2}.$$

**(b) Exact global loss–delay ceilings for dissipative Fano and Fabry–Pérot resonators.**
Consider a single causal resonator with radiative coupling rate $\gamma_r > 0$, intrinsic loss rate $\gamma_i = \omega_0/(2Q_i) > 0$, and detuning $\delta\omega = \omega - \omega_0 \in \mathbb{R}$ ($e^{-i\omega t}$ convention, poles at $\delta\omega = -i(\gamma_r + \gamma_i)$). Fix any minimum required power transmittance $T_{\min} \in (0, 1)$.

1. **All-pass Fano resonance** $t_{\mathrm{F}}(\delta\omega) = \frac{-i\delta\omega - \gamma_r + \gamma_i}{-i\delta\omega + \gamma_r + \gamma_i}$ (matching the lossless all-pass limit of `arXiv:2003.06918` as $\gamma_i \to 0$): over *all* $\gamma_r > 0$ (both overcoupled and undercoupled) and *all* $\delta\omega \in \mathbb{R}$ satisfying $|t_{\mathrm{F}}(\delta\omega)|^2 \ge T_{\min}$, the group delay $\tau_{\mathrm{F}} = \partial_\omega\arg t_{\mathrm{F}}$ obeys the sharp global bound
   $$\tau_{\mathrm{F}}(\delta\omega) \le \frac{1 - T_{\min}}{2\sqrt{T_{\min}}\,\gamma_i} = \frac{Q_i}{\omega_0}\frac{1 - T_{\min}}{\sqrt{T_{\min}}},$$
   uniquely attained at $\delta\omega = 0$ and $\gamma_r = \gamma_i \frac{1 + \sqrt{T_{\min}}}{1 - \sqrt{T_{\min}}}$.
2. **Cascade of $N_r$ identical uncoupled all-pass Fano resonators** with total transmittance $\ge T_{\mathrm{tot}}$ ($T_1 = T_{\mathrm{tot}}^{1/N_r}$):
   $$\tau_{\mathrm{tot}} \le \frac{N_r}{\gamma_i}\sinh\!\left(\frac{\ln(1/T_{\mathrm{tot}})}{2N_r}\right) = \frac{2N_r Q_i}{\omega_0}\sinh\!\left(\frac{\ln(1/T_{\mathrm{tot}})}{2N_r}\right),$$
   which is **strictly decreasing** in $N_r$ and converges as $N_r \to \infty$ to the Beer–Lambert limit $\tau_{\mathrm{BL}} = \frac{Q_i}{\omega_0}\ln(1/T_{\mathrm{tot}})$.
3. **Symmetric Fabry–Pérot transmission cavity** $t_{\mathrm{FP}}(\delta\omega) = \frac{\gamma_r}{-i\delta\omega + \gamma_r + \gamma_i}$: over *all* $\gamma_r > 0$ and $\delta\omega \in \mathbb{R}$ with $|t_{\mathrm{FP}}(\delta\omega)|^2 \ge T_{\min}$,
   $$\tau_{\mathrm{FP}}(\delta\omega) \le \frac{1 - \sqrt{T_{\min}}}{\gamma_i} = \frac{2Q_i}{\omega_0}\bigl(1 - \sqrt{T_{\min}}\bigr),$$
   uniquely attained at $\delta\omega = 0$ and $\gamma_r = \gamma_i \frac{\sqrt{T_{\min}}}{1 - \sqrt{T_{\min}}}$.

### Proof

**(a.1)** Expanding $\|T - e^{i\phi_0}U\|_F^2 = \operatorname{Tr}(T^\dagger T) + \operatorname{Tr}(U^\dagger U) - 2\operatorname{Re}\bigl(e^{-i\phi_0}\operatorname{Tr}(U^\dagger T)\bigr)$ gives the minimum at $\phi_0^* = \arg\operatorname{Tr}(U^\dagger T)$.

**(a.2)** By Weyl's inequality, $|\sigma_M(U) - \sigma_M(T)| = |1 - \sigma_M(T)| \le \|T - e^{i\phi_0}U\|_2$. For column $m$, $\| (T - e^{i\phi_0}U)e_m \|_2^2 \ge \sum_{n \ne m}|T_{nm}|^2$ (for diagonal $U$), yielding $\epsilon \ge \sqrt{\eta_{\mathrm{XT}}}$. Passivity gives $\|Te_m\|_2^2 = |T_{mm}|^2 + \sum_{n \ne m}|T_{nm}|^2 \le 1$, proving the diagonal IL floor.

**(a.3)** Let $u = e^{i\phi_0^*}U\psi$ ($\|u\| = 1$) and $v = (T - e^{i\phi_0^*}U)\psi$ ($\|v\| \le \epsilon < 1$). Then $\operatorname{Re}\langle u | u + v\rangle = 1 + \operatorname{Re}\langle u | v\rangle \ge 1 - \epsilon > 0$. By elementary plane geometry, the angle $\alpha = \angle(u, u + v) \in [0, \pi/2)$ satisfies $\sin\alpha \le \|v\|/\|u\| \le \epsilon$ (since the tangent from the origin to the closed ball $B(u, \epsilon)$ has $\sin\alpha_{\max} = \epsilon/1$), hence $\cos\alpha = \frac{|\langle u | u+v\rangle|}{\|u\|\,\|u+v\|} \ge \sqrt{1 - \epsilon^2}$.

**(b.1)** Direct differentiation (verified symbolically in `verify.py`) yields
$$T_{\mathrm{F}} = \frac{\delta\omega^2 + (\gamma_r - \gamma_i)^2}{\delta\omega^2 + (\gamma_r + \gamma_i)^2}, \qquad \tau_{\mathrm{F}} = \frac{\gamma_r + \gamma_i}{\delta\omega^2 + (\gamma_r + \gamma_i)^2} + \frac{\gamma_r - \gamma_i}{\delta\omega^2 + (\gamma_r - \gamma_i)^2}.$$
Setting $T_{\mathrm{F}} = T \in [T_{\min}, 1)$ gives $\delta\omega^2 + (\gamma_r + \gamma_i)^2 = 4\gamma_r\gamma_i/(1 - T)$ and $\delta\omega^2 + (\gamma_r - \gamma_i)^2 = 4T\gamma_r\gamma_i/(1 - T)$, producing the exact one-line level-set identity:
$$\tau_{\mathrm{F}}\gamma_i = \frac{1 - T}{4T}\!\left[(1 + T) - (1 - T)\frac{\gamma_i}{\gamma_r}\right].$$
Split into three exhaustive cases on $\gamma_r > 0$ (with $s := \sqrt{T_{\min}}$):
- *Undercoupled* ($0 < \gamma_r \le \gamma_i$): $\gamma_i/\gamma_r \ge 1$ gives $\tau_{\mathrm{F}}\gamma_i \le \frac{1-T}{4T}\cdot 2T = \frac{1-T}{2} \le \frac{1-T_{\min}}{2} < \frac{1-T_{\min}}{2\sqrt{T_{\min}}}$. (Note that $\tau_{\mathrm{F}}$ can be *negative* when undercoupled, reaching the exact mirror minimum $-\frac{1-T_{\min}}{2\sqrt{T_{\min}}}$ at $\delta\omega = 0$ and $\gamma_r = \gamma_i\frac{1-s}{1+s}$, so the sharp two-sided bound is $|\tau_{\mathrm{F}}(\delta\omega)| \le \frac{Q_i}{\omega_0}\frac{1-T_{\min}}{\sqrt{T_{\min}}}$.)
- *Moderately overcoupled* ($\gamma_i < \gamma_r \le \gamma_i\frac{1+s}{1-s}$): $T_{\mathrm{F}}(\delta\omega) \ge T_{\min}$ holds on $\delta\omega^2 \ge \delta\omega_0^2(\gamma_r) \ge 0$; since $\tau_{\mathrm{F}}$ is a sum of two positive terms strictly decreasing in $\delta\omega^2$, the maximum at fixed $\gamma_r$ lies on the boundary $T = T_{\min}$, where the level-set identity is strictly increasing in $\gamma_r$, attaining its maximum at $\gamma_r = \gamma_i\frac{1+s}{1-s}$ ($\delta\omega = 0$), yielding $\tau_{\mathrm{F}}\gamma_i = \frac{1-s^2}{2s} = \frac{1-T_{\min}}{2\sqrt{T_{\min}}}$.
- *Strongly overcoupled* ($\gamma_r > \gamma_i\frac{1+s}{1-s}$): $T_{\mathrm{F}}(0) > T_{\min}$ and $\tau_{\mathrm{F}}$ is strictly maximized at $\delta\omega = 0$, where $\tau_{\mathrm{F}}(0) = \frac{2\gamma_r}{\gamma_r^2 - \gamma_i^2}$ is strictly decreasing in $\gamma_r$, hence strictly below $\frac{1-T_{\min}}{2\sqrt{T_{\min}}\gamma_i}$.

**(b.2)** Setting $T_1 = T_{\mathrm{tot}}^{1/N_r}$ gives $\frac{1-T_1}{2\sqrt{T_1}} = \sinh\bigl(\frac{1}{2}\ln(1/T_1)\bigr) = \sinh\bigl(\frac{\ln(1/T_{\mathrm{tot}})}{2N_r}\bigr)$. Since $x \mapsto \sinh(x)/x = \sum_{k=0}^\infty \frac{x^{2k}}{(2k+1)!}$ is strictly increasing for $x > 0$, $N_r\sinh(a/(2N_r))$ decreases strictly to $a/2$ as $N_r \to \infty$.

**(b.3)** Direct differentiation gives $T_{\mathrm{FP}} = \gamma_r^2/(\delta\omega^2 + (\gamma_r+\gamma_i)^2)$ and $\tau_{\mathrm{FP}} = (\gamma_r+\gamma_i)/(\delta\omega^2 + (\gamma_r+\gamma_i)^2)$. On $T_{\mathrm{FP}} = T$, $\tau_{\mathrm{FP}} = T(\gamma_r+\gamma_i)/\gamma_r^2$, which is strictly decreasing in $\gamma_r$. Feasibility requires $\gamma_r/(\gamma_r+\gamma_i) \ge \sqrt{T_{\min}}$, i.e., $\gamma_r \ge \gamma_i\sqrt{T_{\min}}/(1-\sqrt{T_{\min}})$, yielding the unique global maximum $(1 - \sqrt{T_{\min}})/\gamma_i$ at $\delta\omega = 0$. $\square$

### Certified Loss–Delay Table (`data/theorem3_loss_fidelity.json`)

The table reports the dimensionless ceiling $\omega_0\Delta\tau/Q_i$ and the corresponding maximum differential optical path $\Delta L_{\mathrm{opt}}/\lambda_0 := c_0\Delta\tau/\lambda_0 = \omega_0\Delta\tau/(2\pi)$ supplied by the resonator(s). For a target transfer defined up to a common phase, $\Delta\tau$ is only the *differential* group delay across angles or modes (e.g., $\Delta\tau = (L_{\mathrm{eff}}/c_0)(1 - \sqrt{1 - \mathrm{NA}^2}) \approx \frac{L_{\mathrm{eff}}}{2c_0}\mathrm{NA}^2$ for a free-space spaceplate, so $\mathrm{PF} = \mathrm{NA}^2 L_{\mathrm{eff}}/\lambda_0 \approx 2\Delta L_{\mathrm{opt}}/\lambda_0$, rather than the full optical transit $n_g L_{\mathrm{eff}}/c_0$):

| $T_{\min}$ | $\mathrm{IL}\;(\mathrm{dB})$ | $\frac{\omega_0\Delta\tau}{Q_i}$ Fano $N_r=1$ | Fano $N_r=10$ | Beer–Lambert | FP $N_r=1$ | $\Delta L_{\mathrm{opt}}/\lambda_0$ (Fano, $Q_i=10^4$) | $\Delta L_{\mathrm{opt}}/\lambda_0$ (FP, $Q_i=10^4$) | $\Delta L_{\mathrm{opt}}/\lambda_0$ (FP, $Q_i=10^5$) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.95` | `0.2228` | `0.0512989176` | `0.0512933506` | `0.0512932944` | `0.0506411310` | `81.64` | `80.60` | `805.98` |
| `0.90` | `0.4576` | `0.1054092553` | `0.1053610030` | `0.1053605157` | `0.1026334039` | `167.76` | `163.35` | `1633.46` |
| `0.80` | `0.9691` | `0.2236067978` | `0.2231481809` | `0.2231435513` | `0.2111456180` | `355.88` | `336.05` | `3360.49` |
| `0.50` | `3.0103` | `0.7071067812` | `0.6932859492` | `0.6931471806` | `0.5857864376` | `1125.40` | `932.31` | `9323.08` |
| `0.4677` (`3.3 dB`) | `3.3000` | `0.7782655272` | `0.7600358945` | `0.7598530807` | `0.6321767054` | `1238.65` | `1006.14` | `10061.40` |

*Application to Pagé et al. (`arXiv:2106.12106`, $L = 7.6\;\mu\mathrm{m}$, $L_{\mathrm{eff}} = 2.6\;\mathrm{mm}$, $\lambda_0 = 1.55\;\mu\mathrm{m}$, $\mathrm{NA} = 0.017$, $\mathrm{IL} \le 3.3\;\mathrm{dB}$):* Because a spaceplate transfer function is defined only up to a common phase, the resonator does **not** need to supply the full free-space transit $L_{\mathrm{eff}}/c_0 = 8.672666\;\mathrm{ps}$ (even the stack's bare thickness transit $L/c_0 = 25.351\;\mathrm{fs}$ already exceeds the differential delay by $20\times$). The group delay relative to normal incidence across $\mathrm{NA} \in [0, 0.017]$ is only $\Delta\tau = (L_{\mathrm{eff}}/c_0)(1 - \sqrt{1 - \mathrm{NA}^2}) = 1.253290862\;\mathrm{fs}$ (paraxial $1.253200\;\mathrm{fs}$), giving $\omega_0\Delta\tau = 1.523073095\;\mathrm{rad}$ ($\approx \pi\mathrm{PF} = 1.522963\;\mathrm{rad}$). Applying Theorem 3(b) to this differential delay gives unloaded $Q_i \ge 1.957009583$ for a positive-delay single Fano resonance ($0.9785047917$ if negative undercoupled group delay is also permitted via $|\tau_{\mathrm{F}}| \le \frac{Q_i}{\omega_0}\frac{1-T_{\min}}{\sqrt{T_{\min}}}$), $2.0039489$ for Fano $N_r = 10$, $2.004431033$ for Beer–Lambert, and $2.409252163$ for a single symmetric FP cavity. (An absolute-delay bound using the full $L_{\mathrm{eff}}/c_0$ applies only when no common phase may be removed.)

For the concrete $M = 3$ passive lossy crosstalk test matrix $T = \mathrm{diag}(0.90e^{0.02i}, 0.92e^{-0.01i}, 0.88e^{-0.02i}) + T_{\mathrm{off}}$ ($T_{12}=T_{21}=0.03$, $T_{13}=T_{31}=0.01$, $T_{23}=T_{32}=0.02$), 50-dps `mpmath` certifies $\sigma_{\max}(T) = 0.948728475168 \le 1$, $\sigma_{\min}(T) = 0.871272106195$ ($\mathrm{IL}_{\max} = 1.1969\;\mathrm{dB}$), $\eta_{\mathrm{XT}} = 0.0013$, $\epsilon = \|T - I_3\|_2 = 0.129894663075 \ge \max(1-\sigma_{\min}, \sqrt{\eta_{\mathrm{XT}}})$, optimal global-phase offset $\phi_0^* = -0.003259686118\;\mathrm{rad}$ ($\min\|T - e^{i\phi_0}I_3\|_F^2 = 0.03437529065$), and worst-case modal-interference amplitude fidelity $\ge \sqrt{1-\epsilon^2} = 0.991527799159$ (complex overlap $\ge 0.870105336925$).

---

## 5. Theorem 4 — Audit of Published Spaceplate Literature and Independent 25-Layer TMM Verification

### (a) Shastri et al. (`arXiv:2201.11340v2`, Table 1) Audit

Using `v_gx = c sin(alpha_m)` ($\Delta f/f_c|_{\max}^{\mathrm{Miller}} = \eta_{\max}/[2\sqrt{3}(R-1)]$, $\Delta f/f_c|_{\max}^{\kappa=2} = \sqrt{1-(\mathrm{NA}/n_b)^2}/[\pi(L/\lambda_c)(R-1)]$), all 7 rows of Table 1 are recomputed from the printed rounded table inputs (`data/theorem4_literature_audit.json`):

| Design | $L/\lambda_0$ | $\eta_{\max}$ | $\mathrm{NA}$ | $R$ | $\Delta f/f_c$ | $R_{\max}$(M) pub/calc | $\Delta f/f_c\rvert_{\max}$(M) pub/calc | $R_{\max}$($\kappa=2$) pub/calc | $\Delta f/f_c\rvert_{\max}$($\kappa=2$) pub/calc | Chen $\mathrm{PF}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $a$ Chen (`2012.08613`) | `9.00` | `14.00` | `0.33` | `5.00` | `0.05` | `81.83` / `81.829` | `1.01` / `1.010` | `1.67` / `1.668` | `8.35e-3` / `8.347e-3` | `4.9005` |
| $b_1$ Reshef (`2002.06791`) | `6.56` | `10.06` | `0.26` | `5.00` | `0.02` | `146.20` / `146.204` | `0.73` / `0.726` | `3.34` / `3.343` | `0.01` / `0.0117` | `2.2173` |
| $b_2$ Reshef low-idx (`*`) | `8.27e3` | `0.54` | `0.38` | `1.48` | `0.55` | `1.29*` / `1.283` | `0.33*` / `0.325` | `1.00*` / `1.000` | `7.75e-5*` / `7.417e-5` | `1767.4` |
| $b_3$ Reshef uniax (`*`) | `5.60e4` | `0.25` | `0.85` | `1.12` | `0.55` | `1.13*` / `1.131` | `0.62*` / `0.601` | `1.00*` / `1.000` | `3.98e-5*` / `2.495e-5` | `45315` |
| $c_1$ Guo small-NA | `1.22` | `11.00` | `0.01` | `144.00` | `1.05e-4` | `3.02e4` / `3.024e4` | `0.02` / `0.0222` | `2.49e3` / `2.486e3` | `1.82e-3` / `1.824e-3` | `0.01757` |
| $c_2$ Guo large-NA | `0.16` | `11.00` | `0.11` | `11.20` | `1.05e-4` | `3.02e4` / `3.024e4` | `0.31` / `0.311` | `1.88e4` / `1.883e4` | `0.19` / `0.194` | `0.02168` |
| $d$ Mrnka (`2110.15022`) | `1.02` | — | `0.22` | `6.60` | `0.03` | — | — | `13.13` / `11.147` | `0.05` / `0.0544` | `0.3258` |

**Unrounded-input reconciliation (eliminating apparent discrepancies):**
- **Row $b_2$** (air in linseed oil, `arXiv:2002.06791v1` line 155: $n_b = R = 1.4795$, $\eta = 1 - n_b^{-2} = 0.5431537535$): $R_{\max}(\mathrm{M}) = 1.28508$ ($\to 1.29^*$), $\Delta f/f_c|_{\max}(\mathrm{M}) = 0.32700$ ($\to 0.33^*$), and $\Delta f/f_c|_{\max}(\kappa=2) = 7.7578\times 10^{-5}$ (matching `7.75E-5*`, vs. $7.417\times 10^{-5}$ if $n_b = 1$ were used).
- **Row $b_3$** (calcite in oil, line 157: $n_b = n_e = 1.486$, $n_o = 1.660$, $R = n_o/n_e = 1.117092867$, $\eta = 0.247896473$): $\Delta f/f_c|_{\max}(\kappa=2) = 3.9818\times 10^{-5}$ (matching `3.98E-5*`, vs. $2.495\times 10^{-5}$ if $n_b = 1$ were used) and $\Delta f/f_c|_{\max}(\mathrm{M}) = 0.61634$ with $\eta = 0.25$ ($\to 0.62^*$; raw $\eta$ gives $0.61115$).
- **Row $d$** (Mrnka FP microwave cavity, `arXiv:2110.15022`): printed $R_{\max}(\kappa=2) = 13.13$ implies unrounded $\Delta f/f_c = 0.025097$ (which rounds to `0.03` at two decimals), whereas plugging rounded `0.03` gives $11.147$.
- **Row $b_1$** (`arXiv:2002.06791v1`, line 685 & Table `TAB:layers`): total thickness $d = 10175.205\;\mathrm{nm}$, so $d/1550\;\mathrm{nm} = 6.56465$ ($\to 6.56$); $\operatorname{Re}(n_{\mathrm{Si}}^2) - n_{\mathrm{SiO}_2}^2 = 10.05870$ ($\to 10.06$, air background); and $30\;\mathrm{nm}/1550\;\mathrm{nm} = 0.01935$ ($\to 0.02$).
- **Row $c_1$** (`arXiv:2003.06918v1`, lines 235, 252, 271): $d_T = 2.57a$, $\omega_{\mathrm{op}} = 0.47640\,(2\pi c/a) \implies L/\lambda_0 = 1.22435$ ($\to 1.22$), $d_{\mathrm{eff}} = 371a \implies R = 144.36$ ($\to 144$), $\varepsilon = 12 \implies \eta_{\max} = 11$. Row $c_2$ entries are taken verbatim from `arXiv:2201.11340v2` Table 1 (not explicitly tabulated in `arXiv:2003.06918v1`).

### (b) Exact 25-Layer Transfer-Matrix Verification of Reshef et al. `b_1` (`arXiv:2002.06791v1`, `TAB:layers`)

Using all 25 published layer thicknesses ($d_{\mathrm{tot}} = 10175.205\;\mathrm{nm}$, $\lambda = 1550\;\mathrm{nm}$, $n_{\mathrm{Si}} = 3.48985 + 0.00982674i$, $n_{\mathrm{SiO}_2} = 1.45611$ in air) evaluated across $\theta = 0^\circ, 1^\circ, \dots, 15^\circ$ ($\mathrm{NA} = 0.2588$) by two independent formulations—characteristic matrix (`build_all.py`) and Fresnel wave-transfer matrix (`verify.py`), agreeing to full precision:

| Polarization / model | $R_{\mathrm{fit}}$ ($0^\circ$–$15^\circ$) | Phase RMSE (rad) | Strehl $S=e^{-\sigma^2}$ | $T_{\min}$ | $T_{\max}$ | $\mathrm{IL}_{\max}\;(\mathrm{dB})$ | $T(0^\circ)$ | $T(15^\circ)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| TE lossy | `4.7259118` | `0.17960991` | `0.96825508` | `0.0054727856` | `0.21402667` | `22.617916` | `0.013071778` | `0.0054727856` |
| TE lossless | `5.4430028` | `0.15570594` | `0.97604719` | `0.012012613` | `0.70083666` | `19.203625` | `0.033443787` | `0.012012613` |
| TM lossy | `4.7231633` | `0.16005650` | `0.97470727` | `0.0090368976` | `0.23488407` | `20.439806` | `0.013071778` | `0.0090368976` |
| TM lossless | `5.4448314` | `0.14663842` | `0.97872671` | `0.018928377` | `0.75973018` | `17.228866` | `0.033443787` | `0.018928377` |

While the phase fit reproduces $R \approx 5$ with high Strehl ratio ($S > 0.968$), even in the *lossless* limit the stack suffers $17.2$–$19.2\;\mathrm{dB}$ angle-dependent transmission dips ($T_{\min} = 0.0120$), and with the paper's silicon extinction coefficient $20.4$–$22.6\;\mathrm{dB}$ ($\sigma_{\min} = 0.074$, violating low-loss unitary equivalence in Theorem 3 with $\epsilon \ge 0.926$).

### (c) Additional Primary-Source Audits and Errata

1. **Chen–Monticone performance factor $\mathrm{PF} = \mathrm{NA}^2 L_{\mathrm{eff}}/\lambda_0$:**
   - Guo et al. `c_1` raw (`arXiv:2003.06918v1`): $\mathrm{PF} = 0.01^2 \times 371 \times 0.47640 = 0.01767444$ (exceeds the text remark "$\mathrm{PF} < 0.01$" in Díaz-Fernández et al., `arXiv:2403.04425`, line 345; passes single-resonator bound $\mathrm{PF} \le 1$).
   - Pagé et al. `R = 340` (`arXiv:2106.12106`, $L = 7.6\;\mu\mathrm{m}, L_{\mathrm{eff}} = 2.6\;\mathrm{mm}, \mathrm{NA} = 0.017, \lambda_0 = 1.55\;\mu\mathrm{m}$): $\mathrm{PF} = 0.48477419 \le 1$ (still inside the single-resonator bound).
   - Pagé et al. `NA = 0.43` (`arXiv:2106.12106`, $L = 1.61\;\mu\mathrm{m}, R = 5.5$): $\mathrm{PF} = 1.0563158 > 1$ (exceeds the single-resonator bound and confirms genuine multi-resonator action under `arXiv:2012.08613`, Eq. `eq:trade-off-n`).
   - Díaz-Fernández et al. (`arXiv:2403.04425`, $d_{\mathrm{sp}} = \lambda_0/6$): max-$R$ point ($R = 6.65, \mathrm{NA} = 0.32$) gives $\mathrm{PF} = 0.11349333$ (printed `0.11`); max-NA point ($R = 4.89, \mathrm{NA} = 0.54$) gives $\mathrm{PF} = 0.237654$ (printed `0.24`); both satisfy the double-resonance bound $\mathrm{PF} \le 2$.
2. **Calcite $o$-ray inconsistency in Reshef et al. (`arXiv:2002.06791v1`, line 157):** For $n_{\mathrm{BG}} = 1.4795$ (linseed oil), $n_e = 1.486$, $n_o = 1.660$, $d = 29.84\;\mathrm{mm}$: the $e$-ray gives $R_e = n_o/n_e = 1.117092867$ and $\Delta_e = -3.494051144\;\mathrm{mm}$ (matches printed `1.117`, `-3.494 mm`). For the $o$-ray, the text writes $R = n_{\mathrm{BG}}/n_o = 0.895$ and $\Delta = 3.126\;\mathrm{mm}$, whereas $n_{\mathrm{BG}}/n_o = 0.8912650602$ ($\Delta = 3.244650602\;\mathrm{mm}$) and $n_e/n_o = 0.8951807229$ ($\Delta = 3.127807229\;\mathrm{mm}$), showing $n_e$ was substituted for $n_{\mathrm{BG}}$ in the $o$-ray calculation.
3. **Bibliographic DOI erratum in Roadmap `arXiv:2503.00519v2`:** `references.bib` line 5272 (`Miller:2023`, *Science* 379, 41–45, 2023) prints `10.1126/science.ade339` (missing trailing digit `5`); the resolved DOI is `10.1126/science.ade3395` (OA preprint `arXiv:2209.03552`).

---

## 6. Primary Sources Opened and Verified

1. `arXiv:2503.00519v2` — Monticone et al., *Optical Materials Express* 15, 1544 (2025), `Contributions/Long/Long.tex`, `Contributions/Miller/Miller.tex`, `references.bib`.
2. `arXiv:2201.11340v2` — Shastri, Reshef, Boyd, Lundeen & Monticone, *Optica* 9, 738–745 (2022), `OSA-template.tex` (Table 1 & Eqs. (2)–(3)).
3. `arXiv:2002.06791v1` — Reshef et al., *Nature Communications* 12, 3512 (2021), `main.tex` (lines 155–159, 685, Table `TAB:layers`).
4. `arXiv:2003.06918v1` — Guo, Wang & Fan, *Optica* 7, 1133–1138 (2020), `apssamp.tex` (lines 158–287).
5. `arXiv:2012.08613v1` — Chen & Monticone, *ACS Photonics* 8, 1439–1447 (2021), `achemso-demo.tex` (lines 185–266).
6. `arXiv:2106.12106v1` — Pagé, Reshef, Boyd & Lundeen, *Optics Express* 30, 2197–2205 (2022), `main.tex` (lines 125–170).
7. `arXiv:2110.15022v1` — Mrnka et al., *APL Photonics* 7, 076105 (2022), `main.tex` (lines 288–452).
8. `arXiv:2403.04425v1` — Díaz-Fernández, Máñez-Espina, Díaz-Rubio & Asadchy, *npj Nanophotonics* 1, 30 (2024), `main.tex` (lines 318–355).
9. `arXiv:2209.03552` — Miller, *Science* 379, 41–45 (2023), DOI `10.1126/science.ade3395`.
