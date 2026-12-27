#!/usr/bin/env python3
"""Independent verification and 19/19 --tamper suite for PC-001951 partial result.

Re-derives and checks all symbolic identities (SymPy), certified interval bounds
(python-flint Arb at 80 dps), high-precision spectral/SVD/TMM audits (mpmath at 40-80 dps),
cross-checks all committed data/*.json, summary.json, proof.md, and manifest.json hashes.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

import flint
import mpmath as mp
import sympy as sp

mp.mp.dps = 80
flint.ctx.dps = 80


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_arb_mid(s: str) -> flint.arb:
    m = re.match(r"^\[\s*([^\s+]+)\s*\+/-\s*([^\]]+)\]$", s.strip())
    if m:
        return flint.arb(m.group(1), m.group(2))
    return flint.arb(s.strip())


def assert_arb_close(got: flint.arb, ref_str: str, tol: str = "1e-11", label: str = "") -> None:
    ref = parse_arb_mid(ref_str)
    diff = abs(got - ref)
    if not (diff <= flint.arb(tol)):
        raise AssertionError(f"Arb mismatch {label}: got={got.str(16)} ref={ref_str} diff={diff.str(8)}")


def assert_mp_close(got: mp.mpf, ref_str: str, rel_tol: str = "1e-7", label: str = "") -> None:
    ref = mp.mpf(ref_str)
    denom = max(mp.mpf(1), abs(ref))
    if abs(got - ref) > mp.mpf(rel_tol) * denom:
        raise AssertionError(f"mpmath mismatch {label}: got={mp.nstr(got,14)} ref={ref_str}")


def verify_manifest(root: Path) -> None:
    mpath = root / "manifest.json"
    if not mpath.exists():
        raise AssertionError("manifest.json missing")
    mf = json.loads(mpath.read_text())
    if mf.get("problem") != "PC-001951":
        raise AssertionError(f"manifest problem mismatch: {mf.get('problem')}")
    files = mf.get("files", {})
    if not files:
        raise AssertionError("manifest files empty")
    for rel, meta in files.items():
        fp = root / rel
        if not fp.exists():
            raise AssertionError(f"manifest file missing: {rel}")
        actual_bytes = fp.stat().st_size
        actual_sha = sha256_file(fp)
        if actual_bytes != meta["bytes"] or actual_sha != meta["sha256"]:
            raise AssertionError(f"manifest hash/size mismatch for {rel}")


def verify_theorem1(root: Path) -> dict:
    data = json.loads((root / "data" / "theorem1_foster_chebyshev.json").read_text())
    # Symbolic re-derivation
    w, s, f, eps_inf = sp.symbols("w s f eps_inf", positive=True)
    eps = eps_inf + f / (s - w**2)
    margin = sp.simplify(w * sp.diff(eps, w) - 2 * (1 - eps))
    if sp.simplify(margin - (2 * (eps_inf - 1) + 2 * f * s / (s - w**2) ** 2)) != 0:
        raise AssertionError("Foster margin identity failed")

    c0, Leff, k0, ae, am, az, n, n1, n2, n3 = sp.symbols(
        "c0 Leff k0 ae am az n n1 n2 n3", positive=True
    )
    dtau = Leff / (2 * c0 * k0 * (n * k0)) * (k0**2 * (ae + am) - (k0**2 - (n * k0) ** 2) * (am - az))
    if sp.simplify(dtau - Leff / (2 * c0) * ((ae + az) / n + (am - az) * n)) != 0:
        raise AssertionError("Waveguide dtau identity failed")

    B_eq = (ae + az) / (n1 * n3)
    fn = lambda x: (ae + az) / x + B_eq * x
    if sp.simplify(fn(n1) - fn(n3)) != 0:
        raise AssertionError("Chebyshev equioscillation failed")
    if sp.simplify((fn(n1) - fn(n2)) / 2 - (ae + az) * (n1 - n2) * (n2 - n3) / (2 * n1 * n2 * n3)) != 0:
        raise AssertionError("Chebyshev half-span factorization failed")

    # Blaschke factor group delay
    ws, a_s = sp.symbols("ws a_s", real=True)
    bp = sp.symbols("bp", positive=True)
    if sp.simplify(sp.diff(-2 * sp.atan(bp / (ws - a_s)), ws) - 2 * bp / ((ws - a_s) ** 2 + bp**2)) != 0:
        raise AssertionError("Blaschke delay identity failed")

    # Numerical Arb re-check of all 5 guide cases
    cases = data["cases"]
    if len(cases) != 5:
        raise AssertionError(f"Expected 5 T1 cases, got {len(cases)}")
    for c in cases:
        num_a, den_a = map(int, c["a_over_lambda_c"].split("/"))
        a_lam = Fraction(num_a, den_a)
        modes = c["modes_TE_m0"]
        Rv = int(c["R"])
        ns = []
        for m in modes:
            q = (Fraction(m, 1) / (2 * a_lam)) ** 2
            ns.append((flint.arb(1) - flint.arb(q.numerator) / flint.arb(q.denominator)).sqrt())
        n1_a, nM_a = ns[0], ns[-1]
        best_geom = flint.arb(0)
        best_k = None
        for idx in range(1, len(ns) - 1):
            g = (n1_a - ns[idx]) * (ns[idx] - nM_a) / (n1_a * ns[idx] * nM_a)
            if g > best_geom:
                best_geom = g
                best_k = modes[idx]
        if best_k != c["worst_middle_mode"]:
            raise AssertionError(f"worst_middle_mode mismatch in {c['label']}")
        lb = flint.arb(Rv - 1) * best_geom / 2
        assert_arb_close(best_geom, c["chebyshev_geom_factor"], label=f"{c['label']}.geom")
        assert_arb_close(lb, c["lower_bound_dtau_over_Leff_c0"], label=f"{c['label']}.lb")
        az_a = flint.arb(2 * (Rv - 1))
        am_opt = az_a * (flint.arb(1) + flint.arb(1) / (n1_a * nM_a))
        w1 = (flint.arb(1) + flint.arb(2 * (Rv - 1)) / (flint.arb(Rv) * am_opt)).sqrt()
        fL = flint.arb(Rv - 1) * (w1**2 - 1)
        assert_arb_close(w1, c["lorentz_w1_over_wc"], label=f"{c['label']}.w1")
        assert_arb_close(fL, c["lorentz_fL_over_wc2"], label=f"{c['label']}.fL")
        dt_opt = [flint.arb(1) / 2 * (az_a / nk + (am_opt - az_a) * nk) for nk in ns]
        t0_opt = (max(dt_opt, key=lambda x: float(x.mid())) + min(dt_opt, key=lambda x: float(x.mid()))) / 2
        err_opt = max(abs(d - t0_opt) for d in dt_opt)
        assert_arb_close(err_opt, c["lorentz_drude_opt_dtau_err"], label=f"{c['label']}.err_opt")
        if err_opt < lb - flint.arb("1e-70"):
            raise AssertionError(f"Chebyshev bound violated in {c['label']}")
        dt_nv = [flint.arb(1) / 2 * (az_a / nk - az_a * nk) for nk in ns]
        t0_nv = (max(dt_nv, key=lambda x: float(x.mid())) + min(dt_nv, key=lambda x: float(x.mid()))) / 2
        err_nv = max(abs(d - t0_nv) for d in dt_nv)
        assert_arb_close(err_nv, c["naive_drude_mu_z_dtau_err"], label=f"{c['label']}.err_nv")
        # Exact finite-band phase error at x = 1.001
        k0_Leff = 20 * flint.arb.pi()
        x = flint.arb("1.001")
        mu_z = flint.arb(1) - (flint.arb(Rv - 1) / flint.arb(Rv)) / (x**2)
        mu_t = flint.arb(1) + fL / (w1**2 - x**2)
        errs = []
        for m in modes:
            q = (Fraction(m, 1) / (2 * a_lam)) ** 2
            kq = flint.arb(q.numerator) / flint.arb(q.denominator)
            bi = (x**2 * flint.arb(Rv) * mu_t - kq * (mu_t / mu_z)).sqrt()
            br = (x**2 - kq).sqrt()
            errs.append(k0_Leff * (bi / flint.arb(Rv) - br))
        erel = (max(errs, key=lambda v: float(v.mid())) - min(errs, key=lambda v: float(v.mid()))) / 2
        assert_arb_close(erel, c["exact_Erel_plus_1e3_opt"], label=f"{c['label']}.erel_opt")

    # M=2 delay-matching check
    m2 = data["M2_delay_matching_R2_a2lam"]
    n1_2 = (flint.arb(1) - flint.arb(1) / 16).sqrt()
    n2_2 = (flint.arb(1) - flint.arb(4) / 16).sqrt()
    am_2 = flint.arb(2) * (flint.arb(1) + flint.arb(1) / (n1_2 * n2_2))
    tau0_2 = flint.arb(1) / n1_2 + flint.arb(1) / n2_2
    assert_arb_close(am_2, m2["am_min_required"], label="M2.am_min")
    assert_arb_close(tau0_2, m2["common_excess_tau0_over_Leff_c0"], label="M2.tau0")
    return data


def verify_theorem2(root: Path) -> dict:
    data = json.loads((root / "data" / "theorem2_waveguide_array.json").read_text())
    # Verify Bessel Parseval, second moment, Hankel Frobenius^2, and tail bound
    for row in data["bessel_infinite_array_table"]:
        phi = int(row["phi"])
        x = mp.mpf(2 * phi)
        jvals = [mp.besselj(r, x) for r in range(101)]
        unit = jvals[0] ** 2 + 2 * sum(jvals[r] ** 2 for r in range(1, 101))
        if abs(unit - 1) > mp.mpf("1e-65"):
            raise AssertionError(f"Bessel Parseval failed for phi={phi}")
        m2 = 2 * sum(r * r * jvals[r] ** 2 for r in range(1, 101))
        if abs(m2 - 2 * phi * phi) > mp.mpf("1e-65"):
            raise AssertionError(f"Bessel 2nd moment failed for phi={phi}")
        frob2 = sum(r * jvals[r] ** 2 for r in range(1, 101))
        assert_mp_close(frob2, row["hankel_frob_sq_inf"], rel_tol="1e-11", label=f"Bessel.frob2.{phi}")
        r0 = int(row["r0_tail"])
        tb = (mp.mpf(phi) ** r0 / mp.factorial(r0)) * mp.exp(mp.mpf(phi) ** 2 / (r0 + 1))
        if abs(jvals[r0]) > tb:
            raise AssertionError(f"Tail bound violated for phi={phi}")
        assert_mp_close(tb, row["rigorous_bound_J_r0"], rel_tol="1e-8", label=f"Bessel.tb.{phi}")

    # Verify finite-N DST-I synthesis & SVD ranks (all rows)
    mp.mp.dps = 40
    by_N: dict[int, list[dict]] = {}
    for rec in data["finite_N_array_svd_table"]:
        by_N.setdefault(int(rec["N"]), []).append(rec)
    for N, recs in by_N.items():
        Q = mp.matrix(N, N)
        pref = mp.sqrt(mp.mpf(2) / (N + 1))
        for j in range(N):
            for m in range(N):
                Q[j, m] = pref * mp.sin((j + 1) * (m + 1) * mp.pi / (N + 1))
        eigs = [2 * mp.cos((m + 1) * mp.pi / (N + 1)) for m in range(N)]
        half = N // 2
        for rec in recs:
            phi = int(rec["phi"])
            U = Q * mp.diag([mp.exp(1j * phi * ev) for ev in eigs]) * Q
            ULR = mp.matrix(half, half)
            for i in range(half):
                for j in range(half):
                    ULR[i, j] = U[half + i, j]
            sv = sorted(
                [mp.sqrt(max(mp.mpf(0), mp.re(v))) for v in mp.eighe(ULR.H * ULR, eigvals_only=True)],
                reverse=True,
            )
            if sv[0] > 1 + mp.mpf("1e-34"):
                raise AssertionError(f"Submatrix norm > 1 for N={N}, phi={phi}")
            assert_mp_close(sv[0], rec["sigma_max"], rel_tol="1e-10", label=f"SVD.smax.{N}.{phi}")
            frob2 = sum(s * s for s in sv)
            assert_mp_close(frob2, rec["frob_sq_ULR"], rel_tol="1e-10", label=f"SVD.frob2.{N}.{phi}")
            for eps_s, key in [("1e-2", "rank_eps_1e2"), ("1e-3", "rank_eps_1e3"), ("1e-6", "rank_eps_1e6")]:
                rk = sum(1 for s in sv if s > mp.mpf(eps_s))
                if rk != rec[key]:
                    raise AssertionError(f"Rank mismatch N={N} phi={phi} {key}: got {rk} vs {rec[key]}")
            if rec["miller_C_eps_1e3"] != 2 * rec["rank_eps_1e3"]:
                raise AssertionError("Miller C != 2*rank")
    mp.mp.dps = 80

    # Verify Si slab evanescent coupler dispersion
    cp = data["si_slab_coupler_benchmark"]
    n1, n2, lam, w_core, g_gap = mp.mpf("3.48"), mp.mpf("1.44"), mp.mpf("1.55"), mp.mpf("0.22"), mp.mpf("0.40")

    def kap_of_x(xf: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
        k0 = 2 * mp.pi * xf / lam
        V = k0 * (w_core / 2) * mp.sqrt(n1**2 - n2**2)
        u = mp.findroot(lambda t: t * mp.tan(t) - mp.sqrt(V**2 - t**2), mp.mpf("0.6") * min(V, mp.pi / 2))
        v = mp.sqrt(V**2 - u**2)
        kx, gam = 2 * u / w_core, 2 * v / w_core
        beta = mp.sqrt((k0 * n1) ** 2 - kx**2)
        kap = (2 * kx**2 * gam) / (beta * (w_core + 2 / gam) * (kx**2 + gam**2)) * mp.exp(-gam * g_gap)
        return beta / k0, kap

    neff, kap = kap_of_x(mp.mpf(1))
    h = mp.mpf("1e-7")
    _, kp = kap_of_x(1 + h)
    _, km = kap_of_x(1 - h)
    alpha_k = ((kp - km) / (2 * h)) / kap
    assert_mp_close(neff, cp["n_eff_TE0"], rel_tol="1e-10", label="coupler.neff")
    assert_mp_close(kap, cp["kappa_um_inv"], rel_tol="1e-10", label="coupler.kap")
    assert_mp_close(alpha_k, cp["alpha_kappa_wc_dk_over_k"], rel_tol="1e-10", label="coupler.alpha_k")
    if alpha_k >= 0:
        raise AssertionError("Expected alpha_kappa < 0")
    R_phi4 = (4 / kap) / mp.mpf("650.0")
    assert_mp_close(R_phi4, cp["R_array_at_phi4"], rel_tol="1e-10", label="coupler.R_phi4")
    eta_clad = (n1**2 - n2**2) / n2**2
    kap_m_ps = (mp.pi / mp.sqrt(3)) * (mp.mpf("10.0") / (lam / n2)) * eta_clad
    bw_m_ps = kap_m_ps / (4 * 4 * abs(alpha_k) * mp.cos(mp.pi / 17))
    assert_mp_close(bw_m_ps, cp["bw_miller_Lps_10um_bound"], rel_tol="1e-10", label="coupler.bw_miller_ps")

    # Verify core-index-corrected resonator phase budget (exact & paraxial) and discrete differential-delay table
    pb = data["discrete_mode_resonator_phase_budget_check"]
    nb_pb = mp.mpf(pb["n_b"])
    na1_pb, naM_pb = mp.mpf(pb["NA_1"]), mp.mpf(pb["NA_M"])
    num_l, den_l = map(int, pb["L_eff_over_lam0"].split("/"))
    Lo_lam0 = mp.mpf(num_l) / mp.mpf(den_l)
    old_lhs = Lo_lam0 * (naM_pb**2 - na1_pb**2)
    parax_lhs = old_lhs / nb_pb
    exact_span_pi = 2 * Lo_lam0 * (mp.sqrt(nb_pb**2 - na1_pb**2) - mp.sqrt(nb_pb**2 - naM_pb**2))
    assert_mp_close(old_lhs, pb["omitted_nb_lhs"], rel_tol="1e-10", label="pb.old_lhs")
    assert_mp_close(parax_lhs, pb["paraxial_lhs_with_nb"], rel_tol="1e-10", label="pb.parax_lhs")
    assert_mp_close(exact_span_pi, pb["exact_delta_phi_over_pi"], rel_tol="1e-10", label="pb.exact_pi")
    if not (parax_lhs < exact_span_pi <= pb["n_resonators"]) or not pb["feasible_with_n1"]:
        raise AssertionError("Phase budget concavity/feasibility check failed")

    dd = data["multimode_si_wg_differential_delay"]
    nb_dd, ncl_dd = mp.mpf(dd["n_core"]), mp.mpf(dd["n_clad"])
    eta_sio2 = (nb_dd**2 - ncl_dd**2) / nb_dd**2
    eta_air = (nb_dd**2 - 1) / nb_dd**2
    assert_mp_close(mp.sqrt(nb_dd**2 - ncl_dd**2), dd["NA_max_step_index_Si_SiO2"], rel_tol="1e-10", label="dd.NAmax")
    assert_mp_close(eta_sio2, dd["eta_Si_SiO2_in_core_bg"], rel_tol="1e-10", label="dd.eta_sio2")
    assert_mp_close(eta_air, dd["eta_Si_air_in_core_bg"], rel_tol="1e-10", label="dd.eta_air")
    for row in dd["rows"]:
        a1, aM, Rv = mp.mpf(row["NA_1"]), mp.mpf(row["NA_M"]), mp.mpf(row["R"])
        c1 = mp.sqrt(1 - (a1 / nb_dd) ** 2)
        cM = mp.sqrt(1 - (aM / nb_dd) ** 2)
        sec_diff = 1 / cM - 1 / c1
        omr = 1 - cM / c1
        assert_mp_close(sec_diff, row["sec_theta_M_minus_sec_theta_1"], rel_tol="1e-9", label="dd.sec_diff")
        assert_mp_close(omr, row["one_minus_cosM_over_cos1"], rel_tol="1e-9", label="dd.omr")
        assert_mp_close(2 / (2 * mp.pi * (Rv - 1) * 10 * sec_diff), row["bw_k2_excess_L10lamc"], rel_tol="1e-9", label="dd.k2")
        assert_mp_close(eta_sio2 / (2 * mp.sqrt(3) * (Rv - 1) * omr), row["bw_Miller_barecore_SiO2"], rel_tol="1e-9", label="dd.M_sio2")
        assert_mp_close(eta_air / (2 * mp.sqrt(3) * (Rv - 1) * omr), row["bw_Miller_barecore_air"], rel_tol="1e-9", label="dd.M_air")

    # Verify finite-array recurrence counterexamples (N=2 and N=3)
    recs_cx = data["finite_array_recurrence_counterexamples"]
    if len(recs_cx) != 2:
        raise AssertionError(f"Expected 2 recurrence counterexamples, got {len(recs_cx)}")
    for cx in recs_cx:
        Nc = int(cx["N"])
        phi_dev = mp.mpf(cx["phi_device"])
        if Nc == 2:
            phi_tgt = mp.pi + phi_dev
            A = mp.matrix([[0, 1], [1, 0]])
            gphase = mp.exp(1j * mp.pi)
        elif Nc == 3:
            phi_tgt = mp.sqrt(2) * mp.pi + phi_dev
            A = mp.matrix([[0, 1, 0], [1, 0, 1], [0, 1, 0]])
            gphase = mp.mpc(1, 0)
        else:
            raise AssertionError(f"Unexpected N={Nc}")
        U_tgt = mp.expm(1j * phi_tgt * A)
        U_dev = mp.expm(1j * phi_dev * A)
        err_max = max(abs(U_tgt[i, j] - gphase * U_dev[i, j]) for i in range(Nc) for j in range(Nc))
        if err_max > mp.mpf("1e-75"):
            raise AssertionError(f"Recurrence mismatch for N={Nc}: err={err_max}")
        assert_mp_close(phi_tgt / phi_dev, cx["R_achieved"], rel_tol="1e-10", label=f"cx.N{Nc}.R")
        assert_mp_close(phi_tgt, cx["phi_target"], rel_tol="1e-10", label=f"cx.N{Nc}.phi")
    return data


def verify_theorem3(root: Path) -> dict:
    data = json.loads((root / "data" / "theorem3_loss_fidelity.json").read_text())
    # Symbolic proof check of global dissipative Fano & FP maxima (exp(-iwt) causal convention)
    dw, gr, gi, T_s, s = sp.symbols("dw gr gi T_s s", positive=True)
    dw_r = sp.symbols("dw_r", real=True)
    t_fano = (-sp.I * dw_r - gr + gi) / (-sp.I * dw_r + gr + gi)
    tau_f = sp.simplify(sp.im(sp.diff(t_fano, dw_r) / t_fano))
    tau_exp = (gr + gi) / (dw_r**2 + (gr + gi) ** 2) + (gr - gi) / (dw_r**2 + (gr - gi) ** 2)
    if sp.simplify(tau_f - tau_exp) != 0:
        raise AssertionError("Fano delay identity failed")
    dw2 = (T_s * (gr + gi) ** 2 - (gr - gi) ** 2) / (1 - T_s)
    tau_lvl = sp.simplify(tau_exp.subs(dw_r**2, dw2))
    tau_ref = (1 - T_s) / (4 * T_s * gi) * ((1 + T_s) - (1 - T_s) * gi / gr)
    if sp.simplify(tau_lvl - tau_ref) != 0:
        raise AssertionError("Fano level-set identity failed")
    if sp.simplify(tau_ref.subs({gr: gi * (1 + s) / (1 - s), T_s: s**2}) - (1 - s**2) / (2 * s * gi)) != 0:
        raise AssertionError("Fano global max failed")
    if sp.simplify(tau_ref.subs(gi / gr, 1) * gi - (1 - T_s) / 2) != 0:
        raise AssertionError("Undercoupled Fano ceiling failed")
    if sp.simplify(tau_ref.subs({gr: gi * (1 - s) / (1 + s), T_s: s**2}) + (1 - s**2) / (2 * s * gi)) != 0:
        raise AssertionError("Undercoupled Fano negative-delay mirror failed")
    if " - (1 - T)*gi/gr" not in data["symbolic_identities"]["fano_level_set_exact"]:
        raise AssertionError("fano_level_set_exact sign error in JSON")

    # FP causal check
    t_fp = gr / (-sp.I * dw_r + gr + gi)
    tau_fp = sp.simplify(sp.im(sp.diff(t_fp, dw_r) / t_fp))
    if sp.simplify(tau_fp - (gr + gi) / (dw_r**2 + (gr + gi) ** 2)) != 0:
        raise AssertionError("FP delay identity failed")

    # Verify loss table entries (differential optical path dL_opt/lam0 = c0*dtau/lam0)
    for row in data["loss_compression_table"]:
        Tm = mp.mpf(row["T_min"])
        sm = mp.sqrt(Tm)
        fano1 = (1 - Tm) / sm
        fp1 = 2 * (1 - sm)
        assert_mp_close(fano1, row["w0_tau_over_Qi_Fano_N1"], rel_tol="1e-10", label="T3.fano1")
        assert_mp_close(20 * mp.sinh(mp.log(1 / Tm) / 20), row["w0_tau_over_Qi_Fano_N10"], rel_tol="1e-10", label="T3.fano10")
        assert_mp_close(mp.log(1 / Tm), row["w0_tau_over_Qi_BeerLambert"], rel_tol="1e-10", label="T3.BL")
        assert_mp_close(fp1, row["w0_tau_over_Qi_FP_N1"], rel_tol="1e-10", label="T3.fp1")
        assert_mp_close(fano1 * 10000 / (2 * mp.pi), row["dL_opt_over_lam0_Fano_Qi1e4"], rel_tol="1e-9", label="T3.dL_fano4")
        assert_mp_close(fp1 * 10000 / (2 * mp.pi), row["dL_opt_over_lam0_FP_Qi1e4"], rel_tol="1e-9", label="T3.dL_fp4")
        assert_mp_close(fp1 * 100000 / (2 * mp.pi), row["dL_opt_over_lam0_FP_Qi1e5"], rel_tol="1e-9", label="T3.dL_fp5")
        if not (fano1 > 20 * mp.sinh(mp.log(1 / Tm) / 20) > mp.log(1 / Tm) > fp1):
            raise AssertionError("Strict ordering failed in T3 loss table")

    # Verify Page 2022 common-phase-invariant differential-delay audit
    pg = data["page_2022_differential_delay_audit"]
    c0_mp = mp.mpf("299792458")
    Leff_pg = mp.mpf(pg["L_eff_mm"]) * mp.mpf("1e-3")
    Ldev_pg = mp.mpf(pg["L_dev_um"]) * mp.mpf("1e-6")
    lam_pg = mp.mpf(pg["lam0_um"]) * mp.mpf("1e-6")
    na_pg = mp.mpf(pg["NA"])
    Tm_pg = mp.power(10, -mp.mpf(pg["IL_max_dB"]) / 10)
    w0_pg = 2 * mp.pi * c0_mp / lam_pg
    dtau_pg = (Leff_pg / c0_mp) * (1 - mp.sqrt(1 - na_pg**2))
    dtau_pg_par = (Leff_pg / (2 * c0_mp)) * na_pg**2
    w0_dtau_pg = w0_pg * dtau_pg
    f1_pg = (1 - Tm_pg) / mp.sqrt(Tm_pg)
    f10_pg = 20 * mp.sinh(mp.log(1 / Tm_pg) / 20)
    bl_pg = mp.log(1 / Tm_pg)
    fp1_pg = 2 * (1 - mp.sqrt(Tm_pg))
    assert_mp_close(Tm_pg, pg["T_min"], rel_tol="1e-10", label="pg.Tmin")
    assert_mp_close(dtau_pg * 1e15, pg["dtau_diff_fs"], rel_tol="1e-9", label="pg.dtau")
    assert_mp_close(dtau_pg_par * 1e15, pg["dtau_paraxial_fs"], rel_tol="1e-9", label="pg.dtau_par")
    assert_mp_close((Ldev_pg / c0_mp) * 1e15, pg["L_dev_over_c0_fs"], rel_tol="1e-9", label="pg.Ldev")
    assert_mp_close((Leff_pg / c0_mp) * 1e12, pg["abs_Leff_over_c0_ps"], rel_tol="1e-9", label="pg.abs")
    assert_mp_close(w0_dtau_pg, pg["w0_dtau_rad"], rel_tol="1e-9", label="pg.w0dtau")
    assert_mp_close(w0_dtau_pg / f1_pg, pg["Qi_min_Fano_N1_pos_delay"], rel_tol="1e-9", label="pg.Qi_fano1")
    assert_mp_close(w0_dtau_pg / (2 * f1_pg), pg["Qi_min_Fano_N1_two_sided_abs"], rel_tol="1e-9", label="pg.Qi_fano1_2s")
    assert_mp_close(w0_dtau_pg / f10_pg, pg["Qi_min_Fano_N10_pos_delay"], rel_tol="1e-9", label="pg.Qi_fano10")
    assert_mp_close(w0_dtau_pg / bl_pg, pg["Qi_min_BL_pos_delay"], rel_tol="1e-9", label="pg.Qi_bl")
    assert_mp_close(w0_dtau_pg / fp1_pg, pg["Qi_min_FP_N1_pos_delay"], rel_tol="1e-9", label="pg.Qi_fp1")

    # Re-verify M=3 passivity/crosstalk example
    ex = data["passivity_crosstalk_example"]
    mp.mp.dps = 50
    T_mat = mp.matrix([
        [mp.mpf("0.90") * mp.exp(1j * mp.mpf("0.02")), mp.mpf("0.03"), mp.mpf("0.01")],
        [mp.mpf("0.03"), mp.mpf("0.92") * mp.exp(-1j * mp.mpf("0.01")), mp.mpf("0.02")],
        [mp.mpf("0.01"), mp.mpf("0.02"), mp.mpf("0.88") * mp.exp(-1j * mp.mpf("0.02"))],
    ])
    sv_T = sorted([mp.sqrt(max(mp.mpf(0), mp.re(v))) for v in mp.eighe(T_mat.H * T_mat, eigvals_only=True)], reverse=True)
    sv_E = sorted([mp.sqrt(max(mp.mpf(0), mp.re(v))) for v in mp.eighe((T_mat - mp.eye(3)).H * (T_mat - mp.eye(3)), eigvals_only=True)], reverse=True)
    assert_mp_close(sv_T[0], ex["sigma_max_T"], rel_tol="1e-10", label="T3.smax")
    assert_mp_close(sv_T[-1], ex["sigma_min_T"], rel_tol="1e-10", label="T3.smin")
    assert_mp_close(sv_E[0], ex["operator_err_eps"], rel_tol="1e-10", label="T3.eps")
    assert_mp_close(mp.sqrt(1 - sv_E[0] ** 2), ex["min_modal_amp_fidelity_lb"], rel_tol="1e-10", label="T3.fid")
    mp.mp.dps = 80
    return data


def verify_theorem4(root: Path) -> dict:
    data = json.loads((root / "data" / "theorem4_literature_audit.json").read_text())
    # Re-verify all 7 Shastri Table 1 rows
    rows = data["shastri_table1_audit"]
    if len(rows) != 7:
        raise AssertionError(f"Expected 7 Shastri rows, got {len(rows)}")
    for r in rows:
        Ll = mp.mpf(r["L_over_lam"])
        na = mp.mpf(r["NA"])
        Rv = mp.mpf(r["R"])
        df = mp.mpf(r["df_over_fc"])
        dfk2 = (1 / (mp.pi * Ll)) * mp.sqrt(1 - na**2) / (Rv - 1)
        Rmk2 = 1 + (1 / (mp.pi * Ll)) * mp.sqrt(1 - na**2) / df
        pf = (na**2) * Rv * Ll
        assert_mp_close(dfk2, r["dfmax_k2_calc"], rel_tol="1e-6", label=f"T4.{r['design']}.dfk2")
        assert_mp_close(Rmk2, r["Rmax_k2_calc"], rel_tol="1e-6", label=f"T4.{r['design']}.Rmk2")
        assert_mp_close(pf, r["Chen_PF_NA2_Leff_over_lam"], rel_tol="1e-6", label=f"T4.{r['design']}.PF")
        if r["eta_max"] is not None:
            eta = mp.mpf(r["eta_max"])
            assert_mp_close(eta / (2 * mp.sqrt(3) * (Rv - 1)), r["dfmax_Miller_calc"], rel_tol="1e-6", label=f"T4.{r['design']}.dfM")
            assert_mp_close(1 + eta / (2 * mp.sqrt(3) * df), r["Rmax_Miller_calc"], rel_tol="1e-6", label=f"T4.{r['design']}.RmM")

    # Re-verify Reshef 25-layer TMM independently using Fresnel wave-transfer matrix (distinct from char matrix!)
    layers_nm = [
        ("Si", "133.86"), ("SiO2", "722.324"), ("Si", "319.406"), ("SiO2", "573.293"),
        ("Si", "551.083"), ("SiO2", "232.074"), ("Si", "340.955"), ("SiO2", "254.686"),
        ("Si", "105.252"), ("SiO2", "265.555"), ("Si", "124.592"), ("SiO2", "1032.82"),
        ("Si", "145.7"), ("SiO2", "239.521"), ("Si", "313.439"), ("SiO2", "252.054"),
        ("Si", "371.439"), ("SiO2", "168.605"), ("Si", "125.935"), ("SiO2", "747.517"),
        ("Si", "105.681"), ("SiO2", "1629.52"), ("Si", "318.601"), ("SiO2", "334.673"),
        ("Si", "766.62"),
    ]
    lam = mp.mpf("1550")
    k0 = 2 * mp.pi / lam
    d_tot = sum(mp.mpf(t) for _, t in layers_nm)
    assert_mp_close(d_tot, data["b1_eta_max_origin"]["total_thickness_nm"], rel_tol="1e-9", label="b1.dtot")
    n_si = mp.mpc("3.48985", "0.00982674")
    n_sio2 = mp.mpc("1.45611", "0")

    def tmm_fresnel(deg: int, pol: str, lossy: bool) -> mp.mpc:
        kx = k0 * mp.sin(mp.radians(deg))
        nlist = [mp.mpc(1, 0)] + [(n_si if lossy else mp.mpc(mp.re(n_si), 0)) if m == "Si" else n_sio2 for m, _ in layers_nm] + [mp.mpc(1, 0)]
        dlist = [mp.mpf(0)] + [mp.mpf(t) for _, t in layers_nm] + [mp.mpf(0)]
        M = mp.eye(2)
        for j in range(len(nlist) - 1):
            na, nb = nlist[j], nlist[j + 1]
            kza = mp.sqrt(k0**2 * na**2 - kx**2)
            kzb = mp.sqrt(k0**2 * nb**2 - kx**2)
            if pol == "TE":
                r = (kza - kzb) / (kza + kzb)
                t = 2 * kza / (kza + kzb)
            else:
                r = (nb**2 * kza - na**2 * kzb) / (nb**2 * kza + na**2 * kzb)
                t = 2 * na * nb * kza / (nb**2 * kza + na**2 * kzb)
            I = (1 / t) * mp.matrix([[1, r], [r, 1]])
            if j == 0:
                M = I
            else:
                P = mp.matrix([[mp.exp(-1j * kza * dlist[j]), 0], [0, mp.exp(1j * kza * dlist[j])]])
                M = M * P * I
        return 1 / M[0, 0]

    for pol in ("TE", "TM"):
        for lossy in (True, False):
            ts = [tmm_fresnel(a, pol, lossy) for a in range(16)]
            raw = [mp.arg(t) for t in ts]
            unw = [raw[0]]
            for k in range(1, len(raw)):
                dph = raw[k] - unw[-1]
                while dph > mp.pi:
                    dph -= 2 * mp.pi
                while dph < -mp.pi:
                    dph += 2 * mp.pi
                unw.append(unw[-1] + dph)
            dph_rel = [u - unw[0] for u in unw]
            basis = [k0 * d_tot * (mp.cos(mp.radians(a)) - 1) for a in range(16)]
            R_fit = sum(d * b for d, b in zip(dph_rel[1:], basis[1:])) / sum(b * b for b in basis[1:])
            T_pow = [abs(t) ** 2 for t in ts]
            rec = data["reshef_25layer_TMM_verification"][f"{pol}_{'lossy' if lossy else 'lossless'}"]
            assert_mp_close(R_fit, rec["R_fit_0_15deg"], rel_tol="1e-6", label=f"TMM.{pol}.{lossy}.R")
            assert_mp_close(min(T_pow), rec["T_min"], rel_tol="1e-6", label=f"TMM.{pol}.{lossy}.Tmin")
            assert_mp_close(max(T_pow), rec["T_max"], rel_tol="1e-6", label=f"TMM.{pol}.{lossy}.Tmax")

    # Verify calcite o-ray audit
    cal = data["reshef_calcite_o_ray_audit"]
    assert_mp_close(mp.mpf("1.660") / mp.mpf("1.486"), cal["R_e_exact"], rel_tol="1e-8", label="cal.Re")
    assert_mp_close(mp.mpf("1.4795") / mp.mpf("1.660"), cal["R_o_using_n_BG_1p4795"], rel_tol="1e-8", label="cal.Ro_bg")
    assert_mp_close(mp.mpf("1.486") / mp.mpf("1.660"), cal["R_o_using_n_e_1p486"], rel_tol="1e-8", label="cal.Ro_ne")
    return data


def verify_proof_and_summary(root: Path, d1: dict, d2: dict, d3: dict, d4: dict) -> dict:
    # Check proof.md exists and has balanced $ and $$ delimiters and required anchor strings
    proof_text = (root / "proof.md").read_text()
    dd_count = len(re.findall(r"\$\$", proof_text))
    if dd_count % 2 != 0:
        raise AssertionError(f"Unbalanced $$ in proof.md: {dd_count}")
    stripped = re.sub(r"\$\$.*?\$\$", "", proof_text, flags=re.S)
    stripped = re.sub(r"`[^`]*`", "", stripped)
    s_count = len(re.findall(r"(?<!\\)\$", stripped))
    if s_count % 2 != 0:
        raise AssertionError(f"Unbalanced $ in proof.md: {s_count}")
    for token in (
        "#7054", "Theorem 1", "Theorem 2", "Theorem 3", "Theorem 4",
        "2503.00519", "2201.11340", "2002.06791", "2003.06918",
        "2012.08613", "2106.12106", "2110.15022", "2403.04425",
        "10.1126/science.ade3395", "partial result",
        "0.018853052540", "0.392935170917", "2.1874960973679",
        "-5.68054207431", "0.2044219734", "22.617916", "4.7259118",
        "1.957009583", "1.253290862", "0.635751193635", "0.574712643678",
        "32.4159265359", "45.4288293816", "1.0563158", "0.01767444",
    ):
        if token not in proof_text:
            raise AssertionError(f"Missing required token in proof.md: {token}")
    for forbidden in ("13542.4", "0.4065", "0.2392", "0.05981", "0.02658"):
        if forbidden in proof_text:
            raise AssertionError(f"Stale retracted value still in proof.md: {forbidden}")

    # Canonical summary dict cross-checked against computed data
    summary_expected = {
        "problem": "PC-001951",
        "claim_type": "partial_result",
        "prior_accepted_issue": "#7054",
        "primary_sources_count": 9,
        "tamper_tests_rejected": "19/19",
        "thm1_M3_R2_lb_dtau_over_Leff_c0": "0.01885305254",
        "thm1_M3_R2_naive_dtau_over_Leff_c0": "0.3929351709",
        "thm1_M3_R2_naive_over_opt": "20.84199204",
        "thm1_M2_R2_tau0_min_over_Leff_c0": "2.187496097",
        "thm1_M5_R5_lb_dtau_over_Leff_c0": "0.2281709383",
        "thm2_bessel_phi4_frob_sq_inf": "2.543480802",
        "thm2_N16_phi4_C_eps_1e3": 10,
        "thm2_N24_phi8_C_eps_1e3": 16,
        "thm2_phase_budget_exact_pi": "0.6357511936",
        "thm2_N2_recurrence_R": "32.41592654",
        "thm2_si_coupler_alpha_kappa": "-5.680542074",
        "thm2_si_coupler_R_at_phi4": "0.2044219734",
        "thm2_si_coupler_bw_single_res": "0.02238610823",
        "thm3_Fano_N1_T0p90_w0tau_over_Qi": "0.1054092553",
        "thm3_FP_N1_T0p50_w0tau_over_Qi": "0.5857864376",
        "thm3_Page_3p3dB_dtau_fs": "1.253290862",
        "thm3_Page_3p3dB_Qi_min_Fano_diff": "1.957009583",
        "thm3_toy_eps_op": "0.1298946631",
        "thm3_toy_min_amp_fidelity": "0.9915277992",
        "thm4_shastri_rows_audited": 7,
        "thm4_b1_TMM_TE_lossy_R_fit": "4.7259118",
        "thm4_b1_TMM_TE_lossy_IL_max_dB": "22.617916",
        "thm4_b1_TMM_TE_lossless_T_min": "0.012012613",
        "thm4_Page_NA0p43_PF": "1.0563158",
        "thm4_Guo_c1_raw_PF": "0.01767444",
        "thm4_calcite_Ro_nbg_vs_ne": "0.8912650602 vs 0.8951807229",
        "thm4_roadmap_doi_erratum": "10.1126/science.ade339 -> 10.1126/science.ade3395",
    }
    # Cross-check key values directly against loaded JSONs
    assert_arb_close(parse_arb_mid(d1["cases"][0]["lower_bound_dtau_over_Leff_c0"]), summary_expected["thm1_M3_R2_lb_dtau_over_Leff_c0"], tol="1e-9", label="sum.t1.m3r2")
    assert_arb_close(parse_arb_mid(d1["cases"][0]["naive_drude_mu_z_dtau_err"]), summary_expected["thm1_M3_R2_naive_dtau_over_Leff_c0"], tol="1e-8", label="sum.t1.nv")
    assert_arb_close(parse_arb_mid(d1["cases"][4]["lower_bound_dtau_over_Leff_c0"]), summary_expected["thm1_M5_R5_lb_dtau_over_Leff_c0"], tol="1e-8", label="sum.t1.m5r5")
    assert_mp_close(mp.mpf(d2["bessel_infinite_array_table"][2]["hankel_frob_sq_inf"]), summary_expected["thm2_bessel_phi4_frob_sq_inf"], rel_tol="1e-8", label="sum.t2.frob")
    assert_mp_close(mp.mpf(d2["discrete_mode_resonator_phase_budget_check"]["exact_delta_phi_over_pi"]), summary_expected["thm2_phase_budget_exact_pi"], rel_tol="1e-8", label="sum.t2.pb")
    assert_mp_close(mp.mpf(d2["finite_array_recurrence_counterexamples"][0]["R_achieved"]), summary_expected["thm2_N2_recurrence_R"], rel_tol="1e-8", label="sum.t2.n2r")
    assert_mp_close(mp.mpf(d2["si_slab_coupler_benchmark"]["alpha_kappa_wc_dk_over_k"]), summary_expected["thm2_si_coupler_alpha_kappa"], rel_tol="1e-8", label="sum.t2.ak")
    assert_mp_close(mp.mpf(d3["loss_compression_table"][1]["w0_tau_over_Qi_Fano_N1"]), summary_expected["thm3_Fano_N1_T0p90_w0tau_over_Qi"], rel_tol="1e-8", label="sum.t3.fano")
    assert_mp_close(mp.mpf(d3["page_2022_differential_delay_audit"]["dtau_diff_fs"]), summary_expected["thm3_Page_3p3dB_dtau_fs"], rel_tol="1e-8", label="sum.t3.pgdt")
    assert_mp_close(mp.mpf(d3["page_2022_differential_delay_audit"]["Qi_min_Fano_N1_pos_delay"]), summary_expected["thm3_Page_3p3dB_Qi_min_Fano_diff"], rel_tol="1e-8", label="sum.t3.qi")
    assert_mp_close(mp.mpf(d4["reshef_25layer_TMM_verification"]["TE_lossy"]["R_fit_0_15deg"]), summary_expected["thm4_b1_TMM_TE_lossy_R_fit"], rel_tol="1e-6", label="sum.t4.R")

    stored = json.loads((root / "summary.json").read_text())
    if stored != summary_expected:
        raise AssertionError(f"summary.json mismatch:\n  stored={stored}\n  expected={summary_expected}")
    return summary_expected


def run_all(root: Path, check_manifest: bool = True) -> dict:
    if check_manifest:
        verify_manifest(root)
    d1 = verify_theorem1(root)
    print("THEOREM1_OK")
    d2 = verify_theorem2(root)
    print("THEOREM2_OK")
    d3 = verify_theorem3(root)
    print("THEOREM3_OK")
    d4 = verify_theorem4(root)
    print("THEOREM4_OK")
    summary = verify_proof_and_summary(root, d1, d2, d3, d4)
    print("SUMMARY_JSON=" + json.dumps(summary, sort_keys=True))
    return summary


def mut_json(path: Path, fn) -> None:
    obj = json.loads(path.read_text())
    fn(obj)
    path.write_text(json.dumps(obj, indent=2) + "\n")


def mut_text(path: Path, old: str, new: str) -> None:
    txt = path.read_text()
    assert old in txt, f"Target {old!r} not in {path}"
    path.write_text(txt.replace(old, new, 1))


def run_tamper_suite(root: Path) -> None:
    mutations = [
        ("01_t1_geom_factor", lambda d: mut_json(d / "data/theorem1_foster_chebyshev.json", lambda j: j["cases"][0].__setitem__("chebyshev_geom_factor", "0.0999"))),
        ("02_t1_middle_mode", lambda d: mut_json(d / "data/theorem1_foster_chebyshev.json", lambda j: j["cases"][3].__setitem__("worst_middle_mode", 3))),
        ("03_t1_lorentz_pole", lambda d: mut_json(d / "data/theorem1_foster_chebyshev.json", lambda j: j["cases"][0].__setitem__("lorentz_w1_over_wc", "1.25"))),
        ("04_t1_M2_tau0", lambda d: mut_json(d / "data/theorem1_foster_chebyshev.json", lambda j: j["M2_delay_matching_R2_a2lam"].__setitem__("common_excess_tau0_over_Leff_c0", "1.0"))),
        ("05_t2_bessel_frob2", lambda d: mut_json(d / "data/theorem2_waveguide_array.json", lambda j: j["bessel_infinite_array_table"][2].__setitem__("hankel_frob_sq_inf", "3.0"))),
        ("06_t2_svd_rank", lambda d: mut_json(d / "data/theorem2_waveguide_array.json", lambda j: j["finite_N_array_svd_table"][5].__setitem__("rank_eps_1e3", 2))),
        ("07_t2_miller_C_factor", lambda d: mut_json(d / "data/theorem2_waveguide_array.json", lambda j: j["finite_N_array_svd_table"][5].__setitem__("miller_C_eps_1e3", 9))),
        ("08_t2_coupler_alpha", lambda d: mut_json(d / "data/theorem2_waveguide_array.json", lambda j: j["si_slab_coupler_benchmark"].__setitem__("alpha_kappa_wc_dk_over_k", "+5.68"))),
        ("09_t3_fano_N1_bound", lambda d: mut_json(d / "data/theorem3_loss_fidelity.json", lambda j: j["loss_compression_table"][1].__setitem__("w0_tau_over_Qi_Fano_N1", "0.09"))),
        ("10_t3_fp_N1_bound", lambda d: mut_json(d / "data/theorem3_loss_fidelity.json", lambda j: j["loss_compression_table"][3].__setitem__("w0_tau_over_Qi_FP_N1", "0.99"))),
        ("11_t3_passivity_fid", lambda d: mut_json(d / "data/theorem3_loss_fidelity.json", lambda j: j["passivity_crosstalk_example"].__setitem__("min_modal_amp_fidelity_lb", "0.999"))),
        ("12_t4_shastri_Rmax_k2", lambda d: mut_json(d / "data/theorem4_literature_audit.json", lambda j: j["shastri_table1_audit"][0].__setitem__("Rmax_k2_calc", "2.5"))),
        ("13_t4_tmm_R_fit", lambda d: mut_json(d / "data/theorem4_literature_audit.json", lambda j: j["reshef_25layer_TMM_verification"]["TE_lossy"].__setitem__("R_fit_0_15deg", "5.5"))),
        ("14_t4_calcite_Ro", lambda d: mut_json(d / "data/theorem4_literature_audit.json", lambda j: j["reshef_calcite_o_ray_audit"].__setitem__("R_o_using_n_BG_1p4795", "0.895"))),
        ("15_proof_drop_anchor", lambda d: mut_text(d / "proof.md", "0.018853052540", "0.099999999999")),
        ("16_summary_tamper", lambda d: mut_json(d / "summary.json", lambda j: j.__setitem__("thm4_b1_TMM_TE_lossy_IL_max_dB", "3.3"))),
        ("17_t2_phase_budget_nb", lambda d: mut_json(d / "data/theorem2_waveguide_array.json", lambda j: j["discrete_mode_resonator_phase_budget_check"].__setitem__("exact_delta_phi_over_pi", "2.0"))),
        ("18_t2_N2_recurrence_R", lambda d: mut_json(d / "data/theorem2_waveguide_array.json", lambda j: j["finite_array_recurrence_counterexamples"][0].__setitem__("R_achieved", "1.0"))),
        ("19_t3_page_diff_delay", lambda d: mut_json(d / "data/theorem3_loss_fidelity.json", lambda j: j["page_2022_differential_delay_audit"].__setitem__("Qi_min_Fano_N1_pos_delay", "13542.4"))),
    ]
    rejected = 0
    for name, mut_fn in mutations:
        with tempfile.TemporaryDirectory() as td:
            copy_dir = Path(td) / "repo"
            shutil.copytree(root, copy_dir, ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"))
            mut_fn(copy_dir)
            # Run WITHOUT manifest hash check so each mathematical/content check itself must reject!
            env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
            proc = subprocess.run(
                [sys.executable, str(copy_dir / "verify.py"), "--no-manifest"],
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                timeout=30,
            )
            if proc.returncode == 0:
                raise AssertionError(f"TAMPER FAILED TO REJECT: {name}")
            rejected += 1
            print(f"TAMPER_REJECTED {name}")
    print(f"TAMPER_SUMMARY={rejected}/{len(mutations)}")
    if rejected != len(mutations):
        sys.exit(1)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--tamper", action="store_true")
    parser.add_argument("--no-manifest", action="store_true")
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    if args.tamper:
        run_tamper_suite(root)
    else:
        run_all(root, check_manifest=not args.no_manifest)


if __name__ == "__main__":
    main()
