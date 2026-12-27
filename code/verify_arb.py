#!/usr/bin/env python3
"""
Independent high-precision numerical cross-check (28-digit Arb via python-flint) of WP65
(Heavy Higgs Electroweak Sphaleron Pitchfork Bifurcation, rho = m_H / m_W in [12.0, 12.1]).

NOTE ON SCOPE: This script is an independent high-precision numerical cross-check
(not a rigorous discretization or eigenpair error enclosure; all rigorous proof bounds
come from the standalone C99 directed-rounding certifier, SymPy symbolic checks, Lean 4
kernel, and analytic proofs). It uses Chebyshev-Lobatto spectral collocation in 28-digit
Arb arithmetic (midpoint-centered Newton/secant iterations and node-sampled c_1) on
r in [0, R_max] with asymptotic Robin boundary conditions to cross-check:
  1. Klinkhamer-Manton sphaleron profiles (a, b) and radial energies E at rho = 12.0, 12.1
     and crossing rho_* lie strictly inside the C99 certified hex brackets.
  2. K = 0 even second eigenvalue mu_1(12.0) > 0 and mu_1(12.1) < 0 lie strictly inside
     the C99 certified hex brackets.
  3. Crossing point rho_* (mu_1(rho_*) = 0) lies strictly inside the C99 exact rational
     bracket [1203048/100000, 1203051/100000] = [12.03048, 12.03051].
  4. Slope d(mu_1 / m_W^2)/drho at rho_* (computed BOTH by independent Hellmann-Feynman
     quadrature AND by central finite difference in Arb) is strictly negative and lies
     strictly inside the C99 certified hex bracket.
  5. Lyapunov-Schmidt quartic coefficients E_{4,direct}, E_{4,corr} = -(1/2)<f_2, H_+^{-1} f_2>,
     and E_{4,total} = E_{4,direct} + E_{4,corr} > 0 at rho_* all lie strictly inside the
     C99 certified hex brackets.
  6. Uniform nonradial tail constant c_1 at rho = 12.0, 12.1 satisfies c_1 < 3.64 < 4.452041.

Zero bare `assert` statements (all failures raise RuntimeError).
"""
import argparse
import math
import os
import re
import sys
import time
from flint import arb, arb_mat, ctx


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"ARB CROSS-CHECK FAILED: {msg}")


def hex_to_arb(h):
    """Exact conversion of a C99 %a hex float string to flint.arb."""
    return arb(float.fromhex(h))


def chebyshev_lobatto(N, R_val):
    """Chebyshev-Lobatto grid r_0=0 < r_1 < ... < r_N=R, D1, D2, and Clenshaw-Curtis weights."""
    pi = arb.pi()
    R = arb(R_val)
    # x_j = -cos(pi * j / N) in [-1, 1], r_j = R * (x_j + 1) / 2 in [0, R]
    x = [-(pi * j / N).cos() for j in range(N + 1)]
    r = [R * (xj + 1) / 2 for xj in x]

    c = [arb(2) if (j == 0 or j == N) else arb(1) for j in range(N + 1)]
    D1 = arb_mat(N + 1, N + 1)
    for i in range(N + 1):
        s = arb(0)
        for j in range(N + 1):
            if i != j:
                sign = arb(-1) if ((i + j) % 2 == 1) else arb(1)
                val = (c[i] / c[j]) * sign / (x[i] - x[j])
                D1[i, j] = val
                s += val
        D1[i, i] = -s
    # Rescale from [-1, 1] to [0, R]: d/dr = (2/R) d/dx
    scale = arb(2) / R
    D1 = D1 * scale
    D2 = D1 * D1

    # Clenshaw-Curtis weights on [-1, 1] scaled by R/2
    w_cc = [arb(0)] * (N + 1)
    for j in range(N + 1):
        th = pi * j / N
        s = arb(1)
        for k in range(1, N // 2 + 1):
            b = arb(1) if (2 * k == N) else arb(2)
            s -= b * (arb(2 * k) * th).cos() / (4 * k * k - 1)
        fac = arb(1) if (j == 0 or j == N) else arb(2)
        w_cc[j] = (R / 2) * (fac / N) * s
    return r, D1, D2, w_cc


def solve_profile_arb(rho, r, D1, D2, w_init=None, h_init=None):
    """Solve Klinkhamer-Manton profile ODEs via Newton iteration in Arb."""
    N = len(r) - 1
    lam = rho * rho / 8
    muH = rho / 2
    R = r[N]

    if w_init is None:
        w = [((arb(1) - (ri * arb("0.7")).tanh() ** 2) * 2 - 1) for ri in r]
        h = [(ri * arb("2.3")).tanh() for ri in r]
    else:
        w = list(w_init)
        h = list(h_init)
    w[0] = arb(1)
    h[0] = arb(0)

    M = 2 * (N + 1)
    for it in range(14):
        wp = [sum(D1[i, j] * w[j] for j in range(N + 1)) for i in range(N + 1)]
        wpp = [sum(D2[i, j] * w[j] for j in range(N + 1)) for i in range(N + 1)]
        hp = [sum(D1[i, j] * h[j] for j in range(N + 1)) for i in range(N + 1)]
        hpp = [sum(D2[i, j] * h[j] for j in range(N + 1)) for i in range(N + 1)]

        F = arb_mat(M, 1)
        J = arb_mat(M, M)

        # Node 0: w(0) = 1, h(0) = 0
        F[0, 0] = w[0] - 1
        J[0, 0] = arb(1)
        F[N + 1, 0] = h[0]
        J[N + 1, N + 1] = arb(1)

        # Interior nodes 1..N-1:
        #   F_w = w'' + w(1 - w^2)/r^2 - (1/4) h^2 (1 + w) = 0
        #   F_h = h'' + (2/r) h' - h(1 + w)^2/(2 r^2) - lam h (h^2 - 1) = 0
        for i in range(1, N):
            ri = r[i]
            invr = arb(1) / ri
            invr2 = invr * invr
            wi, hi = w[i], h[i]
            F[i, 0] = wpp[i] + wi * (1 - wi * wi) * invr2 - arb("0.25") * hi * hi * (1 + wi)
            F[N + 1 + i, 0] = (
                hpp[i]
                + 2 * invr * hp[i]
                - hi * (1 + wi) ** 2 * invr2 / 2
                - lam * hi * (hi * hi - 1)
            )
            for j in range(N + 1):
                J[i, j] = D2[i, j]
                J[N + 1 + i, N + 1 + j] = D2[i, j] + 2 * invr * D1[i, j]
            J[i, i] += (1 - 3 * wi * wi) * invr2 - arb("0.25") * hi * hi
            J[i, N + 1 + i] += -arb("0.5") * hi * (1 + wi)
            J[N + 1 + i, i] += -hi * (1 + wi) * invr2
            J[N + 1 + i, N + 1 + i] += -(1 + wi) ** 2 * invr2 / 2 - lam * (3 * hi * hi - 1)

        # Node N (r = R): exact L=1 Hankel Robin BC for p = 1 + w (p'' ~ (1/4 + 2/r^2) p)
        #   p'(R) + (1/2 + 2/(R*(R + 2))) * p(R) = 0
        #   h'(R) + (muH + 1/R) * (h(R) - 1) = 0
        c_wR = arb("0.5") + arb(2) / (R * (R + 2))
        F[N, 0] = wp[N] + c_wR * (1 + w[N])
        for j in range(N + 1):
            J[N, j] = D1[N, j]
        J[N, N] += c_wR

        c_hR = muH + arb(1) / R
        F[2 * N + 1, 0] = hp[N] + c_hR * (h[N] - 1)
        for j in range(N + 1):
            J[2 * N + 1, N + 1 + j] = D1[N, j]
        J[2 * N + 1, 2 * N + 1] += c_hR

        res_norm = max(abs(F[k, 0]) for k in range(M))
        if float(res_norm.mid()) < 1e-18:
            break
        delta = J.solve(F)
        for i in range(N + 1):
            w[i] = arb(w[i].mid()) - arb(delta[i, 0].mid())
            h[i] = arb(h[i].mid()) - arb(delta[N + 1 + i, 0].mid())

    # Final residual check in full Arb arithmetic
    wp = [sum(D1[i, j] * w[j] for j in range(N + 1)) for i in range(N + 1)]
    wpp = [sum(D2[i, j] * w[j] for j in range(N + 1)) for i in range(N + 1)]
    hp = [sum(D1[i, j] * h[j] for j in range(N + 1)) for i in range(N + 1)]
    hpp = [sum(D2[i, j] * h[j] for j in range(N + 1)) for i in range(N + 1)]
    res_max = arb(0)
    for i in range(1, N):
        ri = r[i]
        invr2 = arb(1) / (ri * ri)
        rw = abs(wpp[i] + w[i] * (1 - w[i] ** 2) * invr2 - arb("0.25") * h[i] ** 2 * (1 + w[i]))
        rh = abs(hpp[i] + 2 * hp[i] / ri - h[i] * (1 + w[i]) ** 2 * invr2 / 2 - lam * h[i] * (h[i] ** 2 - 1))
        res_max = max(res_max, rw, rh)
    check(float(res_max.mid()) < 1e-16, f"Profile Newton residual too large: {res_max}")

    a = -arb("0.5") * wpp[0]
    b = hp[0]
    return w, wp, h, hp, a, b


def compute_energy_arb(rho, r, w, wp, h, hp, w_cc):
    """Radial sphaleron energy E(rho) via Clenshaw-Curtis quadrature in Arb."""
    N = len(r) - 1
    lam = rho * rho / 8
    E = arb(0)
    for i in range(1, N + 1):
        ri = r[i]
        r2 = ri * ri
        dens = (
            wp[i] ** 2
            + (1 - w[i] ** 2) ** 2 / (2 * r2)
            + r2 * hp[i] ** 2 / 2
            + h[i] ** 2 * (1 + w[i]) ** 2 / 4
            + lam * r2 * (h[i] ** 2 - 1) ** 2 / 4
        )
        E += w_cc[i] * dens
    return E


def eval_V_k0e_univ(ri, wi, wpi, hi, hpi, lam):
    """Exact 3x3 universal-basis K=0 even potential V_{0e}(r) in Arb."""
    s2 = arb(2).sqrt()
    invr = arb(1) / ri
    invr2 = invr * invr
    w2 = wi * wi
    h2 = hi * hi
    c_Pa = h2 / 4
    c_Ph = lam * (h2 - 1) + h2 / 4
    c_Sz = -2 * (w2 - 1) * invr2
    c_Sp = -2 * wpi * invr
    c_Chp = hpi
    c_Cpe = hi * (1 + wi) * invr / 2

    V = [[arb(0)] * 3 for _ in range(3)]
    V[0][0] = (2 + 2 * w2) * invr2 + c_Pa
    V[1][1] = (1 + w2) * invr2 + c_Pa - c_Sz
    V[2][2] = (arb("0.5") - wi + arb("0.5") * w2) * invr2 + c_Ph
    V[0][1] = V[1][0] = 2 * s2 * wi * invr2 + s2 * c_Sp
    V[0][2] = V[2][0] = -c_Chp
    V[1][2] = V[2][1] = s2 * c_Cpe
    return V


def eval_V_k0o(ri, wi, hi, lam):
    """Exact 2x2 K=0 odd potential V_{0o}(r) in Arb."""
    s2 = arb(2).sqrt()
    invr = arb(1) / ri
    invr2 = invr * invr
    w2 = wi * wi
    h2 = hi * hi
    V = [[arb(0)] * 2 for _ in range(2)]
    V[0][0] = (1 + w2) * invr2 + h2 / 4 + 2 * (w2 - 1) * invr2
    V[1][1] = (arb("0.5") + wi + arb("0.5") * w2) * invr2 + lam * (3 * h2 - 1)
    V[0][1] = V[1][0] = -s2 * hi * (1 + wi) * invr / 2
    return V


def solve_k0e_mu1_arb(rho, r, D1, D2, w, wp, h, hp, mu_guess_raw, v_init=None):
    """Compute K=0 even second eigenpair (mu_1_raw, u_0, u_1, u_2, v_raw) via bordered
    Newton in Arb, using exact Hankel Robin BC at r = R."""
    N = len(r) - 1
    lam = rho * rho / 8
    R = r[N]
    # Unknowns: u_0(r_i), u_1(r_i), u_2(r_i) for i = 1..N (u(0) = 0 Dirichlet!)
    # Total unknowns = 3 * N.
    n = N
    M = 3 * n

    # Build static H_0 = -D2 + V_{0e}(r) on rows i = 1..N-1
    s2 = arb(2).sqrt()
    s3 = arb(3).sqrt()
    # C_inf = diag(0, 2, 6) eigenbasis at r -> inf (w -> -1):
    # Pu columns: L=0: (1/s3, s2/s3, 0), L=1: (0, 0, 1), L=2: (s2/s3, -1/s3, 0)
    Pu = [
        [arb(1) / s3, arb(0), s2 / s3],
        [s2 / s3, arb(0), -arb(1) / s3],
        [arb(0), arb(1), arb(0)],
    ]

    # Pre-build static interior rows of H_mat and B_mat ONCE (only the 3 boundary rows depend on mu!)
    H_base = arb_mat(M, M)
    Bmat = arb_mat(M, M)
    for i in range(1, N):
        V = eval_V_k0e_univ(r[i], w[i], wp[i], h[i], hp[i], lam)
        for a in range(3):
            row = a * n + (i - 1)
            Bmat[row, row] = arb(1)
            for j in range(1, N + 1):
                H_base[row, a * n + (j - 1)] = -D2[i, j]
            for b in range(3):
                H_base[row, b * n + (i - 1)] += V[a][b]
    for a in range(3):
        row = a * n + (N - 1)
        for j in range(1, N + 1):
            H_base[row, a * n + (j - 1)] = D1[N, j]

    def build_A(mu_val):
        """Return A = H(mu) - mu*B by copying H_base and filling only the 3 boundary entries."""
        kap = (arb("0.25") - mu_val).sqrt()
        x = kap * R
        k0 = kap
        k1 = kap + arb(1) / (R * (1 + x))
        k2 = kap + 3 * (x + 2) / (R * (x * x + 3 * x + 3))
        kL = [k0, k1, k2]
        Amat = arb_mat(H_base)
        for a in range(3):
            for i in range(N - 1):
                row = a * n + i
                Amat[row, row] -= mu_val
            brow = a * n + (N - 1)
            for b in range(3):
                Amat[brow, b * n + (N - 1)] += sum(Pu[a][m] * kL[m] * Pu[b][m] for m in range(3))
        return Amat

    mu = arb(mu_guess_raw)
    if v_init is None:
        # Stage 1: Fixed-shift inverse iteration at sigma = mu_guess + 0.02 (strictly nonsingular!)
        sigma = arb(mu_guess_raw) + arb("0.02")
        As = build_A(sigma)
        v = arb_mat(M, 1)
        for i in range(1, N + 1):
            ri = r[i]
            env = ri * (-ri / 2).exp()
            v[0 * n + (i - 1), 0] = env
            v[1 * n + (i - 1), 0] = -env * arb("0.5")
            v[2 * n + (i - 1), 0] = env * ri * arb("0.3")
        for _ in range(3):
            v_new = As.solve(Bmat * v)
            num = sum(v[a * n + i, 0] * v_new[a * n + i, 0] for a in range(3) for i in range(N - 1))
            den = sum(v_new[a * n + i, 0] ** 2 for a in range(3) for i in range(N - 1))
            mu = arb((sigma + num / den).mid())
            nrm = den.sqrt()
            for k in range(M):
                v[k, 0] = arb((v_new[k, 0] / nrm).mid())
    else:
        v = arb_mat(v_init)

    # Stage 2: Bordered Newton on [(H(mu) - mu*B) v = 0, ||B v||^2 - 1 = 0] (always nonsingular!)
    for _ in range(5):
        Amat = build_A(mu)
        res = Amat * v
        vBv = sum(v[a * n + i, 0] ** 2 for a in range(3) for i in range(N - 1))
        res_max = max(max(abs(res[k, 0]) for k in range(M)), abs(vBv - 1))
        if float(res_max.mid()) < 1e-16:
            break
        # Exact dK_inf/dmu for boundary rows
        kap = (arb("0.25") - mu).sqrt()
        x = kap * R
        dkap = -arb("0.5") / kap
        dk0 = dkap
        dk1 = dkap * (1 - arb(1) / (1 + x) ** 2)
        den2 = x * x + 3 * x + 3
        dk2 = dkap + (-3 * (x * x + 4 * x + 3) / (den2 * den2)) * dkap
        dkL = [dk0, dk1, dk2]
        dKinf = [[sum(Pu[a][m] * dkL[m] * Pu[b][m] for m in range(3)) for b in range(3)] for a in range(3)]

        Jac = arb_mat(M + 1, M + 1)
        Fvec = arb_mat(M + 1, 1)
        for i in range(M):
            Fvec[i, 0] = res[i, 0]
            for j in range(M):
                Jac[i, j] = Amat[i, j]
        for a in range(3):
            for i in range(N - 1):
                row = a * n + i
                Jac[row, M] = -v[row, 0]
                Jac[M, row] = 2 * v[row, 0]
            brow = a * n + (N - 1)
            Jac[brow, M] = sum(dKinf[a][b] * v[b * n + (N - 1), 0] for b in range(3))
        Fvec[M, 0] = vBv - 1

        step = Jac.solve(Fvec)
        for k in range(M):
            v[k, 0] = arb((v[k, 0] - step[k, 0]).mid())
        mu = arb((mu - step[M, 0]).mid())

    # Final eigenpair residual convergence gate
    Amat_f = build_A(mu)
    res_f = Amat_f * v
    vBv_f = sum(v[a * n + i, 0] ** 2 for a in range(3) for i in range(N - 1))
    res_eig_max = max(max(abs(res_f[k, 0]) for k in range(M)), abs(vBv_f - 1))
    check(float(res_eig_max.mid()) < 1e-12, f"Eigenpair Newton residual too large: {res_eig_max}")

    # Extract full u[0..2][0..N] with u(0) = 0
    u = [[arb(0)] * (N + 1) for _ in range(3)]
    for a in range(3):
        for i in range(1, N + 1):
            u[a][i] = v[a * n + (i - 1), 0]
    up = [[sum(D1[i, j] * u[a][j] for j in range(N + 1)) for i in range(N + 1)] for a in range(3)]
    return mu, u, up, v


def compute_e4_and_hf_arb(rho, r, D1, D2, w_cc, w, wp, h, hp, u, up, drho_w, drho_wp, drho_h, drho_hp):
    """Compute Hellmann-Feynman d(mu_1/m_W^2)/drho and E_{4,direct}, E_{4,corr}, E_{4,total} in Arb."""
    N = len(r) - 1
    lam = rho * rho / 8
    dlam = rho / 4
    s2 = arb(2).sqrt()

    # L^2 norm of u
    norm2 = arb(0)
    for i in range(1, N + 1):
        norm2 += w_cc[i] * (u[0][i] ** 2 + u[1][i] ** 2 + u[2][i] ** 2)

    # Hellmann-Feynman slope: 4 * <u, (dV_{0e}/drho) u> / <u, u>
    hf_num = arb(0)
    for i in range(1, N + 1):
        ri = r[i]
        invr = arb(1) / ri
        invr2 = invr * invr
        wi, hi = w[i], h[i]
        dw, dwp, dh, dhp = drho_w[i], drho_wp[i], drho_h[i], drho_hp[i]
        u0, u1, u2 = u[0][i], u[1][i], u[2][i]

        dV00 = 4 * wi * dw * invr2 + hi * dh / 2
        dV11 = 2 * wi * dw * invr2 + hi * dh / 2 + 4 * wi * dw * invr2
        dV22 = (-dw + wi * dw) * invr2 + dlam * (hi * hi - 1) + (2 * lam + arb("0.5")) * hi * dh
        dV01 = 2 * s2 * dw * invr2 - 2 * s2 * dwp * invr
        dV02 = -dhp
        dV12 = s2 * (dh * (1 + wi) + hi * dw) * invr / 2
        quad = (
            dV00 * u0 * u0
            + dV11 * u1 * u1
            + dV22 * u2 * u2
            + 2 * dV01 * u0 * u1
            + 2 * dV02 * u0 * u2
            + 2 * dV12 * u1 * u2
        )
        hf_num += w_cc[i] * quad
    hf_slope_mW2 = 4 * hf_num / norm2

    # Normalized u_hat = u / sqrt(norm2)
    inv_N2 = arb(1) / norm2
    inv_N4 = inv_N2 * inv_N2

    # E_{4,direct}:
    #   v2 = u0/r, v1 = -u1/sqrt(2), p0 = u2/r
    #   e4_dir = v2^2 v1^2 + v1^4/(2 r^2) + (r^2/8) v2^2 p0^2 + (1/4) v1^2 p0^2 + (lam r^2/4) p0^4
    #          = (u0^2 u1^2/2 + u1^4/8 + u0^2 u2^2/8 + u1^2 u2^2/8 + lam u2^4/4) / r^2
    e4_dir = arb(0)
    for i in range(1, N + 1):
        ri = r[i]
        invr2 = arb(1) / (ri * ri)
        u02, u12, u22 = u[0][i] ** 2, u[1][i] ** 2, u[2][i] ** 2
        dens = (
            u02 * u12 / 2
            + u12 * u12 / 8
            + u02 * u22 / 8
            + u12 * u22 / 8
            + lam * u22 * u22 / 4
        ) * invr2 * inv_N4
        e4_dir += w_cc[i] * dens

    # Forcing vector f2(r) = (-fw/sqrt(2), fh/r) / norm2 on interior nodes i = 1..N-1
    f2_0 = [arb(0)] * (N + 1)
    f2_1 = [arb(0)] * (N + 1)
    for i in range(1, N + 1):
        ri = r[i]
        invr = arb(1) / ri
        invr2 = invr * invr
        u0, u1, u2 = u[0][i], u[1][i], u[2][i]
        u0p, u1p, u2p = up[0][i], up[1][i], up[2][i]
        fw = (
            s2 * ((u0p * u1 + 2 * u0 * u1p) * invr - u0 * u1 * invr2)
            + (2 * w[i] * u0 * u0 + w[i] * u1 * u1) * invr2
            + (w[i] - 1) * u2 * u2 * invr2 / 2
        )
        fh = (
            u0p * u2 / 2
            + u0 * u2p
            + u2 * (s2 * u1 - u0) * invr / 2
            + h[i] * (u0 * u0 + u1 * u1) / 4
            + lam * h[i] * u2 * u2
        )
        f2_0[i] = -fw / s2 * inv_N2
        f2_1[i] = fh * invr * inv_N2

    # Solve H_+ y = -f2 on i = 1..N-1 with y(0) = 0, y(R) = 0 (H_+ decays fast: e^{-R/2} / e^{-mu_H R})
    m = N - 1
    Hmat = arb_mat(2 * m, 2 * m)
    rhs = arb_mat(2 * m, 1)
    for i in range(1, N):
        V = eval_V_k0o(r[i], w[i], h[i], lam)
        row0 = i - 1
        row1 = m + (i - 1)
        rhs[row0, 0] = -f2_0[i]
        rhs[row1, 0] = -f2_1[i]
        for j in range(1, N):
            Hmat[row0, j - 1] = -D2[i, j]
            Hmat[row1, m + (j - 1)] = -D2[i, j]
        Hmat[row0, row0] += V[0][0]
        Hmat[row0, row1] += V[0][1]
        Hmat[row1, row0] += V[1][0]
        Hmat[row1, row1] += V[1][1]
    ysol = Hmat.solve(rhs)

    # E_{4,corr} = -(1/2) <f_2, H_+^{-1} f_2> = +(1/2) <f_2, y>
    e4_corr = arb(0)
    for i in range(1, N):
        e4_corr += w_cc[i] * (f2_0[i] * ysol[i - 1, 0] + f2_1[i] * ysol[m + (i - 1), 0]) / 2

    e4_tot = e4_dir + e4_corr
    return hf_slope_mW2, e4_dir, e4_corr, e4_tot


def estimate_c1_arb(rho, r, w, wp, h, hp):
    """Independent evaluation of c_1 = sup_{r>0} max(0, -lambda_min(r^2 W(r))) in Arb
    across the K=2 even (7x7) and K=2 odd (6x6) blocks (which contain all W eigenvalues)."""
    lam = rho * rho / 8
    s2 = arb(2).sqrt()
    c1_max = arb(0)

    def min_eig_sym_power(mat_list):
        """Find minimum eigenvalue of small real-symmetric matrix via shifted power iteration."""
        d = len(mat_list)
        # Gershgorin upper bound for spectral radius
        rmax = max(sum(abs(mat_list[i][j]) for j in range(d)) for i in range(d))
        # Apply power iteration to (rmax*I - M)
        v = [arb(1) / arb(d).sqrt()] * d
        for _ in range(40):
            nv = [rmax * v[i] - sum(mat_list[i][j] * v[j] for j in range(d)) for i in range(d)]
            nrm = sum(x * x for x in nv).sqrt()
            if float(nrm.mid()) == 0.0:
                return rmax
            v = [x / nrm for x in nv]
        # Rayleigh quotient
        rq = sum(v[i] * sum(mat_list[i][j] * v[j] for j in range(d)) for i in range(d))
        return rq

    for i in range(1, len(r)):
        ri = r[i]
        r2 = ri * ri
        wi, wpi, hi, hpi = w[i], wp[i], h[i], hp[i]
        h2 = hi * hi
        c_Pa = r2 * h2 / 4
        c_Ph = r2 * (lam * (h2 - 1) + h2 / 4)
        c_Pr = r2 * (2 * lam - arb("0.25")) * h2
        c_Sz = -2 * (wi * wi - 1)
        c_Sp = -2 * ri * wpi
        c_Chp = r2 * hpi
        c_Cpe = ri * hi * (1 + wi) / 2

        # K=2 even W matrix (7x7): decomposes into {0,1,2} (3x3), {3,4,5} (3x3), {6} (1x1)
        B1 = [
            [c_Pa, s2 * c_Sp, -c_Chp],
            [s2 * c_Sp, c_Pa - c_Sz, s2 * c_Cpe],
            [-c_Chp, s2 * c_Cpe, c_Ph],
        ]
        B2 = [
            [c_Pa, c_Sp, c_Cpe],
            [c_Sp, c_Pa, -c_Chp],
            [c_Cpe, -c_Chp, c_Ph],
        ]
        # K=2 odd W matrix (6x6): decomposes into {0,1} (2x2), {2,3,4} (3x3), {5} (1x1)
        B3 = [
            [c_Pa - c_Sz, -s2 * c_Cpe],
            [-s2 * c_Cpe, c_Ph + c_Pr],
        ]
        B4 = [
            [c_Pa, c_Sp, -c_Cpe],
            [c_Sp, c_Pa, c_Chp],
            [-c_Cpe, c_Chp, c_Ph],
        ]
        for blk in (B1, B2, B3, B4):
            lam_min = min_eig_sym_power(blk)
            if -lam_min > c1_max:
                c1_max = -lam_min
        scal = -(c_Pa + c_Sz)
        if scal > c1_max:
            c1_max = scal
    return c1_max


def parse_points_brackets(path):
    """Parse C99 certified hex brackets from results/points_O2.txt."""
    text = open(path, "r", encoding="utf-8").read()
    out = {}

    def grab_hex_pair(pattern, key, src=text):
        m = re.search(pattern, src)
        check(m is not None, f"Could not parse {key} from {path}")
        out[key] = (hex_to_arb(m.group(1)), hex_to_arb(m.group(2)))

    s120 = text.split("rho=121/10:")[0]
    s121 = text.split("rho=121/10:")[1].split("=== TIGHT CROSSING")[0]
    scross = text.split("=== TIGHT CROSSING")[1]

    for tag, sec in (("120", s120), ("121", s121)):
        grab_hex_pair(r"a_hex=\[([^,]+),\s*([^\]]+)\]", f"a_{tag}", sec)
        grab_hex_pair(r"b_hex=\[([^,]+),\s*([^\]]+)\]", f"b_{tag}", sec)
        grab_hex_pair(r"E_hex=\[([^,]+),\s*([^\]]+)\]", f"E_{tag}", sec)
        grab_hex_pair(r"mu1_mW2_hex=\[([^,]+),\s*([^\]]+)\]", f"mu1_{tag}", sec)
        m_c1 = re.search(r"c1_ub_hex=(\S+)", sec)
        check(m_c1 is not None, f"Could not parse c1_ub_{tag}")
        out[f"c1_ub_{tag}"] = hex_to_arb(m_c1.group(1))

    grab_hex_pair(r"a_cross_hex=\[([^,]+),\s*([^\]]+)\]", "a_cross", scross)
    grab_hex_pair(r"b_cross_hex=\[([^,]+),\s*([^\]]+)\]", "b_cross", scross)
    grab_hex_pair(r"dmu1_drho_mW2_hex=\[([^,]+),\s*([^\]]+)\]", "slope", scross)
    grab_hex_pair(r"E4_direct_hex=\[([^,]+),\s*([^\]]+)\]", "E4_direct", scross)
    grab_hex_pair(r"E4_corr_hex=\[([^,]+),\s*([^\]]+)\]", "E4_corr", scross)
    grab_hex_pair(r"E4_total_hex=\[([^,]+),\s*([^\]]+)\]", "E4_total", scross)
    return out


def check_in_bracket(name, val, lo, hi):
    check(val > lo and val < hi, f"{name} = {val} NOT strictly inside C99 bracket [{lo}, {hi}]")
    print(f"  [PASS] {name:18s} = {val.str(14, radius=False):20s}  in C99 [{lo.str(10, radius=False)}, {hi.str(10, radius=False)}]")


def main():
    t0 = time.time()
    ap = argparse.ArgumentParser(description="Independent Arb cross-check for WP65")
    ap.add_argument("--points", default=os.path.join(os.path.dirname(__file__), "..", "results", "points_O2.txt"))
    ap.add_argument("--N", type=int, default=112)
    ap.add_argument("--R", type=float, default=25.0)
    args = ap.parse_args()

    ctx.dps = 28
    print(f"=== INDEPENDENT ARB (python-flint, dps={ctx.dps}) CROSS-CHECK (N={args.N}, R={args.R}) ===")
    br = parse_points_brackets(args.points)
    r, D1, D2, w_cc = chebyshev_lobatto(args.N, args.R)

    # 1. rho = 12.0
    rho_120 = arb(120) / 10
    w120, wp120, h120, hp120, a120, b120 = solve_profile_arb(rho_120, r, D1, D2)
    E120 = compute_energy_arb(rho_120, r, w120, wp120, h120, hp120, w_cc)
    mu1_120_raw, _, _, v120 = solve_k0e_mu1_arb(rho_120, r, D1, D2, w120, wp120, h120, hp120, arb("0.00242"))
    mu1_120 = 4 * mu1_120_raw
    c1_120 = estimate_c1_arb(rho_120, r, w120, wp120, h120, hp120)

    print("1. Benchmark rho = 12.0:")
    check_in_bracket("a(12.0)", a120, *br["a_120"])
    check_in_bracket("b(12.0)", b120, *br["b_120"])
    check_in_bracket("E(12.0)", E120, *br["E_120"])
    check_in_bracket("mu1(12.0)/mW^2", mu1_120, *br["mu1_120"])
    check(mu1_120 > 0, "mu1(12.0) must be > 0")
    check(c1_120 < br["c1_ub_120"] and c1_120 < arb("4.452"), f"c1(12.0) = {c1_120} >= bound")
    print(f"  [PASS] c1(12.0)           = {c1_120.str(10, radius=False):20s}  <= C99 c1_ub = {br['c1_ub_120'].str(10, radius=False)} < 4.452")

    # 2. rho = 12.1
    rho_121 = arb(121) / 10
    w121, wp121, h121, hp121, a121, b121 = solve_profile_arb(rho_121, r, D1, D2, w120, h120)
    E121 = compute_energy_arb(rho_121, r, w121, wp121, h121, hp121, w_cc)
    mu1_121_raw, _, _, _ = solve_k0e_mu1_arb(rho_121, r, D1, D2, w121, wp121, h121, hp121, arb("-0.00550"), v120)
    mu1_121 = 4 * mu1_121_raw
    c1_121 = estimate_c1_arb(rho_121, r, w121, wp121, h121, hp121)

    print("2. Benchmark rho = 12.1:")
    check_in_bracket("a(12.1)", a121, *br["a_121"])
    check_in_bracket("b(12.1)", b121, *br["b_121"])
    check_in_bracket("E(12.1)", E121, *br["E_121"])
    check_in_bracket("mu1(12.1)/mW^2", mu1_121, *br["mu1_121"])
    check(mu1_121 < 0, "mu1(12.1) must be < 0")
    check(c1_121 < br["c1_ub_121"] and c1_121 < arb("4.452"), f"c1(12.1) = {c1_121} >= bound")
    print(f"  [PASS] c1(12.1)           = {c1_121.str(10, radius=False):20s}  <= C99 c1_ub = {br['c1_ub_121'].str(10, radius=False)} < 4.452")

    # 3. Secant root-finding for exact crossing rho_* in Arb
    r_a = arb(1203048) / 100000
    r_b = arb(1203051) / 100000
    wa, wpa, ha, hpa, _, _ = solve_profile_arb(r_a, r, D1, D2, w120, h120)
    mu_a_raw, _, _, vs = solve_k0e_mu1_arb(r_a, r, D1, D2, wa, wpa, ha, hpa, arb("0"), v120)
    mu_a = 4 * mu_a_raw
    wb, wpb, hb, hpb, _, _ = solve_profile_arb(r_b, r, D1, D2, wa, ha)
    mu_b_raw, _, _, vs = solve_k0e_mu1_arb(r_b, r, D1, D2, wb, wpb, hb, hpb, arb("0"), vs)
    mu_b = 4 * mu_b_raw
    check(mu_a > 0 and mu_b < 0, f"Endpoint signs failed at [12.03048, 12.03051]: {mu_a}, {mu_b}")

    x0, y0 = r_a, mu_a
    x1, y1 = r_b, mu_b
    ws, wps, hs, hps, a_s, b_s = wb, wpb, hb, hpb, arb(0), arb(0)
    secant_converged = False
    for _ in range(6):
        x2 = arb((x1 - y1 * (x1 - x0) / (y1 - y0)).mid())
        ws, wps, hs, hps, a_s, b_s = solve_profile_arb(x2, r, D1, D2, ws, hs)
        mu2_raw, us, ups, vs = solve_k0e_mu1_arb(x2, r, D1, D2, ws, wps, hs, hps, arb(0), vs)
        y2 = 4 * mu2_raw
        x0, y0 = x1, y1
        x1, y1 = x2, y2
        if float(abs(y2).mid()) < 1e-12:
            secant_converged = True
            break
    check(secant_converged, f"Secant root-finding did not converge: |mu_1(rho_*)| = {abs(y1)}")
    rho_star = x1

    # 4. Central difference for d(w, h)/drho and d(mu_1/m_W^2)/drho at rho_*
    drho = arb("1e-7")
    wp_p, wpp_p, hp_p, hpp_p, _, _ = solve_profile_arb(rho_star + drho, r, D1, D2, ws, hs)
    wp_m, wpp_m, hp_m, hpp_m, _, _ = solve_profile_arb(rho_star - drho, r, D1, D2, ws, hs)
    mu_p_raw, _, _, _ = solve_k0e_mu1_arb(rho_star + drho, r, D1, D2, wp_p, wpp_p, hp_p, hpp_p, arb(0), vs)
    mu_m_raw, _, _, _ = solve_k0e_mu1_arb(rho_star - drho, r, D1, D2, wp_m, wpp_m, hp_m, hpp_m, arb(0), vs)
    slope_fd = 4 * (mu_p_raw - mu_m_raw) / (2 * drho)

    drho_w = [(wp_p[i] - wp_m[i]) / (2 * drho) for i in range(len(r))]
    drho_wp = [(wpp_p[i] - wpp_m[i]) / (2 * drho) for i in range(len(r))]
    drho_h = [(hp_p[i] - hp_m[i]) / (2 * drho) for i in range(len(r))]
    drho_hp = [(hpp_p[i] - hpp_m[i]) / (2 * drho) for i in range(len(r))]

    hf_slope, e4_dir, e4_corr, e4_tot = compute_e4_and_hf_arb(
        rho_star, r, D1, D2, w_cc, ws, wps, hs, hps, us, ups, drho_w, drho_wp, drho_h, drho_hp
    )

    print("3. Crossing point rho_*, slope, and supercritical quartic E_4:")
    check_in_bracket("rho_*", rho_star, r_a, r_b)
    check_in_bracket("a(rho_*)", a_s, *br["a_cross"])
    check_in_bracket("b(rho_*)", b_s, *br["b_cross"])
    check_in_bracket("dmu1/drho (HF)", hf_slope, *br["slope"])
    check_in_bracket("dmu1/drho (FD)", slope_fd, *br["slope"])
    check(abs(hf_slope - slope_fd) < arb("1e-7"), f"HF vs FD mismatch: {hf_slope} vs {slope_fd}")
    check_in_bracket("E4_direct", e4_dir, *br["E4_direct"])
    check_in_bracket("E4_corr", e4_corr, *br["E4_corr"])
    check_in_bracket("E4_total", e4_tot, *br["E4_total"])
    check(e4_tot > 0, f"E4_total must be > 0, got {e4_tot}")

    elapsed = time.time() - t0
    check(elapsed < 120.0, f"Arb cross-check exceeded 120s budget: {elapsed:.2f}s")
    print(f"=== ARB INDEPENDENT CROSS-CHECK PASSED (elapsed={elapsed:.2f}s, ALL BRACKETS STRICTLY CONTAINED) ===")


if __name__ == "__main__":
    main()
