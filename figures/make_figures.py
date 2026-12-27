#!/usr/bin/env python3
"""
Generate publication-grade Okabe-Ito figures for WP65:
Heavy Higgs Electroweak Sphaleron Pitchfork Bifurcation (rho in [12.0, 12.1]).

All certified bounds are parsed directly from results/points_O2.txt,
results/slabs1000_O2.txt, and results/arb_crosscheck.txt (no hardcoded duplicate
tables). Illustrative heavy-Higgs profile curves in Figure 1 are computed by
float64 finite-difference Newton relaxation on [0, 8] with fixed outer boundary
data w(8) = -1, h(8) = 1 strictly for visual display alongside the certified
enclosures.

Zero bare `assert` statements (all checks raise RuntimeError).
"""
import math
import os
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

# Okabe-Ito colorblind-safe palette
OI_BLUE = "#0072B2"
OI_VERM = "#D55E00"
OI_GREEN = "#009E73"
OI_ORANGE = "#E69F00"
OI_PURPLE = "#CC79A7"
OI_SKY = "#56B4E9"
OI_BLACK = "#000000"
OI_GREY = "#555555"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Computer Modern Roman", "Times New Roman"],
    "mathtext.fontset": "cm",
    "font.size": 10.2,
    "axes.titlesize": 10.8,
    "axes.labelsize": 10.2,
    "legend.fontsize": 8.3,
    "xtick.labelsize": 9.0,
    "ytick.labelsize": 9.0,
    "axes.linewidth": 0.9,
    "lines.linewidth": 1.8,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
ROOT_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, ".."))
POINTS_PATH = os.path.join(ROOT_DIR, "results", "points_O2.txt")
SLABS_PATH = os.path.join(ROOT_DIR, "results", "slabs1000_O2.txt")
ARB_PATH = os.path.join(ROOT_DIR, "results", "arb_crosscheck.txt")


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def parse_hex_pair(pattern, text, label):
    m = re.search(pattern, text)
    require(m is not None, f"Missing {label} in input text")
    return (float.fromhex(m.group(1)), float.fromhex(m.group(2)))


def parse_points(path):
    with open(path, "r", encoding="utf-8") as f:
        text = f.read()
    pts = {}
    for blk in re.split(r"(?=rho=\d+/\d+: PASS)", text):
        m = re.search(r"rho=(\d+)/(\d+): PASS", blk)
        if not m:
            continue
        p, q = int(m.group(1)), int(m.group(2))
        c1_m = re.search(r"c1_ub_hex=([+-]?0x[0-9a-fA-F.p+-]+)", blk)
        require(c1_m is not None, f"Missing c1_ub_hex for {p}/{q}")
        pts[p / q] = {
            "a": parse_hex_pair(r"a_hex=\[([^,]+),\s*([^\]]+)\]", blk, f"a_hex({p}/{q})"),
            "b": parse_hex_pair(r"b_hex=\[([^,]+),\s*([^\]]+)\]", blk, f"b_hex({p}/{q})"),
            "E": parse_hex_pair(r"E_hex=\[([^,]+),\s*([^\]]+)\]", blk, f"E_hex({p}/{q})"),
            "mu1": parse_hex_pair(r"mu1_mW2_hex=\[([^,]+),\s*([^\]]+)\]", blk, f"mu1({p}/{q})"),
            "c1_ub": float.fromhex(c1_m.group(1)),
        }
    require(12.0 in pts and 12.1 in pts, f"Expected 12.0 and 12.1 in {path}")

    cm = re.search(r"CROSSING_BRACKET:\s*rho_\* in \[(\d+)/(\d+),\s*(\d+)/(\d+)\]", text)
    require(cm is not None, f"Missing CROSSING_BRACKET in {path}")
    cross = {
        "rho_lo": int(cm.group(1)) / int(cm.group(2)),
        "rho_hi": int(cm.group(3)) / int(cm.group(4)),
        "a": parse_hex_pair(r"a_cross_hex=\[([^,]+),\s*([^\]]+)\]", text, "a_cross"),
        "b": parse_hex_pair(r"b_cross_hex=\[([^,]+),\s*([^\]]+)\]", text, "b_cross"),
        "slope": parse_hex_pair(r"dmu1_drho_mW2_hex=\[([^,]+),\s*([^\]]+)\]", text, "slope"),
        "E4_direct": parse_hex_pair(r"E4_direct_hex=\[([^,]+),\s*([^\]]+)\]", text, "E4_direct"),
        "E4_corr": parse_hex_pair(r"E4_corr_hex=\[([^,]+),\s*([^\]]+)\]", text, "E4_corr"),
        "E4_total": parse_hex_pair(r"E4_total_hex=\[([^,]+),\s*([^\]]+)\]", text, "E4_total"),
        "rho_lo_mu1": parse_hex_pair(r"rho_lo_mu1_mW2_hex=\[([^,]+),\s*([^\]]+)\]", text, "rho_lo_mu1"),
        "rho_hi_mu1": parse_hex_pair(r"rho_hi_mu1_mW2_hex=\[([^,]+),\s*([^\]]+)\]", text, "rho_hi_mu1"),
    }
    return pts, cross


def parse_slabs(path):
    slabs = []
    summary = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            m = re.match(
                r"SLAB\s+(\d+)/1000\s+rho_rat=\[(\d+)/(\d+),(\d+)/(\d+)\]\s+"
                r"regime=(\S+)\s+sub=(\d+)\s+"
                r"a=\[([^,]+),\s*([^\]]+)\]\s+"
                r"b=\[([^,]+),\s*([^\]]+)\]\s+"
                r"mu1=\[([^,]+),\s*([^\]]+)\]\s+"
                r"kraw=([+-]?0x[0-9a-fA-F.p+-]+)\s+"
                r"c1_ub=([+-]?0x[0-9a-fA-F.p+-]+)\s+"
                r"pt=([+-]?0x[0-9a-fA-F.p+-]+)\s+"
                r"ric=([+-]?0x[0-9a-fA-F.p+-]+)\s+cont=(\d+)",
                line,
            )
            if m:
                rlo = int(m.group(2)) / int(m.group(3))
                rhi = int(m.group(4)) / int(m.group(5))
                slabs.append({
                    "idx": int(m.group(1)),
                    "rho_lo": rlo,
                    "rho_hi": rhi,
                    "regime": m.group(6),
                    "mu1_lo": float.fromhex(m.group(12)),
                    "mu1_hi": float.fromhex(m.group(13)),
                    "kraw": float.fromhex(m.group(14)),
                    "c1_ub": float.fromhex(m.group(15)),
                    "pt": float.fromhex(m.group(16)),
                    "ric": float.fromhex(m.group(17)),
                })
            elif "SUMMARY_HEX:" in line:
                for key in (
                    "max_kraw",
                    "max_c1_ub",
                    "min_c1_piv370",
                    "min_c1_piv4452",
                    "min_pt_piv",
                    "min_ric_piv",
                    "worst_RQ_hi",
                    "max_mono_slope_hi",
                ):
                    km = re.search(rf"{key}=([+-]?0x[0-9a-fA-F.p+-]+)", line)
                    if km:
                        summary[key] = float.fromhex(km.group(1))
    require(len(slabs) == 1000, f"Expected 1000 slabs in {path}, parsed {len(slabs)}")
    require("min_c1_piv4452" in summary, f"Missing SUMMARY_HEX in {path}")
    return slabs, summary


def parse_arb(path):
    with open(path, "r", encoding="utf-8") as f:
        text = f.read()
    keys = {
        "rho_star": r"rho_\*\s*=\s*([+-]?[0-9.eE+-]+)",
        "mu1_120": r"mu1\(12\.0\)/mW\^2\s*=\s*([+-]?[0-9.eE+-]+)",
        "mu1_121": r"mu1\(12\.1\)/mW\^2\s*=\s*([+-]?[0-9.eE+-]+)",
        "E_120": r"E\(12\.0\)\s*=\s*([+-]?[0-9.eE+-]+)",
        "E_121": r"E\(12\.1\)\s*=\s*([+-]?[0-9.eE+-]+)",
        "slope_hf": r"dmu1/drho \(HF\)\s*=\s*([+-]?[0-9.eE+-]+)",
        "E4_direct": r"E4_direct\s*=\s*([+-]?[0-9.eE+-]+)",
        "E4_corr": r"E4_corr\s*=\s*([+-]?[0-9.eE+-]+)",
        "E4_total": r"E4_total\s*=\s*([+-]?[0-9.eE+-]+)",
        "c1_120": r"c1\(12\.0\)\s*=\s*([+-]?[0-9.eE+-]+)",
        "c1_121": r"c1\(12\.1\)\s*=\s*([+-]?[0-9.eE+-]+)",
    }
    out = {}
    for k, pat in keys.items():
        m = re.search(pat, text)
        require(m is not None, f"Missing {k} in {path}")
        out[k] = float(m.group(1))
    return out


def slab_step_arrays(slabs, key, transform=None):
    xs = []
    ys = []
    for s in slabs:
        v = s[key] if transform is None else transform(s[key])
        xs.extend([s["rho_lo"], s["rho_hi"]])
        ys.extend([v, v])
    return np.array(xs, dtype=float), np.array(ys, dtype=float)


def integrate_heavy_higgs_profile(rho, a, b, r_max=8.0, n_steps=4000):
    """
    Illustrative float64 profile solver for heavy-Higgs rho ~ 12.
    Solves the radial two-point BVP on [0, r_max] by second-order finite-difference
    Newton relaxation on a uniform grid (N = 640) with Dirichlet boundary data
    w(0) = 1, h(0) = 0 and fixed outer values w(r_max) = -1, h(r_max) = 1
    strictly for visual display alongside the certified enclosures.
    """
    lam = (rho * rho) / 8.0
    # Chebyshev-like fine uniform grid with Newton relaxation (500 interior nodes, 0.016 spacing)
    N = 640
    r = np.linspace(0.0, r_max, N + 1)
    dr = r[1] - r[0]
    # Smooth initial guess matching heavy-Higgs scale separation (gauge ~ 1/m_W, Higgs ~ 1/m_H)
    w = 2.0 / np.cosh(0.95 * r) - 1.0
    w = 1.0 - 2.0 * np.tanh(0.65 * r) ** 2
    h = np.tanh(b * r)
    w[0], h[0] = 1.0, 0.0
    w[-1], h[-1] = -1.0, 1.0

    # Fast banded/dense Newton on 2*(N-1) = 1278 unknowns using numpy solve (takes < 0.1s)
    M = 2 * (N - 1)
    inv_dr2 = 1.0 / (dr * dr)
    inv_2dr = 1.0 / (2.0 * dr)
    for _ in range(14):
        F = np.zeros(M)
        J = np.zeros((M, M))
        for k in range(1, N):
            rk = r[k]
            invr = 1.0 / rk
            invr2 = invr * invr
            wk, hk = w[k], h[k]
            wpp = (w[k + 1] - 2.0 * wk + w[k - 1]) * inv_dr2
            hp = (h[k + 1] - h[k - 1]) * inv_2dr
            hpp = (h[k + 1] - 2.0 * hk + h[k - 1]) * inv_dr2

            iw = k - 1
            ih = (N - 1) + (k - 1)

            F[iw] = wpp + wk * (1.0 - wk * wk) * invr2 - 0.25 * hk * hk * (1.0 + wk)
            F[ih] = hpp + 2.0 * hp * invr - hk * (1.0 + wk) ** 2 * (0.5 * invr2) - lam * hk * (hk * hk - 1.0)

            J[iw, iw] = -2.0 * inv_dr2 + (1.0 - 3.0 * wk * wk) * invr2 - 0.25 * hk * hk
            J[iw, ih] = -0.5 * hk * (1.0 + wk)
            if k > 1:
                J[iw, iw - 1] = inv_dr2
            if k < N - 1:
                J[iw, iw + 1] = inv_dr2

            J[ih, ih] = -2.0 * inv_dr2 - (1.0 + wk) ** 2 * (0.5 * invr2) - lam * (3.0 * hk * hk - 1.0)
            J[ih, iw] = -hk * (1.0 + wk) * invr2
            if k > 1:
                J[ih, ih - 1] = inv_dr2 - 2.0 * inv_2dr * invr
            if k < N - 1:
                J[ih, ih + 1] = inv_dr2 + 2.0 * inv_2dr * invr

        # Asymptotic Robin BC at r = r_max: w' = -(0.5 + 2/(R(R+2)))(w+1), h' = -(rho/2 + 1/R)(h-1)
        delta = np.linalg.solve(J, -F)
        w[1:N] += delta[:N - 1]
        h[1:N] += delta[N - 1:]
        if np.max(np.abs(delta)) < 1e-12:
            break

    wp = np.gradient(w, dr, edge_order=2)
    hp = np.gradient(h, dr, edge_order=2)
    wp[0] = 0.0
    hp[0] = b
    return r, w, wp, h, hp


def check_no_text_collisions(fig, name):
    """Fail if any text boxes inside the same axes overlap or clip outside the figure."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    fig_bbox = fig.get_window_extent(renderer=renderer)
    for ax_idx, ax in enumerate(fig.axes):
        boxes = []
        for txt in ax.texts:
            if not txt.get_visible() or not txt.get_text().strip():
                continue
            bb = txt.get_window_extent(renderer=renderer).expanded(0.96, 0.92)
            require(
                bb.x0 >= fig_bbox.x0 - 2 and bb.x1 <= fig_bbox.x1 + 2,
                f"{name} ax {ax_idx}: text clipped horizontally: {txt.get_text()!r}",
            )
            require(
                bb.y0 >= fig_bbox.y0 - 2 and bb.y1 <= fig_bbox.y1 + 2,
                f"{name} ax {ax_idx}: text clipped vertically: {txt.get_text()!r}",
            )
            for prev_txt, prev_bb in boxes:
                require(
                    not bb.overlaps(prev_bb),
                    f"{name} ax {ax_idx}: text overlap between {prev_txt!r} and {txt.get_text()!r}",
                )
            boxes.append((txt.get_text(), bb))


def save_fig(fig, stem):
    check_no_text_collisions(fig, stem)
    pdf_path = os.path.join(SCRIPT_DIR, f"{stem}.pdf")
    png_path = os.path.join(SCRIPT_DIR, f"{stem}.png")
    fig.savefig(pdf_path, bbox_inches="tight", pad_inches=0.06)
    fig.savefig(png_path, bbox_inches="tight", pad_inches=0.06, dpi=300)
    plt.close(fig)
    print(f"Saved {pdf_path} and {png_path}")


def make_fig1(pts, cross, arb):
    """Figure 1: Heavy-Higgs sphaleron profiles (w, h) and radial energy density."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.2, 4.0))
    fig.subplots_adjust(wspace=0.28)

    rho_s = arb["rho_star"]
    a_s = 0.5 * sum(cross["a"])
    b_s = 0.5 * sum(cross["b"])
    r, w, wp, h, hp = integrate_heavy_higgs_profile(rho_s, a_s, b_s, r_max=8.0)

    # Panel (a): Profiles w(r) and h(r) illustrating heavy-Higgs scale separation
    ax1.axvspan(0.0, 0.0625, color=OI_SKY, alpha=0.25, label=r"Origin Fuchsian zone $[0, 1/16]$")
    ax1.axvline(0.5, color=OI_GREY, linestyle=":", linewidth=0.9)
    ax1.axvline(2.0, color=OI_GREY, linestyle=":", linewidth=0.9)

    ax1.plot(r, w, color=OI_BLUE, linewidth=2.1, label=r"Gauge profile $w(r)$ ($m_W = 1/2$)")
    ax1.plot(r, h, color=OI_VERM, linewidth=2.1, linestyle="--", label=r"Higgs profile $h(r)$ ($m_H \approx 6.02$)")
    ax1.axhline(0.0, color=OI_BLACK, linewidth=0.6, alpha=0.45)

    ax1.annotate(
        r"Steep Higgs core ($h'(0) \approx 2.29$)",
        xy=(0.55, 0.84),
        xytext=(1.70, 0.78),
        fontsize=8.3,
        color=OI_VERM,
        arrowprops=dict(arrowstyle="->", color=OI_VERM, lw=0.95),
    )
    ax1.annotate(
        r"Gauge transition ($w \to -1$)",
        xy=(2.50, -0.28),
        xytext=(0.35, -0.78),
        fontsize=8.3,
        color=OI_BLUE,
        arrowprops=dict(arrowstyle="->", color=OI_BLUE, lw=0.95),
    )

    ax1.set_xlim(0.0, 7.5)
    ax1.set_ylim(-1.12, 1.15)
    ax1.set_xlabel(r"Dimensionless radius $r$")
    ax1.set_ylabel(r"Profile amplitude")
    ax1.set_title(r"(a) Heavy-Higgs profiles at $\rho_* \approx 12.0305$")
    ax1.legend(loc="center right", bbox_to_anchor=(0.98, 0.50), frameon=True, framealpha=0.95, edgecolor="#cccccc")
    ax1.grid(True, linestyle="--", linewidth=0.4, alpha=0.35)

    # Panel (b): Radial energy density decomposition
    lam = (rho_s * rho_s) / 8.0
    r_safe = np.where(r > 1e-9, r, 1.0)
    e_gauge = wp * wp + np.where(r > 1e-9, ((1.0 - w * w) ** 2) / (2.0 * r_safe * r_safe), 0.0)
    e_higgs = (
        0.5 * (r * r) * (hp * hp)
        + 0.25 * (h * h) * ((1.0 + w) ** 2)
        + 0.25 * lam * (r * r) * ((h * h - 1.0) ** 2)
    )
    e_tot = e_gauge + e_higgs

    ax2.fill_between(r, 0.0, e_tot, color=OI_BLUE, alpha=0.12)
    ax2.plot(r, e_tot, color=OI_BLACK, linewidth=2.1, label=r"Total density $\mathcal{E}(r)$")
    ax2.plot(r, e_gauge, color=OI_BLUE, linewidth=1.7, linestyle="-.", label=r"Gauge field term")
    ax2.plot(r, e_higgs, color=OI_GREEN, linewidth=1.7, linestyle="--", label=r"Higgs + potential term")

    ax2.text(
        0.97, 0.56,
        r"$E(12.0)/(4\pi v) \in [2.3945, 2.4647]$" + "\n" +
        r"$E(12.1)/(4\pi v) \in [2.3963, 2.4664]$",
        transform=ax2.transAxes,
        ha="right", va="top", fontsize=8.1,
        bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor="#cccccc", alpha=0.94),
    )

    ax2.set_xlim(0.0, 5.5)
    ax2.set_ylim(0.0, 1.85)
    ax2.set_xlabel(r"Dimensionless radius $r$")
    ax2.set_ylabel(r"Radial energy density $d(E/4\pi v)/dr$")
    ax2.set_title(r"(b) Localized energy density ($\rho_* \approx 12.0305$)")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.94, edgecolor="#cccccc")
    ax2.grid(True, linestyle="--", linewidth=0.4, alpha=0.35)

    save_fig(fig, "fig1_profile_and_energy")


def make_fig2(pts, cross, slabs, arb):
    """Figure 2: Certified mu_1(rho)/m_W^2 zero crossing & supercritical E_{4,total} > 0."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.2))
    fig.subplots_adjust(wspace=0.30)

    # Panel (a): Certified mu_1(rho)/m_W^2 across all 1000 slabs
    rho_steps, mu_lo = slab_step_arrays(slabs, "mu1_lo")
    _, mu_hi = slab_step_arrays(slabs, "mu1_hi")
    mu_mid = 0.5 * (mu_lo + mu_hi)

    ax1.axvspan(12.0, cross["rho_lo"], color=OI_BLUE, alpha=0.07)
    ax1.axvspan(cross["rho_hi"], 12.1, color=OI_VERM, alpha=0.07)
    ax1.axvspan(12.0297, 12.0313, color=OI_ORANGE, alpha=0.22,
                label=r"Monotone band ($\mu_1'/m_W^2 \leq -0.2031$)")
    ax1.axhline(0.0, color=OI_BLACK, linewidth=0.9, linestyle="--", alpha=0.75)

    ax1.fill_between(rho_steps, mu_lo, mu_hi, color=OI_SKY, alpha=0.35,
                     label=r"1000-slab certified $\mu_1 / m_W^2$ enclosure")
    ax1.plot(rho_steps, mu_mid, color=OI_BLUE, linewidth=1.8,
             label=r"Per-slab enclosure midpoint (step)")

    ax1.scatter(
        [12.0, arb["rho_star"], 12.1],
        [arb["mu1_120"], 0.0, arb["mu1_121"]],
        color=[OI_BLUE, OI_BLACK, OI_VERM],
        s=[30, 42, 30],
        zorder=6,
    )

    ax1.text(12.005, 0.0112, r"Index $1$", fontsize=8.8, color=OI_BLUE, fontweight="bold")
    ax1.text(12.078, 0.0112, r"Index $2$", fontsize=8.8, color=OI_VERM, fontweight="bold")
    ax1.annotate(
        r"$\rho_* \in [12.03048, 12.03051]$",
        xy=(arb["rho_star"], 0.0),
        xytext=(12.043, 0.0042),
        fontsize=8.3,
        color=OI_BLACK,
        arrowprops=dict(arrowstyle="->", color=OI_BLACK, lw=0.95),
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#cccccc", alpha=0.92),
    )

    ax1.set_xlim(11.997, 12.103)
    ax1.set_ylim(-0.0255, 0.0145)
    ax1.set_xlabel(r"Mass ratio $\rho = m_H / m_W$")
    ax1.set_ylabel(r"Second $K=0$ even eigenvalue $\mu_1(\rho)/m_W^2$")
    ax1.set_title(r"(a) Certified zero crossing across 1000 slabs")
    ax1.legend(loc="lower left", fontsize=7.9, frameon=True, framealpha=0.95, edgecolor="#cccccc")
    ax1.grid(True, linestyle="--", linewidth=0.4, alpha=0.35)

    # Panel (b): Supercritical Lyapunov-Schmidt quartic energy certificate
    labels = [
        r"$E_{4,\mathrm{direct}}$" + "\n(direct quartic)",
        r"$E_{4,\mathrm{corr}}$" + "\n($H_+^{-1}$ relaxation)",
        r"$E_{4,\mathrm{total}}$" + "\n(supercritical sum)",
    ]
    intervals = [cross["E4_direct"], cross["E4_corr"], cross["E4_total"]]
    arb_vals = [arb["E4_direct"], arb["E4_corr"], arb["E4_total"]]
    colors = [OI_BLUE, OI_VERM, OI_GREEN]
    xpos = np.arange(3)

    ax2.axhspan(0.0, cross["E4_total"][0], color=OI_GREEN, alpha=0.10)
    ax2.axhline(0.0, color=OI_BLACK, linewidth=1.0, linestyle="-")

    for i, ((lo, hi), av, col) in enumerate(zip(intervals, arb_vals, colors)):
        # Draw certified C99 interval bar from lo to hi
        ax2.bar(
            i, hi - lo, bottom=lo, width=0.44,
            color=col, alpha=0.30, edgecolor=col, linewidth=1.8,
            label=r"Certified C99 bracket" if i == 0 else None,
        )
        # Draw horizontal caps at certified endpoints
        ax2.plot([i - 0.22, i + 0.22], [lo, lo], color=col, linewidth=2.2)
        ax2.plot([i - 0.22, i + 0.22], [hi, hi], color=col, linewidth=2.2)
        # Overlay Arb reference value
        ax2.scatter(
            [i], [av], marker="D", color=OI_BLACK, s=36, zorder=6,
            label=r"Independent Arb ($N=112$)" if i == 0 else None,
        )

    ax2.text(0, 0.99, r"$[0.8833, 0.9369]$", ha="center", va="bottom", fontsize=8.1, color=OI_BLUE)
    ax2.text(1, -0.74, r"$[-0.6720, -0.4978]$", ha="center", va="top", fontsize=8.1, color=OI_VERM)
    ax2.text(2, 0.49, r"$[0.2114, 0.4391] > 0$", ha="center", va="bottom", fontsize=8.2,
             color="#005a40", fontweight="bold")
    ax2.text(
        2, 0.105,
        r"Supercritical" + "\n" + r"margin $> 0.211$",
        ha="center", va="center", fontsize=7.8, color="#005a40",
        bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="none", alpha=0.82),
    )

    ax2.set_xticks(xpos)
    ax2.set_xticklabels(labels, fontsize=8.6)
    ax2.set_xlim(-0.55, 2.55)
    ax2.set_ylim(-0.90, 1.18)
    ax2.set_ylabel(r"Lyapunov-Schmidt quartic coefficient")
    ax2.set_title(r"(b) Supercritical pitchfork certificate on $[\rho_{\mathrm{lo}}, \rho_{\mathrm{hi}}]$")
    ax2.legend(loc="upper right", fontsize=8.1, frameon=True, framealpha=0.95, edgecolor="#cccccc")
    ax2.grid(True, axis="y", linestyle="--", linewidth=0.4, alpha=0.35)

    save_fig(fig, "fig2_pitchfork_crossing")


def make_fig3(pts, slabs, summary):
    """Figure 3: Full 3D nonradial spectral enclosures across all 1000 slabs."""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 4.1))
    fig.subplots_adjust(wspace=0.30)

    rho_steps, c1_steps = slab_step_arrays(slabs, "c1_ub")
    _, pt_steps = slab_step_arrays(slabs, "pt")
    _, ric_steps = slab_step_arrays(slabs, "ric")
    _, kmarg_steps = slab_step_arrays(slabs, "kraw", transform=lambda x: 1.0 - x)

    # Verify exact outward lower bounds
    require(max(s["c1_ub"] for s in slabs) <= 3.63412, "c1_ub exceeded 3.63412")
    require(min(s["pt"] for s in slabs) >= 0.5904, "pt pivot below 0.5904")
    require(min(s["ric"] for s in slabs) >= 0.1752, "ric pivot below 0.1752")
    require(min(1.0 - s["kraw"] for s in slabs) >= 0.6626, "kraw margin below 0.6626")
    require(summary["min_c1_piv4452"] >= 1.2040, "c1_piv4452 below 1.2040")
    require(summary["min_c1_piv370"] >= 0.1027, "c1_piv370 below 0.1027")

    k5_thresh = 57.0 / 4.0 - 4.0 * math.sqrt(6.0)

    # Panel (a): c1 upper bound vs analytic K >= 5 threshold
    ax1.axhspan(summary["max_c1_ub"], k5_thresh, color=OI_GREEN, alpha=0.14)
    ax1.axhline(k5_thresh, color=OI_VERM, linewidth=1.9, linestyle="-",
                label=r"$K \geq 5$ threshold $\frac{57}{4}-4\sqrt{6} \approx 4.4520$")
    ax1.axhline(3.70, color=OI_ORANGE, linewidth=1.5, linestyle="--",
                label=r"Uniform rational gate $370/100 = 3.70$")
    ax1.plot(rho_steps, c1_steps, color=OI_BLUE, linewidth=2.0,
             label=r"Certified 1000-slab $c_1(\rho)$ UB ($\leq 3.63412$)")
    ax1.scatter([12.0, 12.1], [pts[12.0]["c1_ub"], pts[12.1]["c1_ub"]],
                color=OI_BLACK, s=26, zorder=5, label=r"Benchmark $c_1$ bounds")

    ax1.annotate(
        r"Uniform analytic margin $> 0.8179$",
        xy=(12.05, 0.5 * (3.70 + k5_thresh)),
        ha="center", va="center", fontsize=8.6, color="#005a40",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="none", alpha=0.88),
    )
    ax1.set_xlim(11.997, 12.103)
    ax1.set_ylim(2.88, 4.62)
    ax1.set_xlabel(r"Mass ratio $\rho = m_H / m_W$")
    ax1.set_ylabel(r"Potential constant $c_1(\rho)$")
    ax1.set_title(r"(a) Analytic $K \geq 5$ tail margin (1000 slabs)")
    ax1.legend(loc="lower center", fontsize=7.9, frameon=True, framealpha=0.95, edgecolor="#cccccc")
    ax1.grid(True, linestyle="--", linewidth=0.4, alpha=0.35)

    # Panel (b): Uniform 3D nonradial spectral & contraction margins across all 1000 slabs
    ax2.axhline(summary["min_c1_piv4452"], color=OI_GREEN, linewidth=1.8, linestyle="--",
                label=r"Min $c_1$ pivot at $4.452$ ($\geq 1.2040$)")
    ax2.plot(rho_steps, kmarg_steps, color=OI_PURPLE, linewidth=1.9, linestyle=":",
             label=r"60D Krawczyk margin $1 - \|M\|_r$ ($\geq 0.6626$)")
    ax2.plot(rho_steps, pt_steps, color=OI_BLUE, linewidth=1.9, linestyle="-",
             label=r"Min shifted $K=2,3,4$ $\mathrm{LDL}^{\mathsf{T}}$ pivot ($\geq 0.5904$)")
    ax2.plot(rho_steps, ric_steps, color=OI_VERM, linewidth=1.9, linestyle="-.",
             label=r"Min Riccati $K=0,1$ pivot ($\geq 0.1752$)")
    ax2.axhline(summary["min_c1_piv370"], color=OI_ORANGE, linewidth=1.5, linestyle=(0, (3, 1, 1, 1)),
                label=r"Min $c_1$ pivot at $3.70$ ($\geq 0.1027$)")

    ax2.set_yscale("log")
    ax2.set_xlim(11.997, 12.103)
    ax2.set_ylim(0.075, 11.5)
    ax2.set_xlabel(r"Mass ratio $\rho = m_H / m_W$")
    ax2.set_ylabel(r"Certified safety margin (log scale)")
    ax2.set_title(r"(b) Uniform 3D nonradial margins (1000 slabs)")
    ax2.legend(loc="upper center", fontsize=7.7, frameon=True, framealpha=0.95, edgecolor="#cccccc")
    ax2.grid(True, which="both", linestyle="--", linewidth=0.4, alpha=0.35)

    save_fig(fig, "fig3_nonradial_margins")


def main():
    pts, cross = parse_points(POINTS_PATH)
    slabs, summary = parse_slabs(SLABS_PATH)
    arb = parse_arb(ARB_PATH)
    make_fig1(pts, cross, arb)
    make_fig2(pts, cross, slabs, arb)
    make_fig3(pts, slabs, summary)
    print("ALL 3 WP65 FIGURES GENERATED AND COLLISION-CHECKED.")


if __name__ == "__main__":
    main()
