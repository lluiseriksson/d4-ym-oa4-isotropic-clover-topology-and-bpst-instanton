#!/usr/bin/env python3
"""
Cycle #15 (ARR-2026-3W6P35E7QP93TV2F) Publication-Quality Figure Generator.
Produces vector PDFs (paper/figures/) and 150-DPI PNG previews (artifacts/fig_previews/):
  - Fig 1: 24-Direction 4D Clover Accuracy (O(a^4)) & Rotational Anisotropy Suppression (O(a^6), 9.39e7x)
  - Fig 2: Non-Abelian SU(2) BPST Instanton Scaling (Center & Off-Center Field Strength & Topological Charge Density)
"""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "paper" / "figures"
PREV_DIR = ROOT / "artifacts" / "fig_previews"
FIG_DIR.mkdir(parents=True, exist_ok=True)
PREV_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 10.5,
    "axes.labelsize": 10,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "figure.dpi": 150,
})


def save_fig(fig, stem):
    pdf_path = FIG_DIR / f"{stem}.pdf"
    png_path = PREV_DIR / f"{stem}.png"
    fig.savefig(pdf_path, bbox_inches="tight")
    fig.savefig(png_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {pdf_path.name} + preview PNG", flush=True)


def make_fig1(aux):
    pw = aux["plane_wave_24dir"]
    rows = pw["rows"]
    ks = np.array([r["k"] for r in rows])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4))

    # Panel A: Max relative field-strength error across 24 4D directions
    ax1.loglog(ks, [r["max_err_Z4"] for r in rows], "s-", color="#CC0000", lw=2.0, ms=5.5,
               label=r"$\mathbb{Z}^4$ 4-leaf clover ($O(a^2)$, anisotropic)")
    ax1.loglog(ks, [r["max_err_K3"] for r in rows], "^--", color="#E69138", lw=1.8, ms=5.5,
               label=r"$D_4$ $K_3$ clover ($O(a^2)$, isotropic)")
    ax1.loglog(ks, [r["max_err_Fstar"] for r in rows], "o-", color="#0B5394", lw=2.2, ms=5.5,
               label=rf"$D_4$ 3-clover $F^*$ (slope ${pw['slope_Fstar_total_err']:.2f}$, $-\frac{{1}}{{60}}\|k\|^4$)")
    ax1.loglog(ks, [r["max_err_Fstar_vs_iso_Oa4"] for r in rows], "d:", color="#38761D", lw=2.0, ms=5.5,
               label=rf"$F^* - (1-\frac{{\|k\|^4}}{{60}})F$ (slope ${pw['slope_Fstar_vs_iso_Oa4']:.2f}$, $O(a^6)$)")
    ax1.set_xlabel(r"Plane-wave momentum magnitude $\|k\|$")
    ax1.set_ylabel(r"Max relative error across 24 $4\mathrm{D}$ directions")
    ax1.set_title(r"(a) $O(a^4)$ Accuracy & Exact $-\frac{1}{60}\|k\|^4$ Isotropic Residual")
    ax1.set_xlim(0.032, 0.39)
    ax1.set_ylim(2e-12, 8e-2)
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92)

    # Panel B: Rotational anisotropy spread across 24 4D directions
    ax2.loglog(ks, [r["aniso_spread_Z4"] for r in rows], "s-", color="#CC0000", lw=2.0, ms=5.5,
               label=r"$\mathbb{Z}^4$ 4-leaf ($O(a^2)$ anisotropy)")
    ax2.loglog(ks, [r["aniso_spread_imp2"] for r in rows], "v--", color="#674EA7", lw=1.8, ms=5.5,
               label=r"$D_4$ 2-clover $F_{\mathrm{imp2}}$ ($O(a^4)$ anisotropy)")
    ax2.loglog(ks, [r["aniso_spread_K3"] for r in rows], "^--", color="#E69138", lw=1.8, ms=5.5,
               label=r"$D_4$ $K_3$ clover ($O(a^4)$ anisotropy)")
    ax2.loglog(ks, [r["aniso_spread_Fstar"] for r in rows], "o-", color="#0B5394", lw=2.3, ms=6.0,
               label=rf"$D_4$ 3-clover $F^*$ (slope ${pw['slope_Fstar_anisotropy']:.2f}$, $O(a^6)$)")
    ax2.annotate(
        r"$9.39 \times 10^7\times$ smaller" + "\n" + r"anisotropy than $\mathbb{Z}^4$" + "\n" + r"($11{,}016\times$ vs. $F_{\mathrm{imp2}}$)",
        xy=(0.04, rows[-1]["aniso_spread_Fstar"]),
        xytext=(0.0345, 2.2e-10),
        fontsize=7.1, color="#0B5394",
        bbox=dict(boxstyle="round,pad=0.22", fc="#EEF4FB", ec="#0B5394", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#0B5394", lw=1.0),
    )
    ax2.set_xlabel(r"Plane-wave momentum magnitude $\|k\|$")
    ax2.set_ylabel(r"24-direction norm spread $\max-\min$ of $\|F\|/\|F_{\mathrm{cont}}\|$")
    ax2.set_title(r"(b) Rotational Anisotropy Suppression ($O(a^6)$ Isotropy of $F^*$)")
    ax2.set_xlim(0.032, 0.39)
    ax2.set_ylim(5e-13, 5e-2)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.92)

    fig.tight_layout()
    save_fig(fig, "fig1_d4_oa4_clover_accuracy_and_oa6_isotropy")


def make_fig2(aux):
    bpst = aux["bpst_instanton"]
    c_rows = bpst["center_0000"]["rows"]
    o_rows = bpst["offcenter_2110"]["rows"]
    rhos = np.array([r["rho"] for r in c_rows])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.4))

    # Panel A: Non-Abelian SU(2) BPST instanton center x=(0,0,0,0) topological charge density error
    ax1.loglog(rhos, [r["q_err_Z4"] for r in c_rows], "s-", color="#CC0000", lw=2.0, ms=5.5,
               label=r"$\mathbb{Z}^4$ 4-leaf clover ($O(a^2/\rho^2)$)")
    ax1.loglog(rhos, [r["q_err_K3"] for r in c_rows], "^--", color="#E69138", lw=1.8, ms=5.5,
               label=r"$D_4$ $K_3$ clover ($O(a^2/\rho^2)$)")
    ax1.loglog(rhos, [r["q_err_Fstar"] for r in c_rows], "o-", color="#0B5394", lw=2.1, ms=5.5,
               label=r"$D_4$ 3-clover $F^*$ ($O(a^4/\rho^4)$)")
    ax1.loglog(rhos, [r["q_err_imp2"] for r in c_rows], "d-", color="#38761D", lw=2.1, ms=5.5,
               label=r"$D_4$ 2-clover $F_{\mathrm{imp2}}$ ($O(a^4/\rho^4)$)")
    ax1.annotate(
        r"$180\times$ ($F_{\mathrm{imp2}}$) / $72\times$ ($F^*$)" + "\n" + r"smaller error at $\rho=16$",
        xy=(16.0, c_rows[-1]["q_err_imp2"]),
        xytext=(8.6, 2.6e-5),
        fontsize=7.9, color="#38761D",
        bbox=dict(boxstyle="round,pad=0.25", fc="#EEF7EA", ec="#38761D", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#38761D", lw=1.0),
    )
    ax1.set_xlabel(r"BPST instanton radius $\rho / a$")
    ax1.set_ylabel(r"Relative topological charge density error $|q-q_{\mathrm{cont}}|/|q_{\mathrm{cont}}|$")
    ax1.set_title(r"(a) Non-Abelian $\mathrm{SU}(2)$ BPST Center $x=(0,0,0,0)$")
    ax1.set_xlim(2.6, 18.5)
    ax1.set_ylim(1.4e-5, 0.6)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92)

    # Panel B: Off-center x=(2,1,1,0) topological charge density error (active [D F, F] & curvature gradient)
    ax2.loglog(rhos, [r["q_err_Z4"] for r in o_rows], "s-", color="#CC0000", lw=2.0, ms=5.5,
               label=r"$\mathbb{Z}^4$ 4-leaf clover ($O(a^2/\rho^2)$)")
    ax2.loglog(rhos, [r["q_err_K3"] for r in o_rows], "^--", color="#E69138", lw=1.8, ms=5.5,
               label=r"$D_4$ $K_3$ clover ($O(a^2/\rho^2)$)")
    ax2.loglog(rhos, [r["q_err_Fstar"] for r in o_rows], "o-", color="#0B5394", lw=2.1, ms=5.5,
               label=r"$D_4$ 3-clover $F^*$ ($O(a^4/\rho^4)$)")
    ax2.loglog(rhos, [r["q_err_imp2"] for r in o_rows], "d-", color="#38761D", lw=2.1, ms=5.5,
               label=r"$D_4$ 2-clover $F_{\mathrm{imp2}}$ ($O(a^4/\rho^4)$)")
    ax2.annotate(
        r"$208\times$ ($F_{\mathrm{imp2}}$) / $78\times$ ($F^*$)" + "\n" + r"smaller error at $\rho=16$",
        xy=(16.0, o_rows[-1]["q_err_imp2"]),
        xytext=(8.6, 2.2e-5),
        fontsize=7.9, color="#38761D",
        bbox=dict(boxstyle="round,pad=0.25", fc="#EEF7EA", ec="#38761D", lw=0.8),
        arrowprops=dict(arrowstyle="->", color="#38761D", lw=1.0),
    )
    ax2.set_xlabel(r"BPST instanton radius $\rho / a$")
    ax2.set_ylabel(r"Relative topological charge density error $|q-q_{\mathrm{cont}}|/|q_{\mathrm{cont}}|$")
    ax2.set_title(r"(b) Non-Abelian $\mathrm{SU}(2)$ BPST Off-Center $x=(2,1,1,0)$")
    ax2.set_xlim(2.6, 18.5)
    ax2.set_ylim(1.2e-5, 0.4)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92)

    fig.tight_layout()
    save_fig(fig, "fig2_bpst_instanton_nonabelian_clover_scaling")


def main():
    aux = json.loads((ROOT / "artifacts" / "auxiliary_numerical_summary.json").read_text(encoding="utf-8"))
    make_fig1(aux)
    make_fig2(aux)


if __name__ == "__main__":
    main()
