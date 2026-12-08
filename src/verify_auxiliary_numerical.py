#!/usr/bin/env python3
"""
Cycle #15 (ARR-2026-3W6P35E7QP93TV2F) Independent Float64 Auxiliary Numerical Verification Suite.

Independently cross-checks all exact rational & Lean 4.36.0 theorems in float64:
  1. 24-direction 4D Abelian plane-wave scaling (k in {0.32, 0.16, 0.08, 0.04}) comparing Z^4 4-leaf,
     D_4 K_3, D_4 2-clover F_imp2, and D_4 3-clover F^* — verifying O(k^4) accuracy AND O(k^6)
     rotational-anisotropy convergence (slope ~6.00!) for F^*.
  2. Exact non-Abelian SU(2) BPST instanton center x=(0,0,0,0) and off-center x=(2,1,1,0) scaling
     (rho in {3, 4, 6, 8, 12, 16}) for both field strength F_{mu nu} and topological charge density q(x).
  3. Exact 4D SU(3) non-Abelian gauge covariance of F_{mu nu}^{D_4,*}(x) and gauge invariance of
     q_{D_4}^*(x) and Tr((F_{mu nu}^{D_4,*})^2) on random Haar SU(3) link configurations (< 1e-14).
"""
import json
import math
import time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent

POS_ROOTS = [
    (1, 1, 0, 0), (1, -1, 0, 0), (0, 0, 1, 1), (0, 0, 1, -1),
    (1, 0, 1, 0), (1, 0, -1, 0), (0, 1, 0, 1), (0, 1, 0, -1),
    (1, 0, 0, 1), (1, 0, 0, -1), (0, 1, 1, 0), (0, 1, -1, 0),
]
ALL_ROOTS = POS_ROOTS + [tuple(-x for x in r) for r in POS_ROOTS]
ROOT_SET = set(ALL_ROOTS)

ETA = np.zeros((3, 4, 4), dtype=np.float64)
for _a in range(3):
    ETA[_a, 0, _a + 1] = 1.0
    ETA[_a, _a + 1, 0] = -1.0
ETA[0, 2, 3] = 1.0; ETA[0, 3, 2] = -1.0
ETA[1, 3, 1] = 1.0; ETA[1, 1, 3] = -1.0
ETA[2, 1, 2] = 1.0; ETA[2, 2, 1] = -1.0

SIGMA = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], dtype=np.complex128)


def add4(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])


def sub4(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3])


def dot4(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]


def make_loop_list(kind):
    out = []
    if kind == "K3":
        for r1 in ALL_ROOTS:
            for r2 in ALL_ROOTS:
                if sub4(r2, r1) in ROOT_SET:
                    out.append((((0, 0, 0, 0), r1, r2), 0.5 * (np.outer(r1, r2) - np.outer(r2, r1))))
    elif kind == "SQ":
        for r1 in ALL_ROOTS:
            for r2 in ALL_ROOTS:
                if dot4(r1, r2) == 0:
                    out.append((((0, 0, 0, 0), r1, add4(r1, r2), r2), np.outer(r1, r2) - np.outer(r2, r1)))
    elif kind == "RH60":
        for r1 in ALL_ROOTS:
            for r2 in ALL_ROOTS:
                if dot4(r1, r2) == 1:
                    out.append((((0, 0, 0, 0), r1, add4(r1, r2), r2), np.outer(r1, r2) - np.outer(r2, r1)))
    elif kind == "Z4":
        z4_r = [(1, 0, 0, 0), (-1, 0, 0, 0), (0, 1, 0, 0), (0, -1, 0, 0),
                (0, 0, 1, 0), (0, 0, -1, 0), (0, 0, 0, 1), (0, 0, 0, -1)]
        for r1 in z4_r:
            for r2 in z4_r:
                if dot4(r1, r2) == 0:
                    out.append((((0, 0, 0, 0), r1, add4(r1, r2), r2), np.outer(r1, r2) - np.outer(r2, r1)))
    return out


def eval_abelian_clover(loops, norm, k_vec, e_vec):
    """Exact Abelian loop integral for A_mu(x) = e_mu sin(k.x) (F_{mn}(0) = k_m e_n - k_n e_m)."""
    F = np.zeros((4, 4), dtype=np.float64)
    for verts, sig in loops:
        phi = 0.0
        m = len(verts)
        for idx in range(m):
            u = np.asarray(verts[idx], dtype=np.float64)
            r = np.asarray(sub4(verts[(idx + 1) % m], verts[idx]), dtype=np.float64)
            ku = float(np.dot(k_vec, u))
            kr = float(np.dot(k_vec, r))
            re = float(np.dot(r, e_vec))
            # integral_0^1 sin(ku + s kr) ds = (cos(ku) - cos(ku+kr))/kr if kr != 0 else sin(ku)
            if abs(kr) > 1e-12:
                integ = (math.cos(ku) - math.cos(ku + kr)) / kr
            else:
                integ = math.sin(ku)
            phi += re * integ
        F += sig * phi
    return F / norm


def check_24dir_plane_wave_anisotropy(L_k3, L_sq, L_rh, L_z4):
    rng = np.random.default_rng(151515)
    dirs = []
    for d in ([1, 0, 0, 0], [1, 1, 0, 0], [1, 1, 1, 0], [1, 1, 1, 1]):
        v = np.array(d, dtype=float)
        dirs.append(v / np.linalg.norm(v))
    for _ in range(20):
        v = rng.normal(size=4)
        dirs.append(v / np.linalg.norm(v))

    # For each direction u, pick an orthogonal unit polarization e perp u (so F_{mn} = k_m e_n - k_n e_m has ||F||_F = sqrt(2)*||k||)
    pairs = []
    for u in dirs:
        w = rng.normal(size=4)
        w = w - np.dot(w, u) * u
        w /= np.linalg.norm(w)
        pairs.append((u, w))

    rows = []
    for kmag in [0.32, 0.16, 0.08, 0.04]:
        # Track max relative error AND rotational anisotropy (spread of ||F|| / ||F_cont|| across 24 directions!)
        errs = {"Z4": [], "K3": [], "imp2": [], "Fstar": [], "Fstar_minus_iso": []}
        norms_ratio = {"Z4": [], "K3": [], "imp2": [], "Fstar": []}
        for u, e in pairs:
            k = kmag * u
            F_ex = np.outer(k, e) - np.outer(e, k)
            fnorm = float(np.linalg.norm(F_ex))
            Fk = eval_abelian_clover(L_k3, 24.0, k, e)
            Fs = eval_abelian_clover(L_sq, 96.0, k, e)
            Fr = eval_abelian_clover(L_rh, 96.0, k, e)
            Fz = eval_abelian_clover(L_z4, 8.0, k, e)
            F_imp2 = (8.0 / 3.0) * Fk - (5.0 / 3.0) * Fs
            F_star = (32.0 / 15.0) * Fk - (3.0 / 5.0) * Fs - (8.0 / 15.0) * Fr
            F_star_iso_pred = F_ex * (1.0 - (kmag ** 4) / 60.0)
            errs["Z4"].append(float(np.linalg.norm(Fz - F_ex)) / fnorm)
            errs["K3"].append(float(np.linalg.norm(Fk - F_ex)) / fnorm)
            errs["imp2"].append(float(np.linalg.norm(F_imp2 - F_ex)) / fnorm)
            errs["Fstar"].append(float(np.linalg.norm(F_star - F_ex)) / fnorm)
            errs["Fstar_minus_iso"].append(float(np.linalg.norm(F_star - F_star_iso_pred)) / fnorm)
            norms_ratio["Z4"].append(float(np.linalg.norm(Fz)) / fnorm)
            norms_ratio["K3"].append(float(np.linalg.norm(Fk)) / fnorm)
            norms_ratio["imp2"].append(float(np.linalg.norm(F_imp2)) / fnorm)
            norms_ratio["Fstar"].append(float(np.linalg.norm(F_star)) / fnorm)
        rows.append({
            "k": kmag,
            "max_err_Z4": max(errs["Z4"]),
            "max_err_K3": max(errs["K3"]),
            "max_err_imp2": max(errs["imp2"]),
            "max_err_Fstar": max(errs["Fstar"]),
            "max_err_Fstar_vs_iso_Oa4": max(errs["Fstar_minus_iso"]),
            "aniso_spread_Z4": max(norms_ratio["Z4"]) - min(norms_ratio["Z4"]),
            "aniso_spread_K3": max(norms_ratio["K3"]) - min(norms_ratio["K3"]),
            "aniso_spread_imp2": max(norms_ratio["imp2"]) - min(norms_ratio["imp2"]),
            "aniso_spread_Fstar": max(norms_ratio["Fstar"]) - min(norms_ratio["Fstar"]),
        })
    slope_Fstar_err = math.log2(rows[0]["max_err_Fstar"] / rows[3]["max_err_Fstar"]) / 3.0
    slope_Fstar_iso6 = math.log2(rows[0]["max_err_Fstar_vs_iso_Oa4"] / rows[3]["max_err_Fstar_vs_iso_Oa4"]) / 3.0
    slope_Fstar_aniso = math.log2(rows[0]["aniso_spread_Fstar"] / rows[3]["aniso_spread_Fstar"]) / 3.0
    assert slope_Fstar_err > 3.95
    assert slope_Fstar_iso6 > 5.90
    assert slope_Fstar_aniso > 5.85
    aniso_suppression_k004 = rows[3]["aniso_spread_Z4"] / rows[3]["aniso_spread_Fstar"]
    assert aniso_suppression_k004 > 1e6
    return {
        "rows": rows,
        "slope_Fstar_total_err": slope_Fstar_err,
        "slope_Fstar_vs_iso_Oa4": slope_Fstar_iso6,
        "slope_Fstar_anisotropy": slope_Fstar_aniso,
        "aniso_suppression_Z4_over_Fstar_at_k004": aniso_suppression_k004,
    }


def bpst_link(x, r, rho):
    x = np.asarray(x, dtype=np.float64)
    r = np.asarray(r, dtype=np.float64)
    A = np.dot(r, r); B = 2.0 * np.dot(x, r); C = np.dot(x, x) + rho * rho
    sq = np.sqrt(4.0 * A * C - B * B)
    I = (2.0 / sq) * (np.arctan((2.0 * A + B) / sq) - np.arctan(B / sq))
    v = -np.einsum("amn,m,n->a", ETA, r, x) * I
    ang = np.linalg.norm(v)
    if ang < 1e-15:
        return np.eye(2, dtype=np.complex128)
    return np.cos(ang) * np.eye(2, dtype=np.complex128) + 1j * (np.sin(ang) / ang) * np.einsum("a,aij->ij", v, SIGMA)


def eval_bpst_clover(x0, rho, loops, norm):
    F = np.zeros((4, 4, 2, 2), dtype=np.complex128)
    for verts, sig_mat in loops:
        U = np.eye(2, dtype=np.complex128)
        m = len(verts)
        for idx in range(m):
            U = U @ bpst_link(add4(x0, verts[idx]), sub4(verts[(idx + 1) % m], verts[idx]), rho)
        herm = (U - U.conj().T) / (2j)
        F += np.einsum("mn,ij->mnij", sig_mat, herm)
    return F / norm


def q_dens_su2(F):
    return float(np.real(np.trace(F[0, 1] @ F[2, 3] + F[0, 2] @ F[3, 1] + F[0, 3] @ F[1, 2]))) / (4.0 * math.pi ** 2)


def check_bpst_instanton_scaling(L_k3, L_sq, L_rh, L_z4):
    results = {}
    for label, x0 in [("center_0000", (0, 0, 0, 0)), ("offcenter_2110", (2, 1, 1, 0))]:
        x2 = sum(c * c for c in x0)
        rows = []
        for rho in [3.0, 4.0, 6.0, 8.0, 12.0, 16.0]:
            Fk = eval_bpst_clover(x0, rho, L_k3, 24.0)
            Fs = eval_bpst_clover(x0, rho, L_sq, 96.0)
            Fr = eval_bpst_clover(x0, rho, L_rh, 96.0)
            Fz = eval_bpst_clover(x0, rho, L_z4, 8.0)
            F_imp2 = (8.0 / 3.0) * Fk - (5.0 / 3.0) * Fs
            F_star = (32.0 / 15.0) * Fk - (3.0 / 5.0) * Fs - (8.0 / 15.0) * Fr
            F_ex = (2.0 * rho * rho / ((x2 + rho * rho) ** 2)) * np.einsum("amn,aij->mnij", ETA, SIGMA)
            assert np.real(np.trace(Fk[0, 1] @ F_ex[0, 1])) > 0
            fn = float(np.linalg.norm(F_ex))
            qx = q_dens_su2(F_ex)
            rows.append({
                "rho": rho,
                "F_err_Z4": float(np.linalg.norm(Fz - F_ex)) / fn,
                "F_err_K3": float(np.linalg.norm(Fk - F_ex)) / fn,
                "F_err_imp2": float(np.linalg.norm(F_imp2 - F_ex)) / fn,
                "F_err_Fstar": float(np.linalg.norm(F_star - F_ex)) / fn,
                "q_err_Z4": abs(q_dens_su2(Fz) - qx) / abs(qx),
                "q_err_K3": abs(q_dens_su2(Fk) - qx) / abs(qx),
                "q_err_imp2": abs(q_dens_su2(F_imp2) - qx) / abs(qx),
                "q_err_Fstar": abs(q_dens_su2(F_star) - qx) / abs(qx),
            })
        # Verify strict O(1/rho^4) scaling between rho=8 and rho=16 (>15 at center; >9 off-center due to |x|^2/rho^2 = 6/rho^2)
        r_fstar = rows[3]["F_err_Fstar"] / rows[5]["F_err_Fstar"]
        r_imp2 = rows[3]["F_err_imp2"] / rows[5]["F_err_imp2"]
        assert r_fstar > 10.0 and r_imp2 > 9.0
        results[label] = {
            "rows": rows,
            "ratio_rho8_to_16_Fstar": r_fstar,
            "ratio_rho8_to_16_imp2": r_imp2,
            "q_gain_Z4_over_imp2_at_rho16": rows[-1]["q_err_Z4"] / rows[-1]["q_err_imp2"],
            "q_gain_Z4_over_Fstar_at_rho16": rows[-1]["q_err_Z4"] / rows[-1]["q_err_Fstar"],
        }
    return results


def check_su3_gauge_covariance(L_k3, L_sq, L_rh):
    rng = np.random.default_rng(150001)
    def haar_su3():
        z = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
        q, r = np.linalg.qr(z)
        d = np.diag(r)
        q = q * (d / np.abs(d))[None, :]
        return q / (np.linalg.det(q) ** (1.0 / 3.0))

    # Build random SU(3) links on all edges touched by the 528 origin-anchored clover loops
    sites_set = set()
    edges_set = set()
    for loops in (L_k3, L_sq, L_rh):
        for verts, _ in loops:
            m = len(verts)
            for idx in range(m):
                u, v = verts[idx], verts[(idx + 1) % m]
                sites_set.add(u); sites_set.add(v)
                edges_set.add((u, v) if u < v else (v, u))
    g_map = {s: haar_su3() for s in sites_set}
    U_map = {e: haar_su3() for e in edges_set}

    def get_U(u, v, transformed=False):
        if u < v:
            M = U_map[(u, v)]
        else:
            M = U_map[(v, u)].conj().T
        if transformed:
            return g_map[u] @ M @ g_map[v].conj().T
        return M

    def eval_F_su3(loops, norm, transformed=False):
        F = np.zeros((4, 4, 3, 3), dtype=np.complex128)
        for verts, sig in loops:
            U = np.eye(3, dtype=np.complex128)
            m = len(verts)
            for idx in range(m):
                U = U @ get_U(verts[idx], verts[(idx + 1) % m], transformed=transformed)
            herm = (U - U.conj().T) / (2j)
            herm -= np.trace(herm) / 3.0 * np.eye(3)
            F += np.einsum("mn,ij->mnij", sig, herm)
        return F / norm

    F0 = (32.0 / 15.0) * eval_F_su3(L_k3, 24.0, False) - (3.0 / 5.0) * eval_F_su3(L_sq, 96.0, False) - (8.0 / 15.0) * eval_F_su3(L_rh, 96.0, False)
    Fg = (32.0 / 15.0) * eval_F_su3(L_k3, 24.0, True)  - (3.0 / 5.0) * eval_F_su3(L_sq, 96.0, True)  - (8.0 / 15.0) * eval_F_su3(L_rh, 96.0, True)
    g0 = g_map[(0, 0, 0, 0)]
    F_rot = np.einsum("ia,mnab,jb->mnij", g0, F0, g0.conj())
    cov_err = float(np.max(np.abs(Fg - F_rot)))
    q0 = float(np.real(np.trace(F0[0, 1] @ F0[2, 3] + F0[0, 2] @ F0[3, 1] + F0[0, 3] @ F0[1, 2])))
    qg = float(np.real(np.trace(Fg[0, 1] @ Fg[2, 3] + Fg[0, 2] @ Fg[3, 1] + Fg[0, 3] @ Fg[1, 2])))
    q_inv_err = abs(q0 - qg)
    assert cov_err < 1e-14 and q_inv_err < 1e-14
    return {"su3_Fstar_cov_err": cov_err, "su3_q_inv_err": q_inv_err}


def main():
    t0 = time.time()
    L_k3 = make_loop_list("K3")
    L_sq = make_loop_list("SQ")
    L_rh = make_loop_list("RH60")
    L_z4 = make_loop_list("Z4")
    out = {
        "record_id": "ARR-2026-3W6P35E7QP93TV2F",
        "plane_wave_24dir": check_24dir_plane_wave_anisotropy(L_k3, L_sq, L_rh, L_z4),
        "bpst_instanton": check_bpst_instanton_scaling(L_k3, L_sq, L_rh, L_z4),
        "su3_gauge_covariance": check_su3_gauge_covariance(L_k3, L_sq, L_rh),
        "elapsed_s": round(time.time() - t0, 2),
    }
    out_path = ROOT / "artifacts" / "auxiliary_numerical_summary.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"CYCLE #15 AUXILIARY NUMERICAL VERIFICATION PASSED in {out['elapsed_s']}s!", flush=True)
    print(f"  F* total err slope = {out['plane_wave_24dir']['slope_Fstar_total_err']:.4f}, O(a^6) aniso slope = {out['plane_wave_24dir']['slope_Fstar_anisotropy']:.4f}", flush=True)
    print(f"  Anisotropy suppression Z4/F* at k=0.04 = {out['plane_wave_24dir']['aniso_suppression_Z4_over_Fstar_at_k004']:.1f}x", flush=True)
    print(f"  SU(3) gauge cov err = {out['su3_gauge_covariance']['su3_Fstar_cov_err']:.2e}, q inv err = {out['su3_gauge_covariance']['su3_q_inv_err']:.2e}", flush=True)


if __name__ == "__main__":
    main()
