#!/usr/bin/env python3
"""Cycle #15 (ARR-2026-3W6P35E7QP93TV2F) Pytest Verification & Regression Suite."""
import ast
import json
import re
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def test_01_zero_float_summary_all_pass():
    p = ROOT / "artifacts" / "zero_float_summary.json"
    assert p.exists()
    data = json.loads(p.read_text(encoding="utf-8"))
    assert data["record_id"] == "ARR-2026-3W6P35E7QP93TV2F"
    for i in range(1, 11):
        assert data[f"cert_{i:02d}"]["status"] == "PASS"
    assert data["cert_10"]["float_literals"] == 0
    assert data["cert_10"]["float_calls"] == 0
    assert data["cert_10"]["float_imports"] == 0


def test_02_zero_float_ast_hygiene_independent():
    src = (ROOT / "src" / "verify_zero_float.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        assert not (isinstance(node, ast.Constant) and isinstance(node.value, float))
        if isinstance(node, ast.Import):
            for al in node.names:
                assert al.name.split(".")[0] not in {"numpy", "scipy", "math", "cmath", "mpmath"}
        if isinstance(node, ast.ImportFrom) and node.module:
            assert node.module.split(".")[0] not in {"numpy", "scipy", "math", "cmath", "mpmath"}


def test_03_lean_hygiene_and_axioms_audit():
    lean_p = ROOT / "lean" / "D4Oa4IsotropicCloverAndTopology.lean"
    audit_p = ROOT / "artifacts" / "lean_axioms_audit.txt"
    assert lean_p.exists() and audit_p.exists()
    raw = lean_p.read_text(encoding="utf-8")
    clean = re.sub(r"/-.*?-/", "", raw, flags=re.S)
    clean = re.sub(r"--[^\n]*", "", clean)
    for forbidden in ("import ", "sorry", "axiom ", "native_decide", "admit"):
        assert forbidden not in clean, f"Forbidden token {forbidden!r}"
    audit = audit_p.read_text(encoding="utf-8")
    assert "sorryAx" not in audit
    assert "Lean.ofReduceBool" not in audit
    for i in range(1, 11):
        assert f"thm{i:02d}_" in audit


def test_04_unique_3clover_weights_exact():
    wk, ws, wr = Fraction(32, 15), Fraction(-3, 5), Fraction(-8, 15)
    assert wk + ws + wr == 1
    assert 5 * wk + 8 * ws + 11 * wr == 0
    assert 7 * wk - 8 * ws + 37 * wr == 0
    assert (7 * wk + 37 * wr) * Fraction(15, 2) / 2160 == Fraction(-1, 60)


def test_05_auxiliary_numerical_summary_consistent():
    p = ROOT / "artifacts" / "auxiliary_numerical_summary.json"
    assert p.exists()
    aux = json.loads(p.read_text(encoding="utf-8"))
    pw = aux["plane_wave_24dir"]
    assert pw["slope_Fstar_total_err"] > 3.95
    assert pw["slope_Fstar_vs_iso_Oa4"] > 5.95
    assert pw["slope_Fstar_anisotropy"] > 5.95
    assert pw["aniso_suppression_Z4_over_Fstar_at_k004"] > 5e7
    assert aux["bpst_instanton"]["center_0000"]["q_gain_Z4_over_imp2_at_rho16"] > 170.0
    assert aux["bpst_instanton"]["offcenter_2110"]["q_gain_Z4_over_imp2_at_rho16"] > 200.0
    assert aux["su3_gauge_covariance"]["su3_Fstar_cov_err"] < 1e-14
    assert aux["su3_gauge_covariance"]["su3_q_inv_err"] < 1e-14
