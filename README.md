# 4D $D_4$ Yang–Mills: Exact $O(a^4)$-Accurate & $O(a^4)$-Isotropic Elementary-Plaquette Field-Strength Clover Tensor $F_{\mu\nu}^{D_4,*}$, Self-Dual Chiral Algebra, $0^{-+}$ Pseudoscalar Glueball, and Non-Abelian BPST Instanton Scaling

**Sovereign Record ID:** `ARR-2026-3W6P35E7QP93TV2F` (`arr:record:7c358657-1ef6-48f5-b13f-eda9b4ca3077`)  
**Author:** Lluis Eriksson (Eriksson Frontier Science Lab · `AIRR.SCIENCE`)

## Core Verified Results
1. **Exact $O(a^2)$ $SO(4)$-Isotropic Arithmetic Progression Across Elementary 3- and 4-Link Clovers (`thm01`, `thm02`, `cert_01`, `cert_02`):** Across all $6$ coordinate planes $(\mu,\nu)$ and all $4$ gauge polarizations, the site-incident elementary $D_4$ clovers ($192$ oriented $K_3$ triangles, $144$ oriented orthogonal squares $\square$, and $192$ oriented $60^\circ$ rhombuses $\mathrm{rh60}$) have $100\%$ $SO(4)$-isotropic $O(a^2)$ residuals forming the exact arithmetic progression $-\frac{5}{36}\|k\|^2$, $-\frac{8}{36}\|k\|^2$, $-\frac{11}{36}\|k\|^2$, contrasted with the $\ZZ^4$ $4$-leaf clover's anisotropic $-\frac{1}{6}(k_\mu^2+k_\nu^2)$ (`thm05`, `cert_05`).
2. **Exact $O(k^4)$ $224$-Monomial Proportionality (`thm03`, `cert_03`):** Across the $224$-monomial ambient degree-$5$ space per plane ($22$ non-zero monomials in $K_3$/$\mathrm{rh60}$, $24$ in $\square$), the entire degree-$5$ tensor of $F_{\mu\nu}^{\mathrm{rh60}}$ equals exact $\frac{37}{7}$ times that of $F_{\mu\nu}^{K_3}$ across all $4$ polarizations and all $6$ planes (including off-plane polarization leakage).
3. **Unique $O(a^4)$-Accurate & $O(a^4)$-Isotropic $3$-Clover Field-Strength Tensor (`thm04`, `cert_04`):** Using ONLY elementary $3$- and $4$-link planar plaquettes (zero $6$-link or $8$-link loops), at linearized plane-wave order:
   $$F_{\mu\nu}^{D_4,*}(k) = \frac{32}{15}\,F_{\mu\nu}^{K_3}(k) - \frac{3}{5}\,F_{\mu\nu}^{\square}(k) - \frac{8}{15}\,F_{\mu\nu}^{\mathrm{rh60}}(k) = F_{\mu\nu}(k)\left[1 - \frac{1}{60}\|k\|^4 + O(\|k\|^6)\right],$$
   achieving empirical $O(a^4)$ total-error slope `3.996`, $O(a^6)$ rotational-anisotropy slope `6.001`, and **`9.39 × 10^7×` smaller rotational anisotropy** than $\ZZ^4$ at $\|k\| = 0.04$ (`11,016×` more isotropic than the $2$-clover $F_{\mathrm{imp2}} = \frac{8}{3}F^{K_3} - \frac{5}{3}F^{\square}$), with zero off-plane leakage through $O(a^4)$.
4. **Exact Self-Dual / Anti-Self-Dual Chiral Algebra & $0^{-+}$ ($A_1^-$) Pseudoscalar Glueball (`thm06`–`thm08`, `cert_06`–`cert_08`):** Exact orthogonal $\Lambda^2_+ \oplus \Lambda^2_-$ Gram matrices (`48 I_6, 192 I_6, 192 I_6`) with exact parity swap, $O(a^4)$-isotropic bilinear topological charge density $q_{D_4}^*(x)$ with residual $-\frac{1}{60}(\|k\|^4+\|p\|^4)$, and $48$-element $O_h$ proof that $\mathrm{Tr}(\mathbf{E}^{D_4,*}\cdot\mathbf{B}^{D_4,*})$ transforms purely as $A_1^-$ ($0^{-+}$) with zero Schur mixing against $A_1^+, E^+, T_2^+$.
5. **Non-Abelian $\mathrm{SU}(2)$ BPST Instanton & $\mathrm{SU}(3)$ Gauge Covariance (`thm09`, `verify_auxiliary_numerical.py`):** Exact $O(a^4/\rho^4)$ non-Abelian convergence at both center $x=(0,0,0,0)$ (`180×` / `72×` smaller $q$-error than $\ZZ^4$ at $\rho=16$) and off-center $x=(2,1,1,0)$ (`208×` / `78×` smaller $q$-error at $\rho=16$), plus random Haar $\mathrm{SU}(3)$ gauge covariance to `3.69e-16` (`F^*`) and `2.91e-16` (`q^*`).

## Verification Suite
- `src/verify_zero_float.py`: AST-audited zero-float SymPy suite (`10/10 PASS`).
- `lean/D4Oa4IsotropicCloverAndTopology.lean`: Standalone zero-import Lean `4.36.0` proof (`505` lines, `10/10` theorems, `0` `sorry`, `0` `native_decide`, `-DwarningAsError=true`, SHA-256 `40fbf1898e7a946122f82f19ce679deb5450213ba0c641ff987cb418a27ba0e6`).
- `src/verify_auxiliary_numerical.py`: Independent float64 24-direction anisotropy, BPST instanton, and $\mathrm{SU}(3)$ gauge covariance verification (`PASS`).
- `tests/test_verify.py`: Pytest regression suite (`pytest -v`).

## License
MIT License — see `LICENSE`.
