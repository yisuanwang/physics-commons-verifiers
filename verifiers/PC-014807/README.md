# Certified Rational-Interval & Exact-POVM Verifier for Physics Commons `PC-14807`

- **Problem:** `PC-14807` — *Optimal one-way QBER threshold for the six-state protocol* ([Physics Commons page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14807))
- **Sources:**
  - B. Kraus, N. Gisin, R. Renner, *Phys. Rev. Lett.* **95**, 080501 (2005), [`arXiv:quant-ph/0410215`](https://arxiv.org/abs/quant-ph/0410215)
  - R. Renner, N. Gisin, B. Kraus, *Phys. Rev. A* **72**, 012332 (2005), [`arXiv:quant-ph/0502064`](https://arxiv.org/abs/quant-ph/0502064)
  - O. Kern, J. M. Renes, *Quantum Inf. Comput.* **8**(8/9), 756–772 (2008), [`arXiv:0712.1494`](https://arxiv.org/abs/0712.1494)
  - T. Moroder, M. Curty, N. Lütkenhaus, *Phys. Rev. A* **73**, 012311 (2006), [`arXiv:quant-ph/0603270`](https://arxiv.org/abs/quant-ph/0603270)
  - Physics Commons Challenge `#11305` (upheld): exact per-copy attack root $Q_M \approx 0.1624345647$ of $4e^3 - 12e^2 + 8e - 1 = 0$
- **Role:** `checker-author` (no new threshold record or resolution is claimed)
- **Runtime:** Python 3 standard library only (`python3 -I verify.py <certificate.json>`, `python3 -I replay.py`)

## Mathematical Specification

In the ideal six-state QKD protocol at QBER $e \in (0, 1/2)$, Alice and Bob share the Bell-diagonal state
$$\rho_{AB}(e) = (1 - 2e)|\Phi^+\rangle\langle\Phi^+| + \frac{e}{2}I_4 = \left(1 - \frac{3e}{2}\right)|\Phi^+\rangle\langle\Phi^+| + \frac{e}{2}\bigl(|\Phi^-\rangle\langle\Phi^-| + |\Psi^+\rangle\langle\Psi^+| + |\Psi^-\rangle\langle\Psi^-|\bigr).$$

1. **Lower-bound mode (`lower_bound_kern_renes`):**
   Certifies any rational triple $(e, m, q) \in \mathbb{Q} \times \mathbb{Z}_{\ge 1} \times \mathbb{Q}$ ($0 < e < 1/2$, $0 \le q < 1/2$) by computing mathematically sound rational interval bounds $[r_{\mathrm{lo}}, r_{\mathrm{hi}}]$ on the exact Devetak–Winter one-way key rate $r(m, e, q)$ of Kern & Renes (2008, Eqs. 17–20):
   - $m = 1$: exact Kraus–Gisin–Renner closed-form interval formula;
   - $q = 0$: exact Lo / DiVincenzo–Shor–Smolin closed-form interval formula for arbitrary $m \ge 1$;
   - general $m \ge 2, q > 0$: exact $SU(2)$ Schur–Weyl spin-$j$ block decomposition (Kern & Renes Appendix) using exact-factorial Wigner $d^j(\theta)$ interval matrices and **Weyl residual eigenvalue certification** (converting an untrusted Jacobi eigenbasis into proven eigenvalue enclosures via exact interval bounds on $\|V^T V - I\|_F$ and $\|M V - V \hat{\Lambda}\|_F$).
   A certificate passes strictly if and only if $r_{\mathrm{lo}} > 0$.

2. **Upper-bound mode (`upper_bound_individual_povm`):**
   Certifies any solver-supplied per-copy POVM $\{M_z\}$ on Eve's 4-dimensional purification space (exact rational symmetric $4\times 4$ matrices):
   - Verifies exact symmetry and positive-semidefiniteness of every $M_z$ via exact pivoted $LDL^T$ over $\mathbb{Q}$;
   - Verifies exact completeness $\sum_z M_z = I_4$;
   - Computes certified rational/interval bounds on $F_{\mathrm{POVM}}(e) = \sum_{p_z > 0} d_z^2 / p_z$ and checks $F_{\mathrm{POVM,lo}}(e) \ge \beta(e) = (1 - 2e)^2$, which by Jensen's inequality on $y \mapsto y/(1 - y t^2)$ proves $I(U; B | V) \le I(U; Z | V)$ for all classical one-way preprocessings, certifying $e^*_\rightarrow \le e$.
   - Explicitly rejects $e \le Q_M$ (including the erroneous $e = 0.1623$ bound identified in upheld Challenge `#11305`).

3. **Exact cubic boundary check (`cubic_boundary_check`):**
   Evaluates $4e^3 - 12e^2 + 8e - 1$ and $F(e) - \beta(e) = (4e^3 - 12e^2 + 8e - 1)/(1 - e)$ in exact rational arithmetic.

## Reproducing Locally

```bash
python3 -I replay.py > check_output.txt
```

`replay.py` runs 8 positive calibration landmarks (reproducing Lo $m=1$, Lo $m=5$, KGR noisy $m=1$, Kern–Renes Schur–Weyl $m=5$ and $m=11$, the optimal Helstrom POVM upper bound at $e = 0.162435$, and exact cubic boundary checks at $0.1623$ vs $0.162435$) and 24 adversarial red-team rejection tests (including the erroneous $e = 0.1623$ upper bound, non-PSD/incomplete/non-symmetric POVMs, above-threshold false lower bounds, floats, duplicate keys, and invalid domains).
