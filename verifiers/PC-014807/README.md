# Certified Rational-Interval & Exact-POVM Reproduction Verifier for Physics Commons `PC-14807`

- **Problem:** `PC-14807` — *Optimal one-way QBER threshold for the six-state protocol* ([Physics Commons page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14807))
- **Sources:**
  - B. Kraus, N. Gisin, R. Renner, *Phys. Rev. Lett.* **95**, 080501 (2005), [`arXiv:quant-ph/0410215`](https://arxiv.org/abs/quant-ph/0410215)
  - R. Renner, N. Gisin, B. Kraus, *Phys. Rev. A* **72**, 012332 (2005), [`arXiv:quant-ph/0502064`](https://arxiv.org/abs/quant-ph/0502064)
  - O. Kern, J. M. Renes, *Quantum Inf. Comput.* **8**(8/9), 756–772 (2008), [`arXiv:0712.1494`](https://arxiv.org/abs/0712.1494)
  - T. Moroder, M. Curty, N. Lütkenhaus, *Phys. Rev. A* **73**, 012311 (2006), [`arXiv:quant-ph/0603270`](https://arxiv.org/abs/quant-ph/0603270)
  - Physics Commons Challenge `#11305` (upheld): exact per-copy attack root $Q_M \approx 0.1624345647$ of $4e^3 - 12e^2 + 8e - 1 = 0$
- **Role:** `checker-author` (reproduction & bounded-block-length verifier; no new threshold record or resolution is claimed)
- **Runtime:** Python 3 standard library only (`python3 -I verify.py <certificate.json>`, `python3 -I replay.py`)

## Scope and Limitations

> **Important:** This tool is a **reproduction and bounded-block-length verifier (`m <= 60`)** and **cannot certify an improvement over the current published `PC-14807` literature records**:
> - **Upper-bound mode (`upper_bound_individual_povm`):** Every per-copy POVM satisfies $F_{\mathrm{POVM}}(e) \le F_{\mathrm{SLD}}(e)$, so this mode can only accept QBER values strictly above the existing per-copy boundary $Q_M \approx 0.1624345647$ and can never improve upon $Q_M$.
> - **Lower-bound mode (`lower_bound_kern_renes`):** General $q > 0$ certified Schur–Weyl mode is capped at $m \le 60$ for pure-stdlib runtime, whereas the published Kern–Renes $0.14593$ lower-bound record requires $m = 300$ (and $q = 0$ alone saturates well below $0.14593$).
> - Every JSON verdict emitted by `verify.py` explicitly sets `"can_certify_record_improvement": false` and includes `"scope_limitation"`.

## Mathematical Specification

In the ideal six-state QKD protocol at QBER $e \in (0, 1/2)$, Alice and Bob share the Bell-diagonal state
$$\rho_{AB}(e) = (1 - 2e)|\Phi^+\rangle\langle\Phi^+| + \frac{e}{2}I_4 = \left(1 - \frac{3e}{2}\right)|\Phi^+\rangle\langle\Phi^+| + \frac{e}{2}\bigl(|\Phi^-\rangle\langle\Phi^-| + |\Psi^+\rangle\langle\Psi^+| + |\Psi^-\rangle\langle\Psi^-|\bigr).$$

1. **Lower-bound mode (`lower_bound_kern_renes`):**
   Certifies any rational triple $(e, m, q) \in \mathbb{Q} \times \mathbb{Z}_{\ge 1} \times \mathbb{Q}$ ($0 < e < 1/2$, $0 \le q < 1/2$, with $m \le 60$ when $q > 0$) by computing mathematically sound rational interval bounds $[r_{\mathrm{lo}}, r_{\mathrm{hi}}]$ on the exact Devetak–Winter one-way key rate $r(m, e, q)$ of Kern & Renes (2008, Eqs. 17–20):
   - $m = 1$: exact Kraus–Gisin–Renner closed-form interval formula;
   - $q = 0$: exact Lo / DiVincenzo–Shor–Smolin closed-form interval formula;
   - general $2 \le m \le 60, q > 0$: exact $SU(2)$ Schur–Weyl spin-$j$ block decomposition (Kern & Renes Appendix) using exact-factorial Wigner $d^j(\theta)$ interval matrices and **Weyl residual eigenvalue certification** (converting an untrusted Jacobi eigenbasis into proven eigenvalue enclosures via exact interval bounds on $\|V^T V - I\|_F$ and $\|M V - V \hat{\Lambda}\|_F$).
   A certificate passes strictly if and only if $r_{\mathrm{lo}} > 0$.

2. **Upper-bound mode (`upper_bound_individual_povm`):**
   Certifies any bit-flip-symmetric per-copy POVM $\{M_z\}$ on Eve's 4-dimensional purification space (exact rational symmetric $4\times 4$ matrices in the canonical basis $\{|0\rangle, |1\rangle, |\tilde{2}\rangle, |\tilde{3}\rangle\}$):
   - Verifies exact matrix symmetry ($M_z = M_z^T$) and positive-semidefiniteness of every $M_z$ via exact pivoted $LDL^T$ over $\mathbb{Q}$;
   - Verifies exact completeness $\sum_z M_z = I_4$;
   - **Verifies exact Alice bit-flip symmetry:** In Eve's canonical basis, Alice's bit flip $X \mapsto 1 - X$ acts via conjugation by the involution $S = \operatorname{diag}(1, -1) \oplus X_{23}$ ($S \rho_E^0 S = \rho_E^1$, $S^2 = I_4$). The verifier strictly requires an involutive pairing $\pi$ on outcome indices ($\pi(\pi(z)) = z$) such that $S M_z S = M_{\pi(z)}$ identically in $\mathbb{Q}$ for all $z$. This guarantees that Eve's measurement channel $X \to Z$ is a **binary-input memoryless symmetric (BMS) channel** (exact convex mixture of BSCs), which rigorously justifies the Jensen inequality step on the convex increasing map $y \mapsto y / (1 - y t^2)$ proving concavity of $g(t) = H(Z) - H(B)$ on $[-1, 1]$, i.e., $I(U; B | V) \le I(U; Z | V)$ for all classical one-way preprocessings;
   - Computes certified rational/interval bounds on $F_{\mathrm{POVM}}(e) = \sum_{p_z > 0} d_z^2 / p_z$ and checks $F_{\mathrm{POVM,lo}}(e) \ge \beta(e) = (1 - 2e)^2$, certifying $e^*_\rightarrow \le e$.
   - Explicitly rejects $e \le Q_M$ (including the erroneous $e = 0.1623$ bound identified in upheld Challenge `#11305`) and all bit-flip-asymmetric POVMs (including asymmetric POVMs at $e = 1/4$ and $e = 23/100$ that satisfy $F_{\mathrm{POVM}} \ge \beta$ despite failing less-noisiness).

3. **Exact cubic boundary check (`cubic_boundary_check`):**
   Evaluates $4e^3 - 12e^2 + 8e - 1$ and $F(e) - \beta(e) = (4e^3 - 12e^2 + 8e - 1)/(1 - e)$ in exact rational arithmetic.

## Reproducing Locally

```bash
python3 -I replay.py > check_output.txt
```

`replay.py` runs 8 positive calibration landmarks (reproducing Lo $m=1$, Lo $m=5$, KGR noisy $m=1$, Kern–Renes Schur–Weyl $m=5$ and $m=11$, the optimal symmetric Helstrom POVM upper bound at $e = 0.162435$, and exact cubic boundary checks at $0.1623$ vs $0.162435$) and 30 adversarial red-team rejection tests (including the erroneous $e = 0.1623$ upper bound, 6 bit-flip-asymmetric POVM attacks at $e = 1/4$ and $e = 23/100$ verified both in-process and via CLI exit code, non-PSD/incomplete/non-symmetric POVMs, above-threshold false lower bounds, floats, duplicate keys, and invalid domains).
