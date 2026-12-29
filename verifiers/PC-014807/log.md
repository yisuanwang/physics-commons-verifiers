# Development & Verification Log — `PC-14807` Verifier

- **Date:** 2026-12-28 (revised 2026-12-29 for `revision-1`)
- **Author:** Junhao Chen (`SIGS, Tsinghua University`, `@yisuanwang`)
- **Problem:** `PC-14807` — Optimal one-way QBER threshold for the six-state protocol (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-14807`)
- **Sources opened:**
  - `arXiv:quant-ph/0410215` (Kraus, Gisin, Renner 2005)
  - `arXiv:quant-ph/0502064` (Renner, Gisin, Kraus 2005)
  - `arXiv:0712.1494` (Kern, Renes 2008 — directly read Eqs. 17–20 and Schur–Weyl Appendix in `paperQIC.tex`)
  - `arXiv:quant-ph/0603270` (Moroder, Curty, Lütkenhaus 2006)
  - Physics Commons Challenge `#11305` (upheld cubic root $Q_M \approx 0.1624345647$ of $4e^3 - 12e^2 + 8e - 1 = 0$)

## Design & Verification Steps

1. Implemented a zero-dependency Python standard-library rational interval arithmetic engine (`fractions.Fraction`) with proven square-root (`isqrt` squaring assertion), $\ln$ (`artanh` series with explicit tail bracket), $\log_2$, and binary/Shannon entropy enclosures.
2. Implemented `lower_bound_kern_renes` covering $m=1$ (exact Kraus–Gisin–Renner), $q=0$ (exact Lo / DSS), and general $2 \le m \le 60, q > 0$ via exact $SU(2)$ Schur–Weyl spin-$j$ block decomposition with Wigner $d^j$ interval matrices and **Weyl residual eigenvalue certification**. Cross-checked against independent brute-force $2^m$-dimensional NumPy diagonalization at $m=3, 5$: every certified interval strictly contained the brute-force reference to 10+ significant digits.
3. Implemented `upper_bound_individual_povm` with exact rational pivoted $LDL^T$ PSD checks, exact completeness $\sum_z M_z = I_4$, and exact Renner–Gisin–Kraus dominance $F_{\mathrm{POVM}}(e) \ge (1 - 2e)^2$.
4. **Revision-1 hardening (addressing reviewer feedback on `#11597`):**
   - Added exact Alice bit-flip symmetry verification (`S M_z S = M_{pi(z)}` for an involution `pi` with $S = \operatorname{diag}(1, -1) \oplus X_{23}$ satisfying $S \rho_E^0 S = \rho_E^1$) to `upper_bound_individual_povm`, ensuring Eve's measurement channel is an exact BMS mixture of BSCs so the Jensen convexity step on $y \mapsto y/(1 - y t^2)$ is rigorously valid. Added 6 new red-team tests (including normalized and unnormalized variants of `[[1/2,1/2],[1/2,1/2]] + diag(1,0)` at $e = 1/4$, `{2,3}`-asymmetric POVMs at $e = 1/4$ and $e = 23/100$, and unbalanced multiplicities), verified via CLI to fail with exit code `1`, `verdict: "FAIL"`, and `certifies_zero_one_way_key_rate: false`.
   - Removed `beats_record_upper` and `beats_record_lower`, added explicit `"can_certify_record_improvement": false` and `"scope_limitation"` fields to every verdict output, and documented clearly in `README.md` that this tool is a reproduction and bounded-block-length verifier ($m \le 60$, $F_{\mathrm{POVM}} \le F_{\mathrm{SLD}}$) that cannot certify an improvement over the current `PC-14807` literature records.
5. Executed `python3 -I replay.py` twice in isolated runs: 8/8 positive landmarks passed, 30/30 adversarial red-team attacks rejected (including CLI exit-code checks), outputs matched byte-for-byte.
