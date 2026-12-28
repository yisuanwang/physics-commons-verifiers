# Development & Verification Log — `PC-14807` Verifier

- **Date:** 2026-12-28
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
2. Implemented `lower_bound_kern_renes` covering $m=1$ (exact Kraus–Gisin–Renner), $q=0$ (exact Lo / DSS), and general $m \ge 2, q > 0$ via exact $SU(2)$ Schur–Weyl spin-$j$ block decomposition with Wigner $d^j$ interval matrices and **Weyl residual eigenvalue certification**. Cross-checked against independent brute-force $2^m$-dimensional NumPy diagonalization at $m=3, 5$: every certified interval strictly contained the brute-force reference to 10+ significant digits.
3. Implemented `upper_bound_individual_povm` with exact rational pivoted $LDL^T$ PSD checks, exact completeness $\sum_z M_z = I_4$, and exact Renner–Gisin–Kraus dominance $F_{\mathrm{POVM}}(e) \ge (1 - 2e)^2$, certifying the optimal Helstrom POVM at $e = 0.162435 > Q_M$ and rejecting $e = 0.1623$ and $e = 0.162434$ (matching upheld Challenge `#11305`).
4. Executed `python3 -I replay.py` twice from clean temporary directories: 8/8 positive landmarks passed, 24/24 adversarial red-team attacks rejected, outputs matched byte-for-byte.
