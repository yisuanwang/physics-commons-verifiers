# Development & Verification Log — `PC-14809` Verifier

- **Date:** 2026-12-28
- **Author:** Junhao Chen (`SIGS, Tsinghua University`, `@yisuanwang`)
- **Problem:** `PC-14809` — All-copy undistillability of the Werner–Hadamard key-state product (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-14809`)
- **Source opened:** `arXiv:2612.02372` (*"The composition of any two PPT channels is key breaking"*, 2026)

## Design & Verification Steps

1. Cross-checked exact operator definitions of $\rho_* = (23 I_{64} - 3 F_8)/1448$, $\rho_*^{T_B}$, $P_8$, $\tau_0$, and $\tau_0^{T_B}$ on $(A_k A_s):(B_k B_s) = \mathbb{C}^4 \otimes \mathbb{C}^4$ against independent dense NumPy diagonalization (`Tr(tau_0) = 1`, `Tr_B(tau_0) = I_4/4`, `tau_0 >= 0`, `tau_0^{T_B} >= 0`, `eigs(rho_*^{T_B}) = {-1/1448, 23/1448}`).
2. Implemented zero-dependency Python standard-library exact arithmetic over $\mathbb{Q}(\sqrt{2})[i]$ (`fractions.Fraction`) with exact sign decision ($a^2$ vs $2b^2$), strict JSON parsing (forbidding float literals, non-finite constants, and duplicate keys), exact pivoted $LDL^\dagger$ PSD verification, exact $U^\dagger U = I_4$ local shield unitary verification, and factorized sparse Kronecker evaluation of $\langle v | (\Omega^{T_B})^{\otimes n} | v \rangle$ for Schmidt-rank-$\le 2$ vectors at arbitrary $n \ge 1$.
3. Executed `python3 -I replay.py` twice from clean temporary directories: 5/5 positive & control cases passed, 22/22 adversarial red-team attacks rejected, outputs matched byte-for-byte.
