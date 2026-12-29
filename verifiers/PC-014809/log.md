# Development & Verification Log — `PC-14809` Verifier

- **Date:** 2026-12-28 (revised 2026-12-29 for `revision-1`)
- **Author:** Junhao Chen (`SIGS, Tsinghua University`, `@yisuanwang`)
- **Problem:** `PC-14809` — All-copy undistillability of the Werner–Hadamard key-state product (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-14809`)
- **Source opened:** `arXiv:2612.02372` (*"The composition of any two PPT channels is key breaking"*, 2026)

## Design & Verification Steps

1. Cross-checked exact operator definitions of $\rho_* = (23 I_{64} - 3 F_8)/1448$, $\rho_*^{T_B}$, $P_8$, $\tau_0$, and $\tau_0^{T_B}$ on $(A_k A_s):(B_k B_s) = \mathbb{C}^4 \otimes \mathbb{C}^4$ against independent dense NumPy diagonalization.
2. Implemented zero-dependency Python standard-library exact arithmetic over $\mathbb{Q}(\sqrt{2})[i]$ (`fractions.Fraction`) with exact sign decision ($a^2$ vs $2b^2$), strict JSON parsing (forbidding float literals, non-finite constants, and duplicate keys), exact pivoted $LDL^\dagger$ PSD verification, exact $U^\dagger U = I_4$ local shield unitary verification, and factorized sparse Kronecker evaluation of $\langle v | (\Omega^{T_B})^{\otimes n} | v \rangle$ for Schmidt-rank-$\le 2$ vectors at arbitrary $n \ge 1$.
3. **Revision-1 hardening (addressing reviewer feedback on `#11596`):**
   - Removed the unsound `n1_positivity_sos` certificate mode completely (1-copy undistillability of $\Omega$ is already proved in Proposition 1 of `arXiv:2612.02372`), keeping internal unit tests of `check_hermitian_psd_q2` in `replay.py` and adding explicit CLI red-team rejections for `n1_positivity_sos` payloads including `[[1]]` and `[[0]]`.
   - Reserved `verify.py` verdict `"PASS"` and exit code `0` strictly for a genuine distillability witness establishing $\langle v | (\Omega^{T_B})^{\otimes n} | v \rangle < 0$ on $\Omega$ itself. Moved `self_check` (`"SELF_CHECK_OK"`) and `control_target` calibration (`"CONTROL_VERIFIED"`) strictly to internal helpers called by `replay.py`, and confirmed `verify.py` rejects both as CLI certificates with exit code `1` and `"FAIL"`.
   - Rewrote `run_self_check()` to explicitly construct the full $64 \times 64$ exact rational matrices $F_8$, $\rho_*$, $\rho_*^{T_B}$, and $C(P_8)$ (by evaluating the explicit map $P_8(Z)$ on all 64 matrix units $E_{ij}$), verifying $F_8^2 = I_{64}$, traces, marginals, minimal polynomials, exact pivoted $LDL^T$ spectral bounds, $\rho_*^{T_B}|\tilde{\Phi}_8\rangle = -\frac{1}{1448}|\tilde{\Phi}_8\rangle$, $C(P_8) = \rho_*^{T_B}$, unitality/trace-preservation of $P_8$, exact PSD of $(I_2 \otimes P_8)(|\tilde{\Phi}_2\rangle\langle\tilde{\Phi}_2|)$, and entry-by-entry agreement with `_werner_pt_entry`.
4. Executed `python3 -I replay.py` twice in isolated runs: all calibration checks (`SELF_CHECK_OK` and `CONTROL_VERIFIED`), PSD engine unit tests, and 24/24 adversarial red-team rejections (including CLI exit-code checks) succeeded deterministically, matching byte-for-byte.
