# Exact $\mathbb{Q}(\sqrt{2})[i]$ Verifier for Physics Commons `PC-14809`

- **Problem:** `PC-14809` — *All-copy undistillability of the Werner–Hadamard key-state product* ([Physics Commons page](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14809))
- **Source:** `arXiv:2612.02372` (*"The composition of any two PPT channels is key breaking"*, 2026)
- **Role:** `checker-author` (no resolution or new bound for `PC-14809` is claimed)
- **Runtime:** Python 3 standard library only (`python3 -I verify.py <certificate.json>`, `python3 -I replay.py`)

## Mathematical Specification

On $(\mathbb{C}^8 \otimes \mathbb{C}^4)_A \otimes (\mathbb{C}^8 \otimes \mathbb{C}^4)_B = \mathbb{C}^{32} \otimes \mathbb{C}^{32}$, the target state is $\Omega = \rho_* \otimes \tau_0$, where:

1. **Werner factor ($\mathbb{C}^8 \otimes \mathbb{C}^8$):**
   $$\rho_* = \frac{1}{1448}(23 I_{64} - 3 F_8), \qquad \rho_*^{T_B} = \frac{1}{1448}(23 I_{64} - 3 F_8^{T_B}) = \frac{1}{1448}(23 I_{64} - 24 |\Phi_8\rangle\langle\Phi_8|),$$
   with $F_8(|x\rangle \otimes |y\rangle) = |y\rangle \otimes |x\rangle$, $\operatorname{Tr}(\rho_*) = 1$, eigenvalues $\{20/1448 \text{ (mult. 36)}, 26/1448 \text{ (mult. 28)}\}$ for $\rho_*$, and eigenvalues $\{-1/1448 \text{ (mult. 1)}, 23/1448 \text{ (mult. 63)}\}$ for $\rho_*^{T_B}$. The dual linear map $P_8(Z) = (23\operatorname{Tr}(Z) I_8 - 3Z)/181$ is unital, trace-preserving, and has normalized Choi matrix $C(P_8) = \frac{1}{8}\sum_{i,j=0}^7 |i\rangle\langle j| \otimes P_8(|i\rangle\langle j|) = \rho_*^{T_B}$.

2. **Hadamard PPT key-state factor ($\mathbb{C}^4 \otimes \mathbb{C}^4 = (A_k A_s):(B_k B_s)$):**
   With $q_0 = 2 - \sqrt{2} \in \mathbb{Q}(\sqrt{2})$, and on the shield qubits $A_s B_s$ (in basis $|00\rangle, |01\rangle, |10\rangle, |11\rangle$):
   $$P = \operatorname{diag}(1,0,0,1), \quad V = |00\rangle\langle 00| + |01\rangle\langle 10| + |10\rangle\langle 01| - |11\rangle\langle 11|, \quad H = \frac{1}{\sqrt{2}}(|00\rangle\langle 00| + |00\rangle\langle 11| + |11\rangle\langle 00| - |11\rangle\langle 11|),$$
   $$\tau_0 = \frac{q_0}{8}(|00\rangle\langle 00| + |11\rangle\langle 11|) \otimes I_4 + \frac{q_0}{8}(|00\rangle\langle 11| + |11\rangle\langle 00|) \otimes V + \frac{1-q_0}{4}(|01\rangle\langle 01| + |10\rangle\langle 10|) \otimes P + \frac{1-q_0}{4}(|01\rangle\langle 10| + |10\rangle\langle 01|) \otimes H.$$
   Every entry of $\tau_0$ and $\tau_0^{T_B}$ lies strictly in $\mathbb{Q}(\sqrt{2})$.

3. **Distillability criterion and scope:**
   By the $n$-copy 2-distillability criterion, $E_D(\Omega) > 0$ if and only if there exists an integer $n \ge 1$ and a vector $|v\rangle = |a_1\rangle \otimes |b_1\rangle + |a_2\rangle \otimes |b_2\rangle \in (\mathbb{C}^{32})^{\otimes n}_A \otimes (\mathbb{C}^{32})^{\otimes n}_B$ of Schmidt rank at most $2$ across the aggregate $A:B$ cut such that
   $$\langle v | (\Omega^{T_B})^{\otimes n} | v \rangle < 0.$$
   Because 1-copy undistillability of $\Omega$ is already proved in Proposition 1 of `arXiv:2612.02372`, no $n=1$ witness on $\Omega$ can pass, and only a genuine $n \ge 2$ Schmidt-rank-$\le 2$ witness on $\Omega$ can produce a passing verdict. No 1-copy PSD/SOS certificate mode is offered.

## Strict Verdict & Exit-Code Contract

- **`verify.py <certificate.json>`** accepts **only** `mode: "distillability_witness"` targeting $\Omega = \rho_* \otimes \tau_0$ itself (no `control_target`, no `self_check`, no `n1_positivity_sos`).
  - Returns JSON `"verdict": "PASS"`, `"pc_14809_claim": true`, and exit code `0` **strictly if and only if** the certificate proves $\langle v | (\Omega^{T_B})^{\otimes n} | v \rangle < 0$ for $\Omega$ itself.
  - Rejects all non-witness inputs (including `self_check`, `control_target`, and removed `n1_positivity_sos` payloads) with `"verdict": "FAIL"`, `"pc_14809_claim": false`, and exit code `1`.
- **`replay.py`** runs internal algebraic self-checks (`run_self_check`, verdict `"SELF_CHECK_OK"`, never `"PASS"`), positive-control calibrations on the known 1-distillable state $W_8(-1/2) \otimes \tau_0$ (`verify_control_witness`, verdict `"CONTROL_VERIFIED"`, never `"PASS"`), internal unit tests of the $\mathbb{Q}(\sqrt{2})[i]$ $LDL^\dagger$ PSD engine, and 24 adversarial red-team rejections (including CLI exit-code checks).

## Exact Soundness Guarantees

- **Zero floating-point trust:** All arithmetic executes over $\mathbb{Q}(\sqrt{2})[i]$ using Python's `fractions.Fraction`. The strict JSON parser rejects floating-point tokens, `NaN`/`Infinity`, and duplicate object keys.
- **Exact sign test:** For $a + b\sqrt{2} \in \mathbb{Q}(\sqrt{2})$ with $a, b$ of opposite sign, the sign is decided solely by comparing exact rational squares $a^2$ and $2b^2$.
- **Explicit construction of $\rho_*$, $\rho_*^{T_B}$, $P_8$, $\tau_0$, and $\tau_0^{T_B}$:** `run_self_check()` constructs the full $64 \times 64$ exact rational matrices $F_8$, $\rho_*$, $\rho_*^{T_B}$, and the normalized Choi matrix $C(P_8) = \frac{1}{8}\sum_{i,j} |i\rangle\langle j| \otimes P_8(E_{ij})$ (via the explicit linear map $P_8(Z)$), plus the $16 \times 16$ matrices $\tau_0$ and $\tau_0^{T_B}$ over $\mathbb{Q}(\sqrt{2})$. It directly verifies $F_8^2 = I_{64}$, $\operatorname{Tr}(\rho_*) = 1$, $\operatorname{Tr}_B(\rho_*) = I_8/8$, exact minimal polynomials and pivoted $LDL^T$ spectral bounds for $\rho_*$ and $\rho_*^{T_B}$, explicit eigenvector equation $\rho_*^{T_B} |\tilde{\Phi}_8\rangle = -\frac{1}{1448}|\tilde{\Phi}_8\rangle$, entry-by-entry equality $C(P_8) = \rho_*^{T_B}$, entry-by-entry agreement with the factorized evaluator `_werner_pt_entry`, unitality/trace-preservation of $P_8$, exact PSD of $(I_2 \otimes P_8)(|\tilde{\Phi}_2\rangle\langle\tilde{\Phi}_2|)$, and exact pivoted $LDL^\dagger$ PSD of $\tau_0$ and $\tau_0^{T_B}$ (both rank $6$).
- **Factorized multi-copy evaluation:** Evaluates $\langle v | (\Omega^{T_B})^{\otimes n} | v \rangle$ directly on sparse basis tuples in $\{0,\dots,31\}^n$ without materializing $32^{2n} \times 32^{2n}$ matrices.
- **Exact local unitary verification:** Optional local shield rotations $U_A, U_B \in U(4)$ over $\mathbb{Q}(\sqrt{2})[i]$ are verified to satisfy $U^\dagger U = I_4$ identically before transforming $\tau_0^{T_B} \mapsto (U_A \otimes U_B^*) \tau_0^{T_B} (U_A \otimes U_B^*)^\dagger$.

## Reproducing Locally

```bash
python3 -I replay.py > check_output.txt
python3 -I verify.py examples/candidate_omega_n2_rejected.json  # expected FAIL (exit 1)
```
