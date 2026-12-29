"""Exact Q(sqrt(2))[i] verifier for Physics Commons PC-14809.

Problem PC-14809: All-copy undistillability of the Werner-Hadamard key-state product
  Omega = rho_* (x) tau_0  on  (C^8 (x) C^4)_A (x) (C^8 (x) C^4)_B = C^32 (x) C^32.

Reference:
  https://openrsi.foundation/openrsi-physics/#commons/p/PC-14809
  arXiv:2612.02372 ("The composition of any two PPT channels is key breaking")

All arithmetic is exact in the number field Q(sqrt(2))[i] using Python's
standard-library `fractions.Fraction`. No floating-point numbers are trusted
for any acceptance or rejection decision.

CLI Certificate Verification (`python3 -I verify.py <certificate.json>`):
  Verdict "PASS" and exit code 0 are reserved STRICTLY for a genuine exact
  multi-copy Schmidt-rank-<=2 distillability witness establishing
    <v | (Omega^{T_B})^{x n} | v> < 0
  on the actual PC-14809 target state Omega = rho_* (x) tau_0 (proving
  E_D(Omega) > 0). Note that 1-copy undistillability of Omega is already
  proved in Proposition 1 of arXiv:2612.02372, so any passing witness on Omega
  must have n >= 2.

  Only `mode: "distillability_witness"` targeting Omega itself (no
  `control_target`) is accepted by `verify.py`. Self-check (`run_self_check`,
  verdict `SELF_CHECK_OK`) and positive-control calibration
  (`verify_control_witness`, verdict `CONTROL_VERIFIED`) are internal library
  routines invoked strictly by `replay.py` and are never accepted as
  certificates by `verify.py`.

Usage:
  python3 -I verify.py <certificate.json>
"""
from __future__ import annotations

import argparse
import json
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

# ---------------------------------------------------------------------------
# Exact arithmetic in Q(sqrt(2)) and Q(sqrt(2))[i]
# ---------------------------------------------------------------------------


class Q2:
    """Exact element a + b * sqrt(2) with a, b in Q."""

    __slots__ = ("a", "b")

    def __init__(self, a: Fraction | int = 0, b: Fraction | int = 0) -> None:
        self.a = a if isinstance(a, Fraction) else Fraction(a)
        self.b = b if isinstance(b, Fraction) else Fraction(b)

    def __repr__(self) -> str:
        if self.b == 0:
            return str(self.a)
        if self.a == 0:
            return f"({self.b})*sqrt(2)"
        return f"({self.a} + ({self.b})*sqrt(2))"

    def to_json(self) -> List[str]:
        return [str(self.a), str(self.b)]

    def to_approx_float(self) -> float:
        return float(self.a) + float(self.b) * (2.0 ** 0.5)

    def __eq__(self, other: object) -> bool:
        if isinstance(other, (int, Fraction)):
            return self.a == other and self.b == 0
        if isinstance(other, Q2):
            return self.a == other.a and self.b == other.b
        return NotImplemented

    def __neg__(self) -> "Q2":
        return Q2(-self.a, -self.b)

    def __add__(self, other: "Q2 | Fraction | int") -> "Q2":
        if isinstance(other, (int, Fraction)):
            return Q2(self.a + other, self.b)
        return Q2(self.a + other.a, self.b + other.b)

    def __sub__(self, other: "Q2 | Fraction | int") -> "Q2":
        if isinstance(other, (int, Fraction)):
            return Q2(self.a - other, self.b)
        return Q2(self.a - other.a, self.b - other.b)

    def __mul__(self, other: "Q2 | Fraction | int") -> "Q2":
        if isinstance(other, (int, Fraction)):
            return Q2(self.a * other, self.b * other)
        return Q2(self.a * other.a + 2 * self.b * other.b,
                  self.a * other.b + self.b * other.a)

    def __truediv__(self, other: "Q2 | Fraction | int") -> "Q2":
        if isinstance(other, (int, Fraction)):
            if other == 0:
                raise ZeroDivisionError("division by zero in Q(sqrt(2))")
            return Q2(self.a / other, self.b / other)
        norm = other.a * other.a - 2 * other.b * other.b
        if norm == 0:
            raise ZeroDivisionError("division by zero in Q(sqrt(2))")
        return self * Q2(other.a / norm, -other.b / norm)

    def sign(self) -> int:
        """Exact sign in {-1, 0, +1} of a + b*sqrt(2) with zero float usage."""
        a, b = self.a, self.b
        if a == 0 and b == 0:
            return 0
        if a >= 0 and b >= 0:
            return 1
        if a <= 0 and b <= 0:
            return -1
        # Opposite signs: compare a^2 vs 2*b^2 exactly in Q.
        lhs = a * a
        rhs = 2 * b * b
        if a > 0:
            return 1 if lhs > rhs else (-1 if lhs < rhs else 0)
        return 1 if rhs > lhs else (-1 if rhs < lhs else 0)

    def is_zero(self) -> bool:
        return self.a == 0 and self.b == 0

    def is_positive(self) -> bool:
        return self.sign() > 0

    def is_negative(self) -> bool:
        return self.sign() < 0


Q2_ZERO = Q2(0, 0)
Q2_ONE = Q2(1, 0)
Q2_SQRT2 = Q2(0, 1)
Q2_INV_SQRT2 = Q2(0, Fraction(1, 2))


class CQ2:
    """Exact element re + i * im with re, im in Q(sqrt(2))."""

    __slots__ = ("re", "im")

    def __init__(self, re: Q2 | Fraction | int = Q2_ZERO, im: Q2 | Fraction | int = Q2_ZERO) -> None:
        self.re = re if isinstance(re, Q2) else Q2(re, 0)
        self.im = im if isinstance(im, Q2) else Q2(im, 0)

    def __repr__(self) -> str:
        if self.im.is_zero():
            return repr(self.re)
        return f"({self.re} + i*{self.im})"

    def __eq__(self, other: object) -> bool:
        if isinstance(other, CQ2):
            return self.re == other.re and self.im == other.im
        if isinstance(other, (Q2, Fraction, int)):
            return self.re == other and self.im.is_zero()
        return NotImplemented

    def conj(self) -> "CQ2":
        return CQ2(self.re, -self.im)

    def norm_sq(self) -> Q2:
        return self.re * self.re + self.im * self.im

    def is_zero(self) -> bool:
        return self.re.is_zero() and self.im.is_zero()

    def __neg__(self) -> "CQ2":
        return CQ2(-self.re, -self.im)

    def __add__(self, other: "CQ2 | Q2 | Fraction | int") -> "CQ2":
        if isinstance(other, CQ2):
            return CQ2(self.re + other.re, self.im + other.im)
        return CQ2(self.re + other, self.im)

    def __sub__(self, other: "CQ2 | Q2 | Fraction | int") -> "CQ2":
        if isinstance(other, CQ2):
            return CQ2(self.re - other.re, self.im - other.im)
        return CQ2(self.re - other, self.im)

    def __mul__(self, other: "CQ2 | Q2 | Fraction | int") -> "CQ2":
        if isinstance(other, CQ2):
            return CQ2(self.re * other.re - self.im * other.im,
                       self.re * other.im + self.im * other.re)
        return CQ2(self.re * other, self.im * other)

    def __truediv__(self, other: "CQ2 | Q2 | Fraction | int") -> "CQ2":
        if isinstance(other, CQ2):
            ns = other.norm_sq()
            if ns.is_zero():
                raise ZeroDivisionError("division by zero in Q(sqrt(2))[i]")
            num = self * other.conj()
            return CQ2(num.re / ns, num.im / ns)
        return CQ2(self.re / other, self.im / other)


CQ2_ZERO = CQ2(Q2_ZERO, Q2_ZERO)
CQ2_ONE = CQ2(Q2_ONE, Q2_ZERO)


# ---------------------------------------------------------------------------
# Strict JSON parsing (rejects floats, NaNs, duplicate keys)
# ---------------------------------------------------------------------------


class VerificationError(ValueError):
    """Raised when a certificate is malformed or fails a mathematical check."""


def _reject_float(token: str) -> None:
    raise VerificationError(f"floating-point literal not allowed in exact certificate: {token!r}")


def _reject_constant(token: str) -> None:
    raise VerificationError(f"non-finite JSON constant not allowed: {token!r}")


def _no_duplicate_keys(pairs: List[Tuple[str, object]]) -> Dict[str, object]:
    out: Dict[str, object] = {}
    for k, v in pairs:
        if k in out:
            raise VerificationError(f"duplicate JSON key: {k!r}")
        out[k] = v
    return out


def load_strict_json(path: str) -> Dict[str, object]:
    with open(path, "r", encoding="utf-8") as fh:
        raw = fh.read()
    try:
        doc = json.loads(
            raw,
            parse_float=_reject_float,
            parse_constant=_reject_constant,
            object_pairs_hook=_no_duplicate_keys,
        )
    except VerificationError:
        raise
    except Exception as exc:
        raise VerificationError(f"invalid JSON: {exc}") from exc
    if not isinstance(doc, dict):
        raise VerificationError("top-level certificate must be a JSON object")
    return doc


def parse_fraction(val: object, label: str) -> Fraction:
    if isinstance(val, bool):
        raise VerificationError(f"{label}: boolean is not a rational number")
    if isinstance(val, int):
        return Fraction(val, 1)
    if isinstance(val, str):
        s = val.strip()
        if not s or "." in s or "e" in s.lower() or "nan" in s.lower() or "inf" in s.lower():
            raise VerificationError(f"{label}: expected exact integer or p/q string, got {val!r}")
        if "/" in s:
            parts = s.split("/")
            if len(parts) != 2:
                raise VerificationError(f"{label}: invalid fraction {val!r}")
            try:
                num = int(parts[0])
                den = int(parts[1])
            except ValueError as exc:
                raise VerificationError(f"{label}: invalid integer in fraction {val!r}") from exc
            if den <= 0:
                raise VerificationError(f"{label}: denominator must be strictly positive, got {val!r}")
            return Fraction(num, den)
        try:
            return Fraction(int(s), 1)
        except ValueError as exc:
            raise VerificationError(f"{label}: invalid integer string {val!r}") from exc
    raise VerificationError(f"{label}: expected int or p/q string, got {type(val).__name__}")


def parse_q2(val: object, label: str) -> Q2:
    if isinstance(val, (int, str)) and not isinstance(val, bool):
        return Q2(parse_fraction(val, label), 0)
    if isinstance(val, list) and len(val) == 2:
        return Q2(parse_fraction(val[0], f"{label}[0]"), parse_fraction(val[1], f"{label}[1]"))
    raise VerificationError(f"{label}: Q(sqrt(2)) element must be rational or [a, b]")


def parse_cq2(val: object, label: str) -> CQ2:
    if isinstance(val, (int, str)) and not isinstance(val, bool):
        return CQ2(Q2(parse_fraction(val, label), 0), Q2_ZERO)
    if isinstance(val, list) and len(val) == 2:
        return CQ2(parse_q2(val[0], f"{label}.re"), parse_q2(val[1], f"{label}.im"))
    if isinstance(val, list) and len(val) == 4:
        return CQ2(
            Q2(parse_fraction(val[0], f"{label}[0]"), parse_fraction(val[1], f"{label}[1]")),
            Q2(parse_fraction(val[2], f"{label}[2]"), parse_fraction(val[3], f"{label}[3]")),
        )
    raise VerificationError(f"{label}: Q(sqrt(2))[i] element must be rational, [re, im], or [a, b, c, d]")


# ---------------------------------------------------------------------------
# Exact PC-14809 Operators: rho_*, rho_*^{T_B}, P_8, tau_0, tau_0^{T_B}
# ---------------------------------------------------------------------------


def build_swap_f8() -> List[List[Fraction]]:
    """Explicitly construct the 64x64 swap operator F_8 on C^8_A (x) C^8_B."""
    F8 = [[Fraction(0) for _ in range(64)] for _ in range(64)]
    for a in range(8):
        for b in range(8):
            row = 8 * a + b
            col = 8 * b + a
            F8[row][col] = Fraction(1)
    return F8


def build_rho_star_and_pt() -> Tuple[List[List[Fraction]], List[List[Fraction]]]:
    """Explicitly construct 64x64 exact rational matrices rho_* and rho_*^{T_B}.

    rho_* = (23 * I_64 - 3 * F_8) / 1448  on  C^8_A (x) C^8_B,
    and rho_*^{T_B} is computed by explicit partial transposition on Bob's subsystem.
    """
    F8 = build_swap_f8()
    c_id = Fraction(23, 1448)
    c_swap = Fraction(-3, 1448)
    rho = [[Fraction(0) for _ in range(64)] for _ in range(64)]
    for r in range(64):
        for c in range(64):
            val = c_swap * F8[r][c]
            if r == c:
                val += c_id
            rho[r][c] = val

    # Explicit partial transpose on Bob (swap b_row <-> b_col)
    rho_tb = [[Fraction(0) for _ in range(64)] for _ in range(64)]
    for a in range(8):
        for b in range(8):
            for ap in range(8):
                for bp in range(8):
                    rho_tb[8 * a + bp][8 * ap + b] = rho[8 * a + b][8 * ap + bp]
    return rho, rho_tb


def apply_p8(Z: Sequence[Sequence[Fraction]]) -> List[List[Fraction]]:
    """Apply the exact linear map P_8(Z) = (23 Tr(Z) I_8 - 3 Z) / 181 on M_8(Q)."""
    if len(Z) != 8 or any(len(row) != 8 for row in Z):
        raise VerificationError("apply_p8: input must be an 8x8 matrix")
    tr_z = sum((Z[i][i] for i in range(8)), Fraction(0))
    c_tr = Fraction(23, 181) * tr_z
    c_z = Fraction(-3, 181)
    out = [[c_z * Z[i][j] + (c_tr if i == j else Fraction(0)) for j in range(8)] for i in range(8)]
    return out


def build_p8_choi() -> List[List[Fraction]]:
    """Explicitly construct the normalized 64x64 Choi matrix C(P_8) = (1/8) sum_{i,j} |i><j| (x) P_8(|i><j|)."""
    choi = [[Fraction(0) for _ in range(64)] for _ in range(64)]
    scale = Fraction(1, 8)
    for i in range(8):
        for j in range(8):
            e_ij = [[Fraction(1) if (r == i and c == j) else Fraction(0) for c in range(8)] for r in range(8)]
            p_eij = apply_p8(e_ij)
            for b in range(8):
                for bp in range(8):
                    val = scale * p_eij[b][bp]
                    if val != 0:
                        choi[8 * i + b][8 * j + bp] = val
    return choi


def build_tau0_and_pt() -> Tuple[List[List[Q2]], List[List[Q2]]]:
    """Build exact 16x16 matrices tau_0 and tau_0^{T_B} on (A_k A_s) : (B_k B_s).

    Basis index on Alice (0..3): 2*a_k + a_s.
    Basis index on Bob   (0..3): 2*b_k + b_s.
    Joint index (0..15): 4 * idx_A + idx_B.
    """
    q0 = Q2(2, -1)  # 2 - sqrt(2)
    one_minus_q0 = Q2(-1, 1)  # sqrt(2) - 1
    c_diag_k = q0 / 8
    c_off_k = q0 / 8
    c_p = one_minus_q0 / 4
    c_h = one_minus_q0 / 4

    I4 = [[Q2_ONE if i == j else Q2_ZERO for j in range(4)] for i in range(4)]
    P = [[Q2_ZERO for _ in range(4)] for _ in range(4)]
    P[0][0] = Q2_ONE
    P[3][3] = Q2_ONE

    V = [[Q2_ZERO for _ in range(4)] for _ in range(4)]
    V[0][0] = Q2_ONE
    V[1][2] = Q2_ONE
    V[2][1] = Q2_ONE
    V[3][3] = -Q2_ONE

    H = [[Q2_ZERO for _ in range(4)] for _ in range(4)]
    H[0][0] = Q2_INV_SQRT2
    H[0][3] = Q2_INV_SQRT2
    H[3][0] = Q2_INV_SQRT2
    H[3][3] = -Q2_INV_SQRT2

    terms = [
        (0, 0, 0, 0, c_diag_k, I4),
        (1, 1, 1, 1, c_diag_k, I4),
        (0, 0, 1, 1, c_off_k, V),
        (1, 1, 0, 0, c_off_k, V),
        (0, 1, 0, 1, c_p, P),
        (1, 0, 1, 0, c_p, P),
        (0, 1, 1, 0, c_h, H),
        (1, 0, 0, 1, c_h, H),
    ]

    tau = [[Q2_ZERO for _ in range(16)] for _ in range(16)]
    for ak, bk, akp, bkp, coeff, sop in terms:
        for as_ in range(2):
            for bs in range(2):
                s_row = 2 * as_ + bs
                for asp in range(2):
                    for bsp in range(2):
                        s_col = 2 * asp + bsp
                        val = coeff * sop[s_row][s_col]
                        if val.is_zero():
                            continue
                        a_row = 2 * ak + as_
                        b_row = 2 * bk + bs
                        a_col = 2 * akp + asp
                        b_col = 2 * bkp + bsp
                        tau[4 * a_row + b_row][4 * a_col + b_col] = (
                            tau[4 * a_row + b_row][4 * a_col + b_col] + val
                        )

    # Explicit partial transpose on Bob (swap b_row <-> b_col)
    tau_tb = [[Q2_ZERO for _ in range(16)] for _ in range(16)]
    for a in range(4):
        for b in range(4):
            for ap in range(4):
                for bp in range(4):
                    tau_tb[4 * a + bp][4 * ap + b] = tau[4 * a + b][4 * ap + bp]

    return tau, tau_tb


def check_real_sym_psd_exact(mat: Sequence[Sequence[Fraction]], label: str) -> Tuple[int, List[Fraction]]:
    """Exact pivoted LDL^T check for real symmetric PSD matrix over Q."""
    n = len(mat)
    if any(len(row) != n for row in mat):
        raise VerificationError(f"{label}: matrix is not square")
    A = [[mat[i][j] for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                raise VerificationError(f"{label}: not symmetric at ({i},{j})")

    pivots: List[Fraction] = []
    active = list(range(n))
    for step in range(n):
        best = None
        for idx in active:
            d = A[idx][idx]
            if d < 0:
                raise VerificationError(f"{label}: strictly negative pivot {d} at step {step}")
            if d > 0 and best is None:
                best = idx
        if best is None:
            for i in active:
                for j in active:
                    if A[i][j] != 0:
                        raise VerificationError(
                            f"{label}: zero diagonal with nonzero off-diagonal at ({i},{j}); indefinite"
                        )
            break
        piv = A[best][best]
        pivots.append(piv)
        active.remove(best)
        for i in active:
            a_ib = A[i][best]
            if a_ib == 0:
                continue
            factor = a_ib / piv
            for j in active:
                a_bj = A[best][j]
                if a_bj != 0:
                    A[i][j] -= factor * a_bj
    return len(pivots), pivots


def check_hermitian_psd_q2(mat: Sequence[Sequence[CQ2]], label: str) -> Tuple[int, List[Q2]]:
    """Exact pivoted LDL^dag check for Hermitian PSD over Q(sqrt(2))[i].

    Returns (rank, positive_pivots). Raises VerificationError if not Hermitian
    or if any diagonal pivot or remaining off-diagonal violates PSD.
    """
    n = len(mat)
    if any(len(row) != n for row in mat):
        raise VerificationError(f"{label}: matrix is not square")
    A = [[mat[i][j] for j in range(n)] for i in range(n)]
    for i in range(n):
        if not A[i][i].im.is_zero():
            raise VerificationError(f"{label}: diagonal entry ({i},{i}) has nonzero imaginary part")
        for j in range(i + 1, n):
            if A[i][j] != A[j][i].conj():
                raise VerificationError(f"{label}: not Hermitian at ({i},{j})")

    pivots: List[Q2] = []
    active = list(range(n))
    for step in range(n):
        best = None
        for idx in active:
            d = A[idx][idx].re
            s = d.sign()
            if s < 0:
                raise VerificationError(f"{label}: strictly negative pivot {d} at step {step}")
            if s > 0 and best is None:
                best = idx
        if best is None:
            for i in active:
                for j in active:
                    if not A[i][j].is_zero():
                        raise VerificationError(
                            f"{label}: zero diagonal with nonzero off-diagonal at ({i},{j}); indefinite"
                        )
            break
        piv = A[best][best].re
        pivots.append(piv)
        active.remove(best)
        for i in active:
            a_ib = A[i][best]
            if a_ib.is_zero():
                continue
            factor = a_ib / piv
            for j in active:
                a_bj = A[best][j]
                if not a_bj.is_zero():
                    A[i][j] = A[i][j] - factor * a_bj
    return len(pivots), pivots


def _mat_mul_q(A: Sequence[Sequence[Fraction]], B: Sequence[Sequence[Fraction]]) -> List[List[Fraction]]:
    n = len(A)
    out = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for k in range(n):
            a_ik = A[i][k]
            if a_ik == 0:
                continue
            row_b = B[k]
            row_o = out[i]
            for j in range(n):
                b_kj = row_b[j]
                if b_kj != 0:
                    row_o[j] += a_ik * b_kj
    return out


def _mat_shift_q(A: Sequence[Sequence[Fraction]], shift: Fraction, scale: Fraction = Fraction(1)) -> List[List[Fraction]]:
    n = len(A)
    return [
        [scale * A[i][j] + (shift if i == j else Fraction(0)) for j in range(n)]
        for i in range(n)
    ]


def apply_shield_unitary(
    tau_tb: Sequence[Sequence[Q2]],
    u_a: Optional[Sequence[Sequence[CQ2]]],
    u_b: Optional[Sequence[Sequence[CQ2]]],
) -> List[List[CQ2]]:
    """Transform tau_0^{T_B} by local unitaries (U_A (x) U_B^*) on C^4_A (x) C^4_B.

    Under rho -> (U_A (x) U_B) rho (U_A (x) U_B)^dag, the partial transpose
    transforms as rho^{T_B} -> (U_A (x) U_B^*) rho^{T_B} (U_A (x) U_B^*)^dag.
    """
    I4 = [[CQ2_ONE if i == j else CQ2_ZERO for j in range(4)] for i in range(4)]
    UA = I4 if u_a is None else [list(row) for row in u_a]
    UB = I4 if u_b is None else [list(row) for row in u_b]
    for name, U in (("U_A", UA), ("U_B", UB)):
        if len(U) != 4 or any(len(r) != 4 for r in U):
            raise VerificationError(f"{name}: local unitary must be 4x4")
        for i in range(4):
            for j in range(4):
                acc = CQ2_ZERO
                for k in range(4):
                    acc = acc + U[k][i].conj() * U[k][j]
                expected = CQ2_ONE if i == j else CQ2_ZERO
                if acc != expected:
                    raise VerificationError(f"{name}: failed exact unitarity U^dag U = I at ({i},{j})")

    W = [[CQ2_ZERO for _ in range(16)] for _ in range(16)]
    for ia in range(4):
        for ib in range(4):
            r = 4 * ia + ib
            for ja in range(4):
                for jb in range(4):
                    c = 4 * ja + jb
                    W[r][c] = UA[ia][ja] * UB[ib][jb].conj()

    tmp = [[CQ2_ZERO for _ in range(16)] for _ in range(16)]
    for i in range(16):
        for k in range(16):
            w_ik = W[i][k]
            if w_ik.is_zero():
                continue
            for j in range(16):
                t_kj = tau_tb[k][j]
                if not t_kj.is_zero():
                    tmp[i][j] = tmp[i][j] + w_ik * t_kj
    out = [[CQ2_ZERO for _ in range(16)] for _ in range(16)]
    for i in range(16):
        for j in range(16):
            acc = CQ2_ZERO
            for k in range(16):
                if not tmp[i][k].is_zero() and not W[j][k].is_zero():
                    acc = acc + tmp[i][k] * W[j][k].conj()
            out[i][j] = acc
    return out


# ---------------------------------------------------------------------------
# Factorized exact evaluation of <v | (Omega^{T_B})^{x n} | v>
# ---------------------------------------------------------------------------


def _werner_pt_entry(
    w_a1: int, w_b1: int, w_a2: int, w_b2: int,
    c_id: Fraction, c_swap: Fraction,
) -> Fraction:
    """Exact entry <(w_a1, w_b1) | (c_id * I_64 + c_swap * F_8^{T_B}) | (w_a2, w_b2)>.

    Since F_8^{T_B} = sum_{i,j} |i,i><j,j|, its entry is 1 iff w_a1 == w_b1 and w_a2 == w_b2.
    """
    val = Fraction(0)
    if w_a1 == w_a2 and w_b1 == w_b2:
        val += c_id
    if w_a1 == w_b1 and w_a2 == w_b2:
        val += c_swap
    return val


def parse_sparse_vector(
    raw: object, n_copies: int, label: str
) -> Dict[Tuple[int, ...], CQ2]:
    """Parse sparse vector on (C^32)^{x n}.

    Accepted format:
      list of {"idx": [i_0, ..., i_{n-1}], "amp": <CQ2>}
    where each i_k in 0..31 encodes 4*w_k + t_k with w_k in 0..7 (Werner C^8)
    and t_k in 0..3 (Hadamard key-shield C^4).
    """
    if not isinstance(raw, list):
        raise VerificationError(f"{label}: expected list of sparse entries")
    if len(raw) > 5000:
        raise VerificationError(f"{label}: too many sparse entries ({len(raw)} > 5000)")
    vec: Dict[Tuple[int, ...], CQ2] = {}
    for pos, entry in enumerate(raw):
        if not isinstance(entry, dict) or set(entry.keys()) != {"idx", "amp"}:
            raise VerificationError(f"{label}[{pos}]: entry must have exact keys 'idx' and 'amp'")
        idx_raw = entry["idx"]
        if not isinstance(idx_raw, list) or len(idx_raw) != n_copies:
            raise VerificationError(f"{label}[{pos}].idx: expected list of length {n_copies}")
        idx_tuple: List[int] = []
        for k, x in enumerate(idx_raw):
            if isinstance(x, bool) or not isinstance(x, int) or not (0 <= x < 32):
                raise VerificationError(f"{label}[{pos}].idx[{k}]: must be int in 0..31")
            idx_tuple.append(x)
        key = tuple(idx_tuple)
        if key in vec:
            raise VerificationError(f"{label}[{pos}]: duplicate basis index {list(key)}")
        amp = parse_cq2(entry["amp"], f"{label}[{pos}].amp")
        if not amp.is_zero():
            vec[key] = amp
    return vec


def _vec_inner(u: Dict[Tuple[int, ...], CQ2], v: Dict[Tuple[int, ...], CQ2]) -> CQ2:
    acc = CQ2_ZERO
    for key, val_u in u.items():
        val_v = v.get(key)
        if val_v is not None:
            acc = acc + val_u.conj() * val_v
    return acc


def evaluate_schmidt_rank_2_expectation(
    a_vecs: Sequence[Dict[Tuple[int, ...], CQ2]],
    b_vecs: Sequence[Dict[Tuple[int, ...], CQ2]],
    n_copies: int,
    tau_tb_mat: Sequence[Sequence[CQ2]],
    c_id: Fraction,
    c_swap: Fraction,
) -> Tuple[Q2, Q2]:
    """Compute exact (<v | (Omega^{T_B})^{x n} | v>, <v | v>) for |v> = sum_r |a_r> (x) |b_r>.

    Strictly enforces len(a_vecs) == len(b_vecs) in {1, 2} (Schmidt rank <= 2).
    """
    r_count = len(a_vecs)
    if r_count not in (1, 2) or len(b_vecs) != r_count:
        raise VerificationError("Schmidt-rank-<=2 witness must have 1 or 2 product terms")

    norm_c = CQ2_ZERO
    for r in range(r_count):
        for s in range(r_count):
            norm_c = norm_c + _vec_inner(a_vecs[r], a_vecs[s]) * _vec_inner(b_vecs[r], b_vecs[s])
    if not norm_c.im.is_zero():
        raise VerificationError("internal error: vector norm squared has nonzero imaginary part")
    norm_sq = norm_c.re
    if not norm_sq.is_positive():
        raise VerificationError("witness vector |v> has zero norm")

    v_terms: Dict[Tuple[Tuple[int, ...], Tuple[int, ...]], CQ2] = {}
    for r in range(r_count):
        for idx_a, amp_a in a_vecs[r].items():
            for idx_b, amp_b in b_vecs[r].items():
                key = (idx_a, idx_b)
                prev = v_terms.get(key, CQ2_ZERO)
                nxt = prev + amp_a * amp_b
                if nxt.is_zero():
                    v_terms.pop(key, None)
                else:
                    v_terms[key] = nxt

    if not v_terms:
        raise VerificationError("witness vector |v> cancels identically to zero")

    items = list(v_terms.items())
    exp_c = CQ2_ZERO
    for (a1, b1), c1 in items:
        c1_conj = c1.conj()
        for (a2, b2), c2 in items:
            prod = CQ2_ONE
            zero_flag = False
            for k in range(n_copies):
                wa1, ta1 = divmod(a1[k], 4)
                wb1, tb1 = divmod(b1[k], 4)
                wa2, ta2 = divmod(a2[k], 4)
                wb2, tb2 = divmod(b2[k], 4)
                w_val = _werner_pt_entry(wa1, wb1, wa2, wb2, c_id, c_swap)
                if w_val == 0:
                    zero_flag = True
                    break
                t_val = tau_tb_mat[4 * ta1 + tb1][4 * ta2 + tb2]
                if t_val.is_zero():
                    zero_flag = True
                    break
                prod = prod * (t_val * w_val)
            if not zero_flag:
                exp_c = exp_c + c1_conj * prod * c2

    if not exp_c.im.is_zero():
        raise VerificationError(f"expectation value not real (im={exp_c.im}); non-Hermitian artifact")
    return exp_c.re, norm_sq


# ---------------------------------------------------------------------------
# Internal Self-Check & Positive-Control Calibration (Invoked ONLY by replay.py)
# ---------------------------------------------------------------------------


def run_self_check() -> Dict[str, object]:
    """Explicitly construct and verify rho_*, rho_*^{T_B}, P_8, tau_0, and tau_0^{T_B}.

    Returns verdict "SELF_CHECK_OK" (NEVER "PASS") and pc_14809_claim=False.
    """
    # --- A. Explicitly construct 64x64 F_8, rho_*, rho_*^{T_B} ---
    F8 = build_swap_f8()
    F8_sq = _mat_mul_q(F8, F8)
    for i in range(64):
        for j in range(64):
            if F8[i][j] != F8[j][i]:
                raise VerificationError(f"F_8 not symmetric at ({i},{j})")
            expected_id = Fraction(1) if i == j else Fraction(0)
            if F8_sq[i][j] != expected_id:
                raise VerificationError(f"F_8^2 != I_64 at ({i},{j})")

    rho_star, rho_star_tb = build_rho_star_and_pt()

    # Exact trace & marginal Tr_B(rho_*) = I_8 / 8
    tr_rho = sum((rho_star[i][i] for i in range(64)), Fraction(0))
    tr_rho_tb = sum((rho_star_tb[i][i] for i in range(64)), Fraction(0))
    if tr_rho != 1 or tr_rho_tb != 1:
        raise VerificationError(f"rho_* trace check failed: Tr(rho_*)={tr_rho}, Tr(rho_*^TB)={tr_rho_tb}")
    for a in range(8):
        for ap in range(8):
            acc = sum((rho_star[8 * a + b][8 * ap + b] for b in range(8)), Fraction(0))
            expected = Fraction(1, 8) if a == ap else Fraction(0)
            if acc != expected:
                raise VerificationError(f"Tr_B(rho_*) != I_8/8 at ({a},{ap})")

    # Exact PSD & spectral bounds for 64x64 rho_* via pivoted LDL^T + explicit minimal polynomial
    rank_rho, _ = check_real_sym_psd_exact(rho_star, "rho_*")
    eig_sym = Fraction(20, 1448)
    eig_antisym = Fraction(26, 1448)
    rho_minus_lo = _mat_shift_q(rho_star, -eig_sym)
    hi_minus_rho = _mat_shift_q(rho_star, eig_antisym, scale=Fraction(-1))
    rank_rho_above_lo, _ = check_real_sym_psd_exact(rho_minus_lo, "rho_* - (20/1448)I_64")
    rank_rho_below_hi, _ = check_real_sym_psd_exact(hi_minus_rho, "(26/1448)I_64 - rho_*")
    if rank_rho != 64 or rank_rho_above_lo != 28 or rank_rho_below_hi != 36:
        raise VerificationError(
            f"unexpected rho_* spectral ranks: full={rank_rho}, above_20/1448={rank_rho_above_lo}, "
            f"below_26/1448={rank_rho_below_hi}"
        )
    minpoly_rho = _mat_mul_q(rho_minus_lo, _mat_shift_q(rho_star, -eig_antisym))
    if any(minpoly_rho[i][j] != 0 for i in range(64) for j in range(64)):
        raise VerificationError("rho_* failed exact minimal polynomial (rho_* - 20/1448)(rho_* - 26/1448) = 0")

    # Verify explicit 64x64 rho_*^{T_B} matches factorized _werner_pt_entry identically
    for a in range(8):
        for b in range(8):
            r = 8 * a + b
            for ap in range(8):
                for bp in range(8):
                    c = 8 * ap + bp
                    f_val = _werner_pt_entry(a, b, ap, bp, Fraction(23, 1448), Fraction(-3, 1448))
                    if rho_star_tb[r][c] != f_val:
                        raise VerificationError(
                            f"rho_*^{{T_B}} disagrees with _werner_pt_entry at ({r},{c})"
                        )

    # Exact eigenvector check on |Phi_8~> = sum_{i=0}^7 |i,i>
    eig_phi8 = Fraction(-1, 1448)
    eig_perp = Fraction(23, 1448)
    phi8 = [Fraction(1) if (idx // 8 == idx % 8) else Fraction(0) for idx in range(64)]
    for i in range(64):
        mv = sum((rho_star_tb[i][j] * phi8[j] for j in range(64)), Fraction(0))
        if mv != eig_phi8 * phi8[i]:
            raise VerificationError(f"rho_*^{{T_B}} |Phi_8> != (-1/1448)|Phi_8> at index {i}")

    # Exact spectrum of 64x64 rho_*^{T_B} via minimal polynomial + exact pivoted LDL^T
    tb_plus_1 = _mat_shift_q(rho_star_tb, -eig_phi8)   # rho_*^{T_B} + (1/1448) I_64 >= 0, rank 63
    tb_below_23 = _mat_shift_q(rho_star_tb, eig_perp, scale=Fraction(-1))  # (23/1448) I_64 - rho_*^{T_B} >= 0, rank 1
    rank_tb_above_min, _ = check_real_sym_psd_exact(tb_plus_1, "rho_*^{T_B} + (1/1448)I_64")
    rank_tb_below_max, _ = check_real_sym_psd_exact(tb_below_23, "(23/1448)I_64 - rho_*^{T_B}")
    if rank_tb_above_min != 63 or rank_tb_below_max != 1:
        raise VerificationError(
            f"unexpected rho_*^{{T_B}} spectral ranks: above_min={rank_tb_above_min}, below_max={rank_tb_below_max}"
        )
    minpoly_tb = _mat_mul_q(tb_plus_1, _mat_shift_q(rho_star_tb, -eig_perp))
    if any(minpoly_tb[i][j] != 0 for i in range(64) for j in range(64)):
        raise VerificationError("rho_*^{T_B} failed exact minimal polynomial (x + 1/1448)(x - 23/1448) = 0")

    # --- B. Explicitly construct P_8, verify unital/TP, Choi C(P_8) == rho_*^{T_B}, and 2-positivity on |Phi_2> ---
    I8 = [[Fraction(1) if i == j else Fraction(0) for j in range(8)] for i in range(8)]
    if apply_p8(I8) != I8:
        raise VerificationError("P_8(I_8) != I_8 (not unital)")
    for i in range(8):
        for j in range(8):
            e_ij = [[Fraction(1) if (r == i and c == j) else Fraction(0) for c in range(8)] for r in range(8)]
            p_eij = apply_p8(e_ij)
            tr_p = sum((p_eij[k][k] for k in range(8)), Fraction(0))
            expected_tr = Fraction(1) if i == j else Fraction(0)
            if tr_p != expected_tr:
                raise VerificationError(f"P_8 not trace-preserving on E_{{{i},{j}}}")

    choi_p8 = build_p8_choi()
    for i in range(64):
        for j in range(64):
            if choi_p8[i][j] != rho_star_tb[i][j]:
                raise VerificationError(f"C(P_8) != rho_*^{{T_B}} at ({i},{j})")

    # Verify (I_2 (x) P_8)(|Phi_2~><Phi_2~|) >= 0 explicitly on 16x16
    p8_phi2 = [[Fraction(0) for _ in range(16)] for _ in range(16)]
    for i in range(2):
        for j in range(2):
            e_ij = [[Fraction(1) if (r == i and c == j) else Fraction(0) for c in range(8)] for r in range(8)]
            p_eij = apply_p8(e_ij)
            for b in range(8):
                for bp in range(8):
                    p8_phi2[8 * i + b][8 * j + bp] = p_eij[b][bp]
    rank_p8_phi2, _ = check_real_sym_psd_exact(p8_phi2, "(I_2 x P_8)(|Phi_2><Phi_2|)")

    # --- C. Explicitly construct 16x16 tau_0 and tau_0^{T_B} in Q(sqrt(2)) ---
    tau, tau_tb = build_tau0_and_pt()
    tr_tau = Q2_ZERO
    tr_tau_tb = Q2_ZERO
    for i in range(16):
        tr_tau = tr_tau + tau[i][i]
        tr_tau_tb = tr_tau_tb + tau_tb[i][i]
    if tr_tau != Q2_ONE or tr_tau_tb != Q2_ONE:
        raise VerificationError("tau_0 trace check failed")

    for a in range(4):
        for ap in range(4):
            acc = Q2_ZERO
            for b in range(4):
                acc = acc + tau[4 * a + b][4 * ap + b]
            expected = Q2(Fraction(1, 4), 0) if a == ap else Q2_ZERO
            if acc != expected:
                raise VerificationError(f"Tr_B(tau_0) != I_4/4 at ({a},{ap})")

    tau_c = [[CQ2(tau[i][j], Q2_ZERO) for j in range(16)] for i in range(16)]
    tau_tb_c = [[CQ2(tau_tb[i][j], Q2_ZERO) for j in range(16)] for i in range(16)]
    rank_tau, _ = check_hermitian_psd_q2(tau_c, "tau_0")
    rank_tau_tb, _ = check_hermitian_psd_q2(tau_tb_c, "tau_0^{T_B}")

    return {
        "problem": "PC-14809",
        "mode": "self_check",
        "verdict": "SELF_CHECK_OK",
        "pc_14809_claim": False,
        "f8_involution_verified": True,
        "rho_star_explicit_64x64_verified": True,
        "rho_star_trace": str(tr_rho),
        "rho_star_marginal_is_maximally_mixed": True,
        "rho_star_exact_psd": True,
        "rho_star_rank": rank_rho,
        "rho_star_eigenvalues": [str(eig_sym), str(eig_antisym)],
        "rho_star_multiplicities": [rank_rho_below_hi, rank_rho_above_lo],
        "rho_star_pt_explicit_64x64_verified": True,
        "rho_star_pt_matches_factorized_evaluator": True,
        "rho_star_pt_phi8_eigenvector_verified": True,
        "rho_star_pt_min_eigenvalue": str(eig_phi8),
        "rho_star_pt_min_multiplicity": rank_tb_below_max,
        "rho_star_pt_other_eigenvalue": str(eig_perp),
        "rho_star_pt_other_multiplicity": rank_tb_above_min,
        "p8_unital_and_trace_preserving": True,
        "p8_explicit_choi_equals_rho_star_pt": True,
        "p8_phi2_psd_rank": rank_p8_phi2,
        "tau0_trace": "1",
        "tau0_marginal_is_maximally_mixed": True,
        "tau0_exact_psd": True,
        "tau0_rank": rank_tau,
        "tau0_pt_exact_psd": True,
        "tau0_pt_rank": rank_tau_tb,
    }


def _evaluate_witness_doc(
    doc: Dict[str, object],
    c_id: Fraction,
    c_swap: Fraction,
    allow_control_key: bool,
) -> Tuple[int, int, Q2, Q2]:
    allowed = {"mode", "n_copies", "terms", "shield_unitary_A", "shield_unitary_B"}
    if allow_control_key:
        allowed.add("control_target")
    extra = set(doc.keys()) - allowed
    if extra:
        raise VerificationError(f"distillability_witness: unexpected keys {sorted(extra)}")
    n_copies = doc.get("n_copies")
    if isinstance(n_copies, bool) or not isinstance(n_copies, int) or n_copies < 1 or n_copies > 16:
        raise VerificationError("n_copies must be an integer in 1..16")

    terms = doc.get("terms")
    if not isinstance(terms, list) or len(terms) not in (1, 2):
        raise VerificationError("terms must be a list of 1 or 2 Schmidt terms {a, b}")

    a_vecs = []
    b_vecs = []
    for idx, t in enumerate(terms):
        if not isinstance(t, dict) or set(t.keys()) != {"a", "b"}:
            raise VerificationError(f"terms[{idx}] must have exact keys 'a' and 'b'")
        a_vecs.append(parse_sparse_vector(t["a"], n_copies, f"terms[{idx}].a"))
        b_vecs.append(parse_sparse_vector(t["b"], n_copies, f"terms[{idx}].b"))

    _, tau_tb = build_tau0_and_pt()
    u_a_raw = doc.get("shield_unitary_A")
    u_b_raw = doc.get("shield_unitary_B")
    u_a = None if u_a_raw is None else [[parse_cq2(c, f"U_A[{i}][{j}]") for j, c in enumerate(row)] for i, row in enumerate(u_a_raw)]
    u_b = None if u_b_raw is None else [[parse_cq2(c, f"U_B[{i}][{j}]") for j, c in enumerate(row)] for i, row in enumerate(u_b_raw)]
    tau_tb_c = apply_shield_unitary(tau_tb, u_a, u_b)

    exp_val, norm_sq = evaluate_schmidt_rank_2_expectation(
        a_vecs, b_vecs, n_copies, tau_tb_c, c_id, c_swap
    )
    if not exp_val.is_negative():
        ratio = exp_val / norm_sq
        raise VerificationError(
            f"witness failed strict negativity: <v|(Omega^TB)^n|v> = {exp_val} >= 0 "
            f"(normalized approx {ratio.to_approx_float():.12g})"
        )
    return n_copies, len(terms), exp_val, norm_sq


def verify_control_witness(doc: Dict[str, object]) -> Dict[str, object]:
    """Internal positive-control calibration helper (invoked ONLY by replay.py).

    Tests the witness evaluator on the known 1-distillable Werner control state
    W_8(-1/2) (x) tau_0. Returns verdict "CONTROL_VERIFIED" (NEVER "PASS") and
    pc_14809_claim=False.
    """
    if doc.get("mode") != "distillability_witness":
        raise VerificationError("control witness must have mode 'distillability_witness'")
    control = doc.get("control_target")
    if control != "werner_distillable_f_neg_half":
        raise VerificationError(f"unknown control_target {control!r}")
    # W_8(-1/2) = (17 I_64 - 10 F_8) / 1008
    n_copies, sr_bound, exp_val, norm_sq = _evaluate_witness_doc(
        doc, Fraction(17, 1008), Fraction(-10, 1008), allow_control_key=True
    )
    ratio = exp_val / norm_sq
    return {
        "problem": "PC-14809",
        "mode": "control_calibration",
        "verdict": "CONTROL_VERIFIED",
        "pc_14809_claim": False,
        "control_target": control,
        "n_copies": n_copies,
        "schmidt_rank_upper_bound": sr_bound,
        "exact_expectation_Q2": exp_val.to_json(),
        "exact_norm_sq_Q2": norm_sq.to_json(),
        "normalized_expectation_approx": ratio.to_approx_float(),
        "strictly_negative": True,
    }


# ---------------------------------------------------------------------------
# Public Certificate Verifier (Strictly Targets PC-14809 State Omega)
# ---------------------------------------------------------------------------


def verify_distillability_witness(doc: Dict[str, object]) -> Dict[str, object]:
    """Verify a genuine Schmidt-rank-<=2 distillability witness on Omega = rho_* (x) tau_0.

    Returns verdict "PASS" strictly iff <v | (Omega^{T_B})^{x n} | v> < 0.
    """
    if "control_target" in doc:
        raise VerificationError(
            "control_target is not accepted by verify.py; PASS is reserved strictly "
            "for genuine witnesses on Omega = rho_* (x) tau_0 (use replay.py for calibration controls)"
        )
    n_copies, sr_bound, exp_val, norm_sq = _evaluate_witness_doc(
        doc, Fraction(23, 1448), Fraction(-3, 1448), allow_control_key=False
    )
    ratio = exp_val / norm_sq
    return {
        "problem": "PC-14809",
        "mode": "distillability_witness",
        "verdict": "PASS",
        "pc_14809_claim": True,
        "n_copies": n_copies,
        "schmidt_rank_upper_bound": sr_bound,
        "exact_expectation_Q2": exp_val.to_json(),
        "exact_norm_sq_Q2": norm_sq.to_json(),
        "normalized_expectation_approx": ratio.to_approx_float(),
        "strictly_negative": True,
    }


def verify_certificate(path: str) -> Dict[str, object]:
    """Verify a PC-14809 certificate JSON file.

    Strictly accepts only `mode: "distillability_witness"` targeting Omega itself.
    """
    doc = load_strict_json(path)
    mode = doc.get("mode")
    if mode == "distillability_witness":
        return verify_distillability_witness(doc)
    raise VerificationError(
        f"unsupported certificate mode {mode!r}: verify.py strictly accepts "
        "'distillability_witness' targeting Omega = rho_* (x) tau_0"
    )


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description=(
            "Exact Q(sqrt(2))[i] distillability-witness verifier for Physics Commons PC-14809. "
            "Exits 0 with verdict PASS strictly for a genuine negative witness on Omega."
        )
    )
    ap.add_argument("certificate", help="Path to JSON certificate file")
    args = ap.parse_args(argv)
    try:
        result = verify_certificate(args.certificate)
    except VerificationError as err:
        print(json.dumps({
            "problem": "PC-14809",
            "verdict": "FAIL",
            "pc_14809_claim": False,
            "error": str(err),
        }, sort_keys=True))
        return 1
    print(json.dumps(result, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
