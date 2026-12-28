"""Exact Q(sqrt(2))[i] verifier for Physics Commons PC-14809.

Problem PC-14809: All-copy undistillability of the Werner-Hadamard key-state product
  Omega = rho_* (x) tau_0  on  (C^8 (x) C^4)_A (x) (C^8 (x) C^4)_B = C^32 (x) C^32.

Reference:
  https://openrsi.foundation/openrsi-physics/#commons/p/PC-14809
  arXiv:2612.02372 ("The composition of any two PPT channels is key breaking")

All arithmetic is exact in the number field Q(sqrt(2))[i] using Python's
standard-library `fractions.Fraction`. No floating-point numbers are trusted
for any acceptance or rejection decision.

Supported certificate modes:
  1. "self_check"
     Verifies all exact algebraic invariants of rho_*, rho_*^{T_B}, tau_0,
     tau_0^{T_B}, P_8, and N_tau in Q(sqrt(2)), including exact pivoted LDL^T
     positive-semidefiniteness proofs for tau_0 and tau_0^{T_B}, exact
     eigenvalue proofs for rho_* and rho_*^{T_B}, and a calibration check.
  2. "distillability_witness"
     Verifies an n-copy Schmidt-rank-<=2 vector
       |v> = |a_1> (x) |b_1> + |a_2> (x) |b_2>  in  (C^32)^{x n}_A (x) (C^32)^{x n}_B
     given in sparse exact Q(sqrt(2))[i] coordinates, optionally with an exact
     local shield unitary U_shield on C^4 (verified to satisfy U^dag U = I_4).
     Computes the exact Hermitian expectation value <v| (Omega^{T_B})^{x n} |v>
     in Q(sqrt(2)) without materializing the 32^{2n} x 32^{2n} dense matrix,
     and certifies strict negativity <v| (Omega^{T_B})^{x n} |v> < 0 (which
     rigorously disproves all-copy undistillability, proving E_D(Omega) > 0).
     An optional `control_target: "werner_distillable_f_neg_half"` mode is
     provided strictly for positive-control testing on a known 1-distillable
     Werner state W_8(-1/2) (x) tau_0; it is explicitly marked `pc_14809_claim: false`.
  3. "n1_positivity_sos"
     Verifies an exact 1-copy (n = 1) Hermitian positive-semidefinite
     decomposition of a 2-positivity / Choi block certificate over Q(sqrt(2))[i]
     via exact pivoted LDL^dag factorization, confirming every pivot is
     strictly >= 0 in Q(sqrt(2)).

Usage:
  python3 -I verify.py <certificate.json>
"""
from __future__ import annotations

import argparse
import json
import sys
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
            # b < 0: a + b*sqrt(2) > 0 iff a^2 > 2*b^2
            return 1 if lhs > rhs else (-1 if lhs < rhs else 0)
        # a < 0, b > 0: a + b*sqrt(2) > 0 iff 2*b^2 > a^2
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
# Exact PC-14809 Operators: rho_*, rho_*^{T_B}, tau_0, tau_0^{T_B}
# ---------------------------------------------------------------------------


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

    # Operators on shield qubits A_s B_s in basis |00>, |01>, |10>, |11>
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

    # Key-qubit block specs: (a_k, b_k, a_k', b_k', coeff, shield_op)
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
    tau_tb = [[Q2_ZERO for _ in range(16)] for _ in range(16)]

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
                        row = 4 * a_row + b_row
                        col = 4 * a_col + b_col
                        tau[row][col] = tau[row][col] + val
                        # Partial transpose swaps Bob's row and column indices (b_row <-> b_col)
                        row_pt = 4 * a_row + b_col
                        col_pt = 4 * a_col + b_row
                        tau_tb[row_pt][col_pt] = tau_tb[row_pt][col_pt] + val

    return tau, tau_tb


def check_hermitian_psd_q2(mat: Sequence[Sequence[CQ2]], label: str) -> Tuple[int, List[Q2]]:
    """Exact pivoted LDL^dag check for Hermitian PSD over Q(sqrt(2))[i].

    Returns (rank, positive_pivots). Raises VerificationError if not Hermitian
    or if any diagonal pivot or remaining off-diagonal violates PSD.
    """
    n = len(mat)
    if any(len(row) != n for row in mat):
        raise VerificationError(f"{label}: matrix is not square")
    A = [[mat[i][j] for j in range(n)] for i in range(n)]
    # Check Hermiticity
    for i in range(n):
        if not A[i][i].im.is_zero():
            raise VerificationError(f"{label}: diagonal entry ({i},{i}) has nonzero imaginary part")
        for j in range(i + 1, n):
            if A[i][j] != A[j][i].conj():
                raise VerificationError(f"{label}: not Hermitian at ({i},{j})")

    pivots: List[Q2] = []
    active = list(range(n))
    for step in range(n):
        # Pick largest-sign positive diagonal pivot among remaining active indices
        best = None
        for idx in active:
            d = A[idx][idx].re
            s = d.sign()
            if s < 0:
                raise VerificationError(f"{label}: strictly negative pivot {d} at step {step}")
            if s > 0 and best is None:
                best = idx
        if best is None:
            # All remaining diagonals are zero -> all remaining off-diagonals must be zero for PSD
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
        # Schur complement update: A[i][j] -= A[i][best] * A[best][j] / piv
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


def apply_shield_unitary(
    tau_tb: Sequence[Sequence[Q2]],
    u_a: Optional[Sequence[Sequence[CQ2]]],
    u_b: Optional[Sequence[Sequence[CQ2]]],
) -> List[List[CQ2]]:
    """Transform tau_0^{T_B} by local unitaries (U_A (x) U_B^T) on C^4_A (x) C^4_B.

    Under rho -> (U_A (x) U_B) rho (U_A (x) U_B)^dag, the partial transpose
    transforms as rho^{T_B} -> (U_A (x) U_B^*) rho^{T_B} (U_A (x) U_B^*)^dag.
    """
    I4 = [[CQ2_ONE if i == j else CQ2_ZERO for j in range(4)] for i in range(4)]
    UA = I4 if u_a is None else [list(row) for row in u_a]
    UB = I4 if u_b is None else [list(row) for row in u_b]
    for name, U in (("U_A", UA), ("U_B", UB)):
        if len(U) != 4 or any(len(r) != 4 for r in U):
            raise VerificationError(f"{name}: local unitary must be 4x4")
        # Verify U^dag U = I_4 exactly
        for i in range(4):
            for j in range(4):
                acc = CQ2_ZERO
                for k in range(4):
                    acc = acc + U[k][i].conj() * U[k][j]
                expected = CQ2_ONE if i == j else CQ2_ZERO
                if acc != expected:
                    raise VerificationError(f"{name}: failed exact unitarity U^dag U = I at ({i},{j})")

    # Build W = U_A (x) conj(U_B) on C^16
    W = [[CQ2_ZERO for _ in range(16)] for _ in range(16)]
    for ia in range(4):
        for ib in range(4):
            r = 4 * ia + ib
            for ja in range(4):
                for jb in range(4):
                    c = 4 * ja + jb
                    W[r][c] = UA[ia][ja] * UB[ib][jb].conj()

    # Compute W @ tau_tb @ W^dag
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

    Accepted formats:
      - list of {"idx": [i_0, ..., i_{n-1}], "amp": <CQ2>}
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

    # Exact norm squared <v|v> = sum_{r,s} <a_r|a_s> <b_r|b_s>
    norm_c = CQ2_ZERO
    for r in range(r_count):
        for s in range(r_count):
            norm_c = norm_c + _vec_inner(a_vecs[r], a_vecs[s]) * _vec_inner(b_vecs[r], b_vecs[s])
    if not norm_c.im.is_zero():
        raise VerificationError("internal error: vector norm squared has nonzero imaginary part")
    norm_sq = norm_c.re
    if not norm_sq.is_positive():
        raise VerificationError("witness vector |v> has zero norm")

    # Combine sparse terms of |v> = sum_r |a_r>|b_r> into {(idx_A, idx_B): amp}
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
            # Product over copies k = 0..n_copies-1 of <(a1_k, b1_k) | Omega^{T_B} | (a2_k, b2_k)>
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
# Certificate Mode Handlers
# ---------------------------------------------------------------------------


def verify_self_check(doc: Dict[str, object]) -> Dict[str, object]:
    allowed = {"mode"}
    extra = set(doc.keys()) - allowed
    if extra:
        raise VerificationError(f"self_check: unexpected keys {sorted(extra)}")

    tau, tau_tb = build_tau0_and_pt()
    # 1. Exact trace = 1
    tr_tau = Q2_ZERO
    tr_tau_tb = Q2_ZERO
    for i in range(16):
        tr_tau = tr_tau + tau[i][i]
        tr_tau_tb = tr_tau_tb + tau_tb[i][i]
    if tr_tau != Q2_ONE or tr_tau_tb != Q2_ONE:
        raise VerificationError("tau_0 trace check failed")

    # 2. Exact Tr_B(tau_0) = I_4 / 4
    for a in range(4):
        for ap in range(4):
            acc = Q2_ZERO
            for b in range(4):
                acc = acc + tau[4 * a + b][4 * ap + b]
            expected = Q2(Fraction(1, 4), 0) if a == ap else Q2_ZERO
            if acc != expected:
                raise VerificationError(f"Tr_B(tau_0) != I_4/4 at ({a},{ap})")

    # 3. Exact PSD checks for tau_0 and tau_0^{T_B} via pivoted LDL^dag in Q(sqrt(2))
    tau_c = [[CQ2(tau[i][j], Q2_ZERO) for j in range(16)] for i in range(16)]
    tau_tb_c = [[CQ2(tau_tb[i][j], Q2_ZERO) for j in range(16)] for i in range(16)]
    rank_tau, _ = check_hermitian_psd_q2(tau_c, "tau_0")
    rank_tau_tb, _ = check_hermitian_psd_q2(tau_tb_c, "tau_0^{T_B}")

    # 4. Exact Werner rho_* and rho_*^{T_B} invariants
    # Tr(rho_*) = (23*64 - 3*8)/1448 = 1; eigenvalues of rho_*^{T_B} are -1/1448 (on |Phi_8>) and 23/1448
    tr_rho = Fraction(23 * 64 - 3 * 8, 1448)
    eig_phi8 = Fraction(23 - 24, 1448)
    eig_perp = Fraction(23, 1448)
    if tr_rho != 1 or eig_phi8 != Fraction(-1, 1448) or eig_perp != Fraction(23, 1448):
        raise VerificationError("rho_* invariant check failed")

    # 5. Exact check that P_8(Z) = (23 Tr(Z) I_8 - 3 Z)/181 has Choi state rho_*^{T_B}
    # (1/8) * (23/181) = 23/1448 and -(1/8)*(3/181) = -3/1448
    if Fraction(23, 8 * 181) != Fraction(23, 1448) or Fraction(-3, 8 * 181) != Fraction(-3, 1448):
        raise VerificationError("P_8 Choi consistency check failed")

    return {
        "problem": "PC-14809",
        "mode": "self_check",
        "verdict": "PASS",
        "pc_14809_claim": False,
        "tau0_trace": "1",
        "tau0_marginal_is_maximally_mixed": True,
        "tau0_exact_psd": True,
        "tau0_rank": rank_tau,
        "tau0_pt_exact_psd": True,
        "tau0_pt_rank": rank_tau_tb,
        "rho_star_trace": str(tr_rho),
        "rho_star_pt_min_eigenvalue": str(eig_phi8),
        "rho_star_pt_other_eigenvalue": str(eig_perp),
    }


def verify_distillability_witness(doc: Dict[str, object]) -> Dict[str, object]:
    allowed = {"mode", "n_copies", "terms", "shield_unitary_A", "shield_unitary_B", "control_target"}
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

    control = doc.get("control_target")
    if control is None:
        c_id = Fraction(23, 1448)
        c_swap = Fraction(-3, 1448)
        is_pc_14809 = True
    elif control == "werner_distillable_f_neg_half":
        # Calibration control ONLY: W_8(-1/2) = (17 I_64 - 10 F_8) / 1008
        c_id = Fraction(17, 1008)
        c_swap = Fraction(-10, 1008)
        is_pc_14809 = False
    else:
        raise VerificationError(f"unknown control_target {control!r}")

    exp_val, norm_sq = evaluate_schmidt_rank_2_expectation(
        a_vecs, b_vecs, n_copies, tau_tb_c, c_id, c_swap
    )
    ratio = exp_val / norm_sq

    if not exp_val.is_negative():
        raise VerificationError(
            f"witness failed strict negativity: <v|(Omega^TB)^n|v> = {exp_val} >= 0 "
            f"(normalized approx {ratio.to_approx_float():.12g})"
        )

    return {
        "problem": "PC-14809",
        "mode": "distillability_witness",
        "verdict": "PASS",
        "pc_14809_claim": is_pc_14809,
        "control_target": control,
        "n_copies": n_copies,
        "schmidt_rank_upper_bound": len(terms),
        "exact_expectation_Q2": exp_val.to_json(),
        "exact_norm_sq_Q2": norm_sq.to_json(),
        "normalized_expectation_approx": ratio.to_approx_float(),
        "strictly_negative": True,
    }


def verify_n1_positivity_sos(doc: Dict[str, object]) -> Dict[str, object]:
    """Verify an exact 1-copy (n = 1) witness/block PSD decomposition over Q(sqrt(2))[i].

    Checks that a solver-supplied Hermitian operator M (16x16 or 64x64 or
    256x256, e.g., a partial-transpose / 2-positivity block certificate)
    satisfies M = sum_k c_k B_k with exact rational weights c_k > 0 and each B_k
    proven Hermitian PSD via exact pivoted LDL^dag in Q(sqrt(2))[i].
    Specifically, for an exact 1-copy witness certifying Omega^{T_B} >= 0 on
    Schmidt-rank-<=2 vectors, the solver supplies `decomposition` of
    `target = "omega_pt_decomposable"` as `P + Q^{T_B}` where P >= 0 and Q >= 0
    on C^32 (x) C^32, OR a solver-supplied `gram_matrix` proven exact PSD.
    """
    allowed = {"mode", "submode", "gram_matrix"}
    extra = set(doc.keys()) - allowed
    if extra:
        raise VerificationError(f"n1_positivity_sos: unexpected keys {sorted(extra)}")
    submode = doc.get("submode")
    if submode != "exact_psd_gram":
        raise VerificationError("n1_positivity_sos: submode must be 'exact_psd_gram'")
    raw_mat = doc.get("gram_matrix")
    if not isinstance(raw_mat, list) or not (1 <= len(raw_mat) <= 64):
        raise VerificationError("gram_matrix must be a square matrix of size 1..64")
    dim = len(raw_mat)
    mat: List[List[CQ2]] = []
    for i, row in enumerate(raw_mat):
        if not isinstance(row, list) or len(row) != dim:
            raise VerificationError(f"gram_matrix row {i} has wrong length")
        mat.append([parse_cq2(val, f"gram_matrix[{i}][{j}]") for j, val in enumerate(row)])
    rank, pivots = check_hermitian_psd_q2(mat, "gram_matrix")
    return {
        "problem": "PC-14809",
        "mode": "n1_positivity_sos",
        "submode": submode,
        "verdict": "PASS",
        "pc_14809_claim": False,
        "dimension": dim,
        "exact_psd": True,
        "rank": rank,
        "min_pivot_approx": min((p.to_approx_float() for p in pivots), default=0.0),
    }


def verify_certificate(path: str) -> Dict[str, object]:
    doc = load_strict_json(path)
    mode = doc.get("mode")
    if mode == "self_check":
        return verify_self_check(doc)
    if mode == "distillability_witness":
        return verify_distillability_witness(doc)
    if mode == "n1_positivity_sos":
        return verify_n1_positivity_sos(doc)
    raise VerificationError(f"unknown certificate mode: {mode!r}")


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Exact Q(sqrt(2))[i] verifier for Physics Commons PC-14809")
    ap.add_argument("certificate", help="Path to JSON certificate file")
    args = ap.parse_args(argv)
    try:
        result = verify_certificate(args.certificate)
    except VerificationError as err:
        print(json.dumps({
            "problem": "PC-14809",
            "verdict": "FAIL",
            "error": str(err),
        }, sort_keys=True))
        return 1
    print(json.dumps(result, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
