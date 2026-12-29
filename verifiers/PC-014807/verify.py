"""Certified rational-interval & exact-POVM verifier for Physics Commons PC-14807.

Problem PC-14807: Optimal one-way QBER threshold e*_-> for the six-state QKD protocol
  rho_AB(e) = (1 - 2e)|Phi+><Phi+| + (e/2) I_4,   0 <= e <= 1/2.

References:
  - https://openrsi.foundation/openrsi-physics/#commons/p/PC-14807
  - B. Kraus, N. Gisin, R. Renner, PRL 95, 080501 (2005), arXiv:quant-ph/0410215
  - R. Renner, N. Gisin, B. Kraus, PRA 72, 012332 (2005), arXiv:quant-ph/0502064
  - O. Kern, J. M. Renes, QIC 8(8/9), 756-772 (2008), arXiv:0712.1494
  - T. Moroder, M. Curty, N. Lutkenhaus, PRA 73, 012311 (2006), arXiv:quant-ph/0603270
  - Physics Commons Challenge #11305 (upheld): exact cubic root Q_M of
    4*e^3 - 12*e^2 + 8*e - 1 = 0 (Q_M ~ 0.1624345647...) for per-copy attacks.

All certification decisions use Python standard-library exact `fractions.Fraction`
arithmetic and mathematically rigorous rational interval arithmetic [lo, hi]
(with proven square-root, natural-log, log2, and binary-entropy enclosures,
plus Weyl residual certification for Schur-Weyl symmetric blocks). No raw
floating-point result is ever trusted for acceptance.

Supported certificate modes (reproduction & bounded-block-length scope):
  IMPORTANT SCOPE LIMITATION: This verifier CANNOT certify an improvement over
  the current published PC-14807 literature records:
    - Lower mode (`lower_bound_kern_renes`) caps general q > 0 Schur-Weyl
      certification at m <= 60 for pure-stdlib runtime, whereas the published
      Kern-Renes lower-bound record (0.14593) requires m = 300 (and q = 0 alone
      saturates well below 0.14593).
    - Upper mode (`upper_bound_individual_povm`) checks per-copy symmetric POVMs
      on Eve's 4-dimensional purification space; since every POVM satisfies
      F_POVM(e) <= F_SLD(e), this mode can ONLY accept e > Q_M (~0.1624345647)
      and can never improve on Q_M.

  1. "lower_bound_kern_renes"
     Verifies an exact rational triple (e, m, q) with QBER e in (0, 1/2),
     repetition block length m >= 1 (m <= 60 when q > 0), and noisy-preprocessing
     flip probability q in [0, 1/2). Computes mathematically certified rational
     interval bounds [r_lo, r_hi] on the Kern-Renes (2008, Eqs. 17-20) one-way
     secret-key rate r(m, e, q) using:
       - exact closed-form interval formula for m = 1 (Kraus-Gisin-Renner 2005),
       - exact closed-form interval formula for q = 0 (Lo 2001 / DiVincenzo-Shor-Smolin 1998),
       - Schur-Weyl SU(2) spin-j block decomposition + Weyl-certified symmetric
         eigenvalue enclosures for general 2 <= m <= 60, q > 0.
     Passes iff r_lo > 0 (certified strictly positive one-way secret-key rate).
  2. "upper_bound_individual_povm"
     Verifies an exact solver-supplied per-copy POVM {M_z} on Eve's 4-dim
     purification space (exact real symmetric 4x4 rational matrices in Eve's
     canonical basis {|0>,|1>,|2~>,|3~>}). Verifies:
       - exact symmetry and exact pivoted LDL^T PSD of every M_z,
       - exact completeness sum_z M_z = I_4,
       - exact Alice bit-flip symmetry: there exists an involution pi on outcome
         indices such that S M_z S = M_{pi(z)} for all z, where
         S = diag(1, -1) (+) X_{23} satisfies S rho_E^0 S = rho_E^1. This makes
         Eve's measurement channel X -> Z an exact binary-input memoryless
         symmetric (BMS) channel (convex mixture of BSCs), which rigorously
         justifies the Renner-Gisin-Kraus / Jensen convexity step on
         y -> y / (1 - y t^2),
       - exact dominance F_POVM,lo(e) = sum_z p_z a_z^2 >= beta(e) = (1 - 2e)^2,
     which rigorously certifies I(U;B|V) <= I(U;Z|V) for all classical one-way
     preprocessings, hence e*_-> <= e. Explicitly rejects e <= Q_M (including
     the erroneous 0.1623 bound flagged in #11305) and all bit-flip-asymmetric
     POVMs.
  3. "cubic_boundary_check"
     Verifies the exact polynomial sign of P(e) = 4*e^3 - 12*e^2 + 8*e - 1 at
     a rational QBER e in (0, 1/2), certifying whether e < Q_M or e > Q_M.

Usage:
  python3 -I verify.py <certificate.json>
"""
from __future__ import annotations

import argparse
import json
import math
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

# Historical calibration landmarks reachable within bounded m <= 60 (NOT full literature records)
LANDMARK_SHOR_PRESKILL = Fraction(12619, 100000)
LANDMARK_RGK_NOISY = Fraction(14112, 100000)
# Note: published Kern-Renes lower record 0.14593 requires m = 300 (> m <= 60 cap);
# published per-copy upper bound Q_M (~0.1624345647) is the root of 4*e^3 - 12*e^2 + 8*e - 1 = 0
# and cannot be improved by any per-copy POVM (F_POVM <= F_SLD).

SCOPE_LIMIT_LOWER = (
    "Bounded-block-length reproduction verifier: general q>0 Schur-Weyl mode is capped "
    "at m<=60 (the published 0.14593 Kern-Renes record requires m=300, and q=0 alone "
    "cannot reach 0.14593), so this tool cannot certify an improvement over the current "
    "PC-14807 lower-bound record."
)
SCOPE_LIMIT_UPPER = (
    "Per-copy individual-attack reproduction verifier: every bit-flip-symmetric POVM "
    "satisfies F_POVM(e) <= F_SLD(e), so this mode can only accept e > Q_M (~0.1624345647) "
    "and cannot certify an improvement over the current PC-14807 upper-bound record."
)
SCOPE_LIMIT_CUBIC = (
    "Exact algebraic evaluation of 4e^3 - 12e^2 + 8e - 1 against Q_M; boundary check only, "
    "cannot certify an improvement over current PC-14807 bounds."
)


class VerificationError(ValueError):
    """Raised on malformed input or failed mathematical certification."""

    def __init__(self, message: str, mode: Optional[str] = None) -> None:
        super().__init__(message)
        self.mode = mode


# ---------------------------------------------------------------------------
# Strict JSON parsing (rejects floats, NaN/Inf, duplicate keys)
# ---------------------------------------------------------------------------


def _reject_float(token: str) -> None:
    raise VerificationError(f"floating-point literal forbidden in exact certificate: {token!r}")


def _reject_constant(token: str) -> None:
    raise VerificationError(f"non-finite JSON constant forbidden: {token!r}")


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


# ---------------------------------------------------------------------------
# Rigorous Rational Interval Arithmetic [lo, hi] with Fraction endpoints
# ---------------------------------------------------------------------------


def _truncate_down(x: Fraction, bits: int = 120) -> Fraction:
    """Return a dyadic rational <= x with denominator 2^bits."""
    scale = 1 << bits
    num = (x.numerator * scale) // x.denominator
    return Fraction(num, scale)


def _truncate_up(x: Fraction, bits: int = 120) -> Fraction:
    """Return a dyadic rational >= x with denominator 2^bits."""
    scale = 1 << bits
    # ceil(a / b) = -((-a) // b)
    num = -((-x.numerator * scale) // x.denominator)
    return Fraction(num, scale)


class IV:
    """Closed rational interval [lo, hi] with lo <= hi (exact Fractions)."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo: Fraction | int, hi: Optional[Fraction | int] = None) -> None:
        flo = lo if isinstance(lo, Fraction) else Fraction(lo)
        fhi = flo if hi is None else (hi if isinstance(hi, Fraction) else Fraction(hi))
        if flo > fhi:
            raise VerificationError(f"invalid interval [{flo}, {fhi}]")
        self.lo = flo
        self.hi = fhi

    def tighten(self, bits: int = 120) -> "IV":
        """Outward-round endpoints to dyadic rationals to prevent denominator blowup."""
        if self.lo.denominator.bit_length() <= bits and self.hi.denominator.bit_length() <= bits:
            return self
        return IV(_truncate_down(self.lo, bits), _truncate_up(self.hi, bits))

    def __neg__(self) -> "IV":
        return IV(-self.hi, -self.lo)

    def __add__(self, other: "IV | Fraction | int") -> "IV":
        o = other if isinstance(other, IV) else IV(other)
        return IV(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, other: "IV | Fraction | int") -> "IV":
        o = other if isinstance(other, IV) else IV(other)
        return IV(self.lo - o.hi, self.hi - o.lo)

    def __mul__(self, other: "IV | Fraction | int") -> "IV":
        o = other if isinstance(other, IV) else IV(other)
        prods = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return IV(min(prods), max(prods))

    def __truediv__(self, other: "IV | Fraction | int") -> "IV":
        o = other if isinstance(other, IV) else IV(other)
        if o.lo <= 0 <= o.hi:
            raise VerificationError("interval division straddles zero")
        inv = IV(Fraction(1, 1) / o.hi, Fraction(1, 1) / o.lo)
        return self * inv

    def pow_int(self, n: int, bits: int = 120) -> "IV":
        if n < 0:
            raise VerificationError("negative integer power not supported")
        if n == 0:
            return IV(1)
        res = IV(1)
        base = self
        k = n
        while k > 0:
            if k & 1:
                res = (res * base).tighten(bits)
            k >>= 1
            if k:
                base = (base * base).tighten(bits)
        return res


def sqrt_fraction_iv(x: Fraction, bits: int = 120) -> IV:
    """Mathematically certified [lo, hi] containing sqrt(x) for x >= 0.

    Proof: Integer floor square root of floor/ceil(x * 2^(2*bits)) guarantees
    lo^2 <= x <= hi^2 identically, which is re-asserted directly.
    """
    if x < 0:
        raise VerificationError(f"sqrt of negative rational {x}")
    if x == 0:
        return IV(0)
    scale = 1 << bits
    scale2 = scale * scale
    # floor(x * 2^(2*bits))
    n_lo = (x.numerator * scale2) // x.denominator
    s_lo = math.isqrt(n_lo)
    lo = Fraction(s_lo, scale)
    # ceil(x * 2^(2*bits))
    n_hi = -((-x.numerator * scale2) // x.denominator)
    s_hi = math.isqrt(n_hi)
    if s_hi * s_hi < n_hi:
        s_hi += 1
    hi = Fraction(s_hi, scale)
    assert lo * lo <= x <= hi * hi
    return IV(lo, hi)


def iv_sqrt(x: IV, bits: int = 120) -> IV:
    if x.hi < 0:
        raise VerificationError("iv_sqrt on strictly negative interval")
    lo_iv = sqrt_fraction_iv(max(Fraction(0), x.lo), bits)
    hi_iv = sqrt_fraction_iv(x.hi, bits)
    return IV(lo_iv.lo, hi_iv.hi)


def _ln_near_one(z: Fraction, terms: int = 45, bits: int = 140) -> IV:
    """Certified [lo, hi] for ln(z) where 1/2 <= z <= 2 via artanh series.

    Uses ln(z) = 2 * sum_{k=0}^{inf} u^(2k+1)/(2k+1) where u = (z-1)/(z+1), |u| <= 1/3.
    Tail bound for N = terms:
      |tail| <= 2 * |u|^(2N+1) / ((2N+1) * (1 - u^2)).
    Since |u| <= 1/3 and N = 45, (1/3)^91 < 10^-43 (< 2^-142)!
    """
    if z == 1:
        return IV(0)
    u = (z - 1) / (z + 1)
    u2 = u * u
    # Exact partial sum
    acc = IV(0)
    u_pow = IV(u)
    u2_iv = IV(u2)
    for k in range(terms):
        term = (u_pow / Fraction(2 * k + 1, 1)).tighten(bits)
        acc = (acc + term).tighten(bits)
        u_pow = (u_pow * u2_iv).tighten(bits)
    # Rigorous remainder bound (valid for |u| < 1)
    au = abs(u)
    rem_num = Fraction(2, 1) * (au ** (2 * terms + 1))
    rem_den = Fraction(2 * terms + 1, 1) * (Fraction(1, 1) - u2)
    rem = _truncate_up(rem_num / rem_den, bits)
    two_acc = acc * Fraction(2, 1)
    return IV(two_acc.lo - rem, two_acc.hi + rem).tighten(bits)


_LN2_CACHE: Optional[IV] = None


def ln2_iv(bits: int = 140) -> IV:
    global _LN2_CACHE
    if _LN2_CACHE is None:
        _LN2_CACHE = _ln_near_one(Fraction(2, 1), terms=48, bits=bits)
    return _LN2_CACHE


def ln_fraction_iv(x: Fraction, bits: int = 140) -> IV:
    """Certified [lo, hi] for ln(x) for any exact rational x > 0."""
    if x <= 0:
        raise VerificationError(f"ln of non-positive rational {x}")
    # Scale x = z * 2^k with z in [1/2, 2]
    # bit_length difference gives approximate log2
    k = x.numerator.bit_length() - x.denominator.bit_length()
    if k >= 0:
        z = x / Fraction(1 << k, 1)
    else:
        z = x * Fraction(1 << (-k), 1)
    while z > 2:
        z /= 2
        k += 1
    while z < Fraction(1, 2):
        z *= 2
        k -= 1
    return (_ln_near_one(z, terms=45, bits=bits) + ln2_iv(bits) * Fraction(k, 1)).tighten(bits)


def log2_fraction_iv(x: Fraction, bits: int = 140) -> IV:
    return (ln_fraction_iv(x, bits) / ln2_iv(bits)).tighten(bits)


def iv_log2(x: IV, bits: int = 140) -> IV:
    if x.lo <= 0:
        raise VerificationError("iv_log2 on non-positive interval")
    return IV(log2_fraction_iv(x.lo, bits).lo, log2_fraction_iv(x.hi, bits).hi)


def _neg_x_log2_x_point(x: Fraction, bits: int = 130) -> IV:
    if x < 0:
        raise VerificationError(f"entropy argument {x} < 0")
    if x == 0 or x == 1:
        return IV(0)
    return (-(IV(x) * log2_fraction_iv(x, bits))).tighten(bits)


def iv_neg_x_log2_x(x: IV, bits: int = 130) -> IV:
    """Certified enclosure of f(t) = -t log2(t) on t in [lo, hi] subset [0, 1].

    f(t) is strictly concave on [0, 1], with unique maximum at t* = 1/e ~ 0.367879...,
    where f(1/e) = 1 / (e * ln 2).
    """
    lo = max(Fraction(0), x.lo)
    hi = min(Fraction(1), x.hi)
    if lo > hi:
        raise VerificationError(f"invalid probability interval [{x.lo}, {x.hi}]")
    f_lo = _neg_x_log2_x_point(lo, bits)
    f_hi = _neg_x_log2_x_point(hi, bits)
    out_lo = min(f_lo.lo, f_hi.lo)
    out_hi = max(f_lo.hi, f_hi.hi)
    # Check if 1/e in [lo, hi]; certified bracket 367/1000 < 1/e < 368/1000
    if lo <= Fraction(368, 1000) and hi >= Fraction(367, 1000):
        # Certified upper bound on 1/(e*ln 2): e > 2.718281828459, ln2 > 0.693147180559
        # Compute exact certified max via ln(e)=1 => 1/(e*ln2) < 530737845424/1000000000000
        # Even better: evaluate directly using e_lo = 2718281828459/1000000000000 (verified ln(e_lo) < 1)
        e_lo = Fraction(2718281828459, 1000000000000)
        assert ln_fraction_iv(e_lo, bits).hi < 1
        max_hi = (IV(1) / (IV(e_lo) * ln2_iv(bits))).hi
        if max_hi > out_hi:
            out_hi = max_hi
    return IV(out_lo, out_hi).tighten(bits)


def h2_point_iv(p: Fraction, bits: int = 130) -> IV:
    if p < 0 or p > 1:
        raise VerificationError(f"binary entropy argument {p} outside [0, 1]")
    if p == 0 or p == 1:
        return IV(0)
    return (_neg_x_log2_x_point(p, bits) + _neg_x_log2_x_point(1 - p, bits)).tighten(bits)


def iv_h2(p: IV, bits: int = 130) -> IV:
    """Certified enclosure of binary entropy h2(t) on [lo, hi] subset [0, 1].

    h2 is symmetric around 1/2, strictly increasing on [0, 1/2], max 1 at 1/2.
    """
    lo = max(Fraction(0), p.lo)
    hi = min(Fraction(1), p.hi)
    if lo > hi:
        raise VerificationError(f"invalid binary entropy interval [{p.lo}, {p.hi}]")
    h_lo = h2_point_iv(lo, bits)
    h_hi = h2_point_iv(hi, bits)
    out_lo = min(h_lo.lo, h_hi.lo)
    out_hi = Fraction(1, 1) if (lo <= Fraction(1, 2) <= hi) else max(h_lo.hi, h_hi.hi)
    return IV(out_lo, out_hi).tighten(bits)


# ---------------------------------------------------------------------------
# Mode 1: Certified Kern-Renes Lower Bound Verifier (m >= 1, q in [0, 1/2))
# ---------------------------------------------------------------------------


def _jacobi_eig_approx(mat: List[List[float]], max_sweeps: int = 60) -> Tuple[List[float], List[List[float]]]:
    """Pure-stdlib Jacobi symmetric eigensolver (untrusted oracle; output is
    certified rigorously via Weyl's theorem in exact interval arithmetic!)."""
    n = len(mat)
    A = [row[:] for row in mat]
    V = [[1.0 if i == j else 0.0 for j in range(n)] for i in range(n)]
    for _ in range(max_sweeps):
        max_off = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                v = abs(A[i][j])
                if v > max_off:
                    max_off = v
        if max_off < 1e-15:
            break
        for p in range(n):
            for q in range(p + 1, n):
                apq = A[p][q]
                if abs(apq) < 1e-16:
                    continue
                app = A[p][p]
                aqq = A[q][q]
                tau = (aqq - app) / (2.0 * apq)
                t = (1.0 / (tau + math.hypot(1.0, tau))) if tau >= 0 else (-1.0 / (-tau + math.hypot(1.0, tau)))
                c = 1.0 / math.hypot(1.0, t)
                s = t * c
                A[p][p] = app - t * apq
                A[q][q] = aqq + t * apq
                A[p][q] = 0.0
                A[q][p] = 0.0
                for k in range(n):
                    if k != p and k != q:
                        akp = A[k][p]
                        akq = A[k][q]
                        A[k][p] = c * akp - s * akq
                        A[p][k] = A[k][p]
                        A[k][q] = s * akp + c * akq
                        A[q][k] = A[k][q]
                    vkp = V[k][p]
                    vkq = V[k][q]
                    V[k][p] = c * vkp - s * vkq
                    V[k][q] = s * vkp + c * vkq
    evals = [A[i][i] for i in range(n)]
    return evals, V


def _certified_sym_eig_enclosures(M_iv: List[List[IV]], bits: int = 110) -> List[IV]:
    """Compute mathematically certified eigenvalue enclosures for a real symmetric
    interval matrix M_iv (every true M in M_iv is symmetric) using Weyl's theorem!

    Proof:
      1. Let M_mid be the midpoint matrix. Compute an approximate orthogonal
         eigenbasis V_f and approximate eigenvalues lam_f via Jacobi.
      2. Convert V_f to exact rational matrix V_q and exact rational eigenvalues lam_q.
      3. In exact interval arithmetic, compute the Gram error E = V_q^T V_q - I
         and residual R = M_iv * V_q - V_q * diag(lam_q).
      4. Let eps_orth = sqrt(sum_{i,j} E_{ij}^2) (upper bound on ||V_q^T V_q - I||_2).
         If eps_orth < 1/2, V_q is invertible with singular values in
         [sqrt(1 - eps_orth), sqrt(1 + eps_orth)].
      5. Let V_hat = V_q (V_q^T V_q)^{-1/2} (exact polar orthogonal factor).
         Then ||V_hat - V_q||_2 <= eps_orth / (1 + sqrt(1 - eps_orth)) <= eps_orth,
         and ||M - V_hat diag(lam_q) V_hat^T||_2 <= ||R||_F / sqrt(1 - eps_orth)
         + 2 * ||M||_F * eps_orth / sqrt(1 - eps_orth) (exact Weyl bound!).
      6. By Weyl's inequality for symmetric matrices, every true eigenvalue lambda_i(M)
         lies in [lam_q[i] - delta, lam_q[i] + delta]!
    """
    n = len(M_iv)
    if n == 1:
        return [M_iv[0][0]]
    M_mid = [[0.5 * (float(M_iv[i][j].lo) + float(M_iv[i][j].hi)) for j in range(n)] for i in range(n)]
    lam_f, V_f = _jacobi_eig_approx(M_mid)

    # Convert to exact Fractions (compact denominators via limit_denominator or exact float->Fraction)
    lam_q = [Fraction(x) for x in lam_f]
    V_q = [[Fraction(V_f[i][j]) for j in range(n)] for i in range(n)]

    # 1. Exact orthogonality defect ||V_q^T V_q - I||_F^2
    orth_sq = Fraction(0)
    for i in range(n):
        for j in range(n):
            dot = Fraction(0)
            for k in range(n):
                dot += V_q[k][i] * V_q[k][j]
            diff = dot - (Fraction(1) if i == j else Fraction(0))
            orth_sq += diff * diff
    eps_orth = sqrt_fraction_iv(orth_sq, bits).hi
    if eps_orth >= Fraction(1, 4):
        raise VerificationError(f"eigenbasis orthogonality certification failed: eps_orth={float(eps_orth)}")

    # 2. Exact upper bound on ||M_iv * V_q - V_q * diag(lam_q)||_F^2
    res_sq_hi = Fraction(0)
    m_frob_sq_hi = Fraction(0)
    for i in range(n):
        for j in range(n):
            mij = M_iv[i][j]
            m_abs = max(abs(mij.lo), abs(mij.hi))
            m_frob_sq_hi += m_abs * m_abs
            acc = IV(0)
            for k in range(n):
                acc = (acc + M_iv[i][k] * V_q[k][j]).tighten(bits)
            acc = (acc - V_q[i][j] * lam_q[j]).tighten(bits)
            r_abs = max(abs(acc.lo), abs(acc.hi))
            res_sq_hi += r_abs * r_abs

    res_norm = sqrt_fraction_iv(res_sq_hi, bits).hi
    m_norm = sqrt_fraction_iv(m_frob_sq_hi, bits).hi
    # Lower bound on smallest singular value of V_q: sigma_min >= sqrt(1 - eps_orth)
    smin_lo = sqrt_fraction_iv(Fraction(1) - eps_orth, bits).lo
    # ||V_hat - V_q||_2 <= eps_orth (since |1 - (1+t)^(-1/2)| <= |t| for |t| <= 1/4)
    # ||V_hat^T M V_hat - diag(lam_q)||_2
    #   <= ||V_hat^T (M V_hat - V_hat L)||_2
    #    = ||M (V_q + dV) - (V_q + dV) L||_2
    #   <= ||R||_2 + (||M||_2 + ||L||_2) * ||dV||_2
    # where ||L||_2 = max |lam_q| and ||dV||_2 <= eps_orth / smin_lo.
    lam_max = max(abs(x) for x in lam_q)
    dv_bound = eps_orth / smin_lo
    delta = _truncate_up(res_norm / smin_lo + (m_norm + lam_max) * dv_bound, bits)

    return [IV(lam_q[i] - delta, lam_q[i] + delta).tighten(bits) for i in range(n)]


def _wigner_d_matrix_iv(j2: int, cos_half: IV, sin_half: IV, bits: int = 110) -> List[List[IV]]:
    """Certified interval Wigner small-d matrix d^j(theta) for 2*j = j2 in Z_>=0.

    Uses the exact Wigner sum formula in terms of c = cos(theta/2) and s = sin(theta/2):
      d^j_{m', m}(theta) = sum_k (-1)^(m'-m+k) * sqrt((j+m)!(j-m)!(j+m')!(j-m')!)
                           / ((j+m-k)! k! (j-m'-k)! (m'-m+k)!)
                           * c^(2j - 2k + m - m') * s^(2k + m' - m)
    All factorials are exact integers; square roots are certified intervals.
    """
    dim = j2 + 1
    fact = [1] * (j2 + 1)
    for k in range(1, j2 + 1):
        fact[k] = fact[k - 1] * k

    # Basis index a in 0..j2 corresponds to 2*m = j2 - 2*a (so j+m = j2-a, j-m = a)
    D = [[IV(0) for _ in range(dim)] for _ in range(dim)]
    for ap in range(dim):
        jp_mp = j2 - ap   # j + m'
        jp_mm = ap        # j - m'
        for a in range(dim):
            j_pm = j2 - a   # j + m
            j_mm = a        # j - m
            pref_sq = Fraction(fact[j_pm] * fact[j_mm] * fact[jp_mp] * fact[jp_mm], 1)
            pref = sqrt_fraction_iv(pref_sq, bits)
            # m' - m = a - ap
            dm = a - ap
            k_min = max(0, -dm)
            k_max = min(j_pm, jp_mm)
            acc = IV(0)
            for k in range(k_min, k_max + 1):
                den = fact[j_pm - k] * fact[k] * fact[jp_mm - k] * fact[dm + k]
                sgn = -1 if ((dm + k) & 1) else 1
                p_c = j2 - 2 * k - dm
                p_s = 2 * k + dm
                term = (cos_half.pow_int(p_c, bits) * sin_half.pow_int(p_s, bits)).tighten(bits)
                term = (term * Fraction(sgn, den)).tighten(bits)
                acc = (acc + term).tighten(bits)
            D[ap][a] = (pref * acc).tighten(bits)
    return D


def certified_kern_renes_rate(e: Fraction, m: int, q: Fraction, bits: int = 115) -> IV:
    """Compute certified rational interval [r_lo, r_hi] for the six-state one-way
    secret-key rate r(m, e, q) of Kern & Renes (2008, arXiv:0712.1494, Eq. 17-19).
    """
    if not (Fraction(0) < e < Fraction(1, 2)):
        raise VerificationError("QBER e must lie strictly in (0, 1/2)")
    if not (Fraction(0) <= q < Fraction(1, 2)):
        raise VerificationError("noisy preprocessing q must lie in [0, 1/2)")
    if m < 1:
        raise VerificationError("repetition block length m must be >= 1")

    p_tilde = e * (1 - q) + (1 - e) * q
    p_prime = e / (2 * (1 - e))  # conditional phase error given no bit error

    # --- Fast exact closed-form branch 1: m == 1 (Kraus-Gisin-Renner 2005, Eq. 19) ---
    if m == 1:
        # r = 1 - h2(p_tilde) - (1-e)*(h2(p') - h2((1 + sqrt(1 - 16*p'*(1-p')*q*(1-q)))/2))
        #     - e*(1 - h2(q))
        disc = 1 - 16 * p_prime * (1 - p_prime) * q * (1 - q)
        lam = (IV(1) + sqrt_fraction_iv(disc, bits)) * Fraction(1, 2)
        i_ab = IV(1) - h2_point_iv(p_tilde, bits)
        i_ae = (
            IV(1 - e) * (h2_point_iv(p_prime, bits) - iv_h2(lam, bits))
            + IV(e) * (IV(1) - h2_point_iv(q, bits))
        )
        return (i_ab - i_ae).tighten(bits)

    # --- Fast exact closed-form branch 2: q == 0 (Lo 2001 / DSS 1998, Eq. 20) ---
    if q == 0:
        # r = (1/m) * [ 1 - sum_{s=0}^{m-1} C(m-1, s) * H(P(lx, lz, s)) + sum P(s) log2 P(s) ]
        # Wait: H(lx, lz | s) = H(lx, lz, s) - H(s). Let's compute directly per s!
        # For each syndrome s of weight w = 0..m-1 (multiplicity C(m-1, w)):
        #   P(lx=0, lz=0, s) = 0.5 * (e^w (1-e)^(m-w) + delta_{w,0} (1-2e)^m)
        #   P(lx=0, lz=1, s) = 0.5 * (e^w (1-e)^(m-w) - delta_{w,0} (1-2e)^m)
        #   P(lx=1, lz=0, s) = 0.5 * (e^(m-w) (1-e)^w)   (note: w <= m-1 => m-w >= 1, delta=0!)
        #   P(lx=1, lz=1, s) = 0.5 * (e^(m-w) (1-e)^w)
        # Wait: let's double-check Eq. (20) in paperQIC.tex:
        #   l_x = 0 -> weight w; l_x = 1 -> weight m - w.
        #   P(s) = e^w (1-e)^(m-w) + e^(m-w) (1-e)^w.
        cond_H = IV(0)
        for w in range(m):
            mult = Fraction(math.comb(m - 1, w), 1)
            pw = (e ** w) * ((1 - e) ** (m - w))
            pmw = (e ** (m - w)) * ((1 - e) ** w)
            ps = pw + pmw
            if w == 0:
                c_term = (1 - 2 * e) ** m
                probs = [
                    Fraction(1, 2) * (pw + c_term) / ps,
                    Fraction(1, 2) * (pw - c_term) / ps,
                    Fraction(1, 2) * pmw / ps,
                    Fraction(1, 2) * pmw / ps,
                ]
            else:
                probs = [
                    Fraction(1, 2) * pw / ps,
                    Fraction(1, 2) * pw / ps,
                    Fraction(1, 2) * pmw / ps,
                    Fraction(1, 2) * pmw / ps,
                ]
            h_s = IV(0)
            for pr in probs:
                if pr > 0:
                    h_s = (h_s + _neg_x_log2_x_point(pr, bits)).tighten(bits)
            cond_H = (cond_H + (IV(mult * ps) * h_s)).tighten(bits)
        return ((IV(1) - cond_H) * Fraction(1, m)).tighten(bits)

    # --- General branch 3: m >= 2 and q > 0 via Schur-Weyl SU(2) + Weyl Certification ---
    if m > 60:
        raise VerificationError(
            f"general certified Schur-Weyl mode supports m <= 60 in stdlib verifier (got m={m}); "
            "use q=0 for arbitrary m"
        )

    # 1. Certified I(X:Y) = 1 - sum_{s=0}^{m-1} C(m-1, s) P_tilde(s) h2(P_tilde(lx|s))
    h_xy_cond = IV(0)
    for s in range(m):
        mult = Fraction(math.comb(m - 1, s), 1)
        p1 = (p_tilde ** s) * ((1 - p_tilde) ** (m - s))
        p2 = (p_tilde ** (m - s)) * ((1 - p_tilde) ** s)
        ps = p1 + p2
        h_xy_cond = (h_xy_cond + IV(mult * ps) * h2_point_iv(p1 / ps, bits)).tighten(bits)
    i_xy = (IV(1) - h_xy_cond).tighten(bits)

    # 2. Eigenstructure of gamma = (1-q)|phi'_+><phi'_+| + q|phi'_-><phi'_-|
    #    where |phi'_+/-> = sqrt(p')|0> +/- sqrt(1-p')|1>.
    #    Matrix gamma = [[p', (1-2q)sqrt(p'(1-p'))], [(1-2q)sqrt(p'(1-p')), 1-p']].
    #    Z gamma Z has off-diagonal negated, so relative angle between their eigenbases is theta!
    #    Let r_x = 2*(1-2q)*sqrt(p'(1-p')), r_z = 2*p' - 1.
    #    Bloch radius R = sqrt(r_x^2 + r_z^2) = sqrt(1 - 16*p'*(1-p')*q*(1-q)).
    #    Eigenvalues of gamma: g1 = (1 + R)/2, g2 = (1 - R)/2.
    #    Relative rotation U = U_gamma^dag Z U_gamma has cos(theta) = (r_z^2 - r_x^2) / R^2!
    #    Wait: cos(theta/2) = |r_z| / R = |1 - 2p'| / R, sin(theta/2) = |r_x| / R!
    #    Check: Z reflects across z-axis, changing Bloch polar angle alpha -> -alpha,
    #    so relative angle is 2*alpha, hence half-angle is alpha with
    #    cos(alpha) = r_z / R, sin(alpha) = r_x / R! (Verified: cos(2*alpha) = (r_z^2-r_x^2)/R^2!)
    r_z = 2 * p_prime - 1  # negative since p' < 1/2
    r_x_sq = 4 * ((1 - 2 * q) ** 2) * p_prime * (1 - p_prime)
    R_sq = r_z * r_z + r_x_sq
    R_iv = sqrt_fraction_iv(R_sq, bits)
    g1_iv = ((IV(1) + R_iv) * Fraction(1, 2)).tighten(bits)
    g2_iv = ((IV(1) - R_iv) * Fraction(1, 2)).tighten(bits)
    g1g2_iv = (g1_iv * g2_iv).tighten(bits)
    h_gamma_iv = iv_h2(g1_iv, bits)
    h_q_iv = h2_point_iv(q, bits)

    # Half-angle cos(alpha) = |r_z| / R, sin(alpha) = sqrt(r_x_sq) / R (both >= 0, since sign flips are diagonal)
    cos_a = (IV(abs(r_z)) / R_iv).tighten(bits)
    sin_a = (sqrt_fraction_iv(r_x_sq, bits) / R_iv).tighten(bits)
    # Wait: Z rotates by angle theta = 2*alpha around y-axis in eigenbasis of gamma:
    # Let's check: U_gamma = R_y(alpha_g) where cos(alpha_g) = r_z/R, sin(alpha_g) = r_x/R.
    # Then Z gamma Z = R_y(-alpha_g) diag(g1, g2) R_y(alpha_g), so in gamma's eigenbasis,
    # Z gamma Z = R_y(-2*alpha_g) diag(g1, g2) R_y(2*alpha_g)!
    # Thus theta = 2*alpha_g, so theta/2 = alpha_g, and cos(theta/2) = cos(alpha_g), sin(theta/2) = sin(alpha_g)!
    # Since diagonal sign conjugation diag((-1)^k) preserves eigenvalues, using |cos|, |sin| gives identical spectrum!

    # Precompute Wigner d^j(2*alpha_g) for each n = m - u (0 <= n <= m) and each j <= n/2!
    # Notice each j2 = 2*j only depends on j2, NOT on n!! (Huge speedup!)
    d_cache: Dict[int, List[List[IV]]] = {}
    for j2 in range(0, m + 1):
        d_cache[j2] = _wigner_d_matrix_iv(j2, cos_a, sin_a, bits)

    # Compute I(X:E) = sum_{u=0}^m C(m,u) e^u (1-e)^(m-u) * [ S_u - u*h2(q) - (m-u)*h(gamma) ]
    i_xe = IV(0)
    for u in range(m + 1):
        n = m - u
        weight_u = Fraction(math.comb(m, u), 1) * (e ** u) * ((1 - e) ** n)
        # S_u = sum_{k=0}^u C(u,k) S( alpha_k * gamma^{\otimes n} + beta_k * (Z gamma Z)^{\otimes n} )
        # Note: pairing k and u-k gives identical spectrum!
        s_u = IV(0)
        for k in range(u + 1):
            mult_k = Fraction(math.comb(u, k), 1)
            ak = Fraction(1, 2) * ((1 - q) ** k) * (q ** (u - k))
            bk = Fraction(1, 2) * (q ** k) * ((1 - q) ** (u - k))
            tot_ab = ak + bk
            # S(ak * R0 + bk * R1) = -tot_ab*log2(tot_ab) + tot_ab * S((ak/tot_ab)*R0 + (bk/tot_ab)*R1)
            # Working directly on normalized mixture M = w0 * R0 + w1 * R1 avoids tiny-scale loss!
            w0 = ak / tot_ab
            w1 = bk / tot_ab
            if n == 0:
                s_mix = IV(0)
            else:
                s_mix = IV(0)
                # Sum over spin j with 2*j = j2 having same parity as n
                for j2 in range(n & 1, n + 1, 2):
                    # Hook-length multiplicity N_Y(j) = C(n, (n - j2)//2) * (j2 + 1) / ((n + j2)//2 + 1)
                    half_diff = (n - j2) // 2
                    half_sum = (n + j2) // 2
                    ny = Fraction(math.comb(n, half_diff) * (j2 + 1), half_sum + 1)
                    dim = j2 + 1
                    # Diagonal eigenvalues of gamma_j in gamma's eigenbasis:
                    # rho_j[a] = g1^(j2-a) * g2^a * (g1*g2)^half_diff
                    pref_pair = g1g2_iv.pow_int(half_diff, bits)
                    diag_vals = [
                        (g1_iv.pow_int(j2 - a, bits) * g2_iv.pow_int(a, bits) * pref_pair).tighten(bits)
                        for a in range(dim)
                    ]
                    # Normalized block trace = sum_a diag_vals[a], scale out pref_pair for conditioning!
                    # Actually, let's build M_block = w0 * diag(diag_vals) + w1 * D @ diag(diag_vals) @ D^T
                    # Factoring out pref_pair = (g1*g2)^half_diff improves Weyl conditioning massively!
                    d_raw = [
                        (g1_iv.pow_int(j2 - a, bits) * g2_iv.pow_int(a, bits)).tighten(bits)
                        for a in range(dim)
                    ]
                    D = d_cache[j2]
                    M_raw = [[IV(0) for _ in range(dim)] for _ in range(dim)]
                    for r in range(dim):
                        for c in range(r, dim):
                            acc = IV(0)
                            for a in range(dim):
                                acc = (acc + D[r][a] * D[c][a] * d_raw[a]).tighten(bits)
                            val = (acc * w1).tighten(bits)
                            if r == c:
                                val = (val + d_raw[r] * w0).tighten(bits)
                            M_raw[r][c] = val
                            M_raw[c][r] = val
                    eigs_raw = _certified_sym_eig_enclosures(M_raw, bits)
                    # True block eigenvalues are pref_pair * eig_raw
                    block_s = IV(0)
                    for ev_r in eigs_raw:
                        ev = (ev_r * pref_pair).tighten(bits)
                        # Clamp lower bound at 0 since M_block is mathematically PSD
                        ev_clamped = IV(max(Fraction(0), ev.lo), min(Fraction(1), max(Fraction(0), ev.hi)))
                        block_s = (block_s + iv_neg_x_log2_x(ev_clamped, bits)).tighten(bits)
                    s_mix = (s_mix + block_s * ny).tighten(bits)
            s_term = (_neg_x_log2_x_point(tot_ab, bits) + s_mix * tot_ab).tighten(bits)
            s_u = (s_u + s_term * mult_k).tighten(bits)

        sub_u = (h_q_iv * Fraction(u, 1) + h_gamma_iv * Fraction(n, 1)).tighten(bits)
        i_xe = (i_xe + (s_u - sub_u) * weight_u).tighten(bits)

    return ((i_xy - i_xe) * Fraction(1, m)).tighten(bits)


# ---------------------------------------------------------------------------
# Mode 2: Exact Per-Copy POVM Upper-Bound Verifier (Renner-Gisin-Kraus + #11305)
# ---------------------------------------------------------------------------


def _check_real_sym_psd_exact(mat: List[List[Fraction]], label: str) -> int:
    """Exact pivoted LDL^T check for real symmetric PSD matrix over Q."""
    n = len(mat)
    if any(len(row) != n for row in mat):
        raise VerificationError(f"{label}: matrix is not square")
    A = [row[:] for row in mat]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                raise VerificationError(f"{label}: matrix is not symmetric at ({i},{j})")
    active = list(range(n))
    rank = 0
    for step in range(n):
        best = None
        for idx in active:
            if A[idx][idx] < 0:
                raise VerificationError(f"{label}: strictly negative pivot {A[idx][idx]} at step {step}")
            if A[idx][idx] > 0 and best is None:
                best = idx
        if best is None:
            for i in active:
                for j in active:
                    if A[i][j] != 0:
                        raise VerificationError(f"{label}: indefinite (zero diag with nonzero off-diag)")
            break
        piv = A[best][best]
        rank += 1
        active.remove(best)
        for i in active:
            if A[i][best] == 0:
                continue
            fac = A[i][best] / piv
            for j in active:
                if A[best][j] != 0:
                    A[i][j] -= fac * A[best][j]
    return rank


def verify_lower_bound_kern_renes(doc: Dict[str, object]) -> Dict[str, object]:
    allowed = {"mode", "e", "m", "q"}
    extra = set(doc.keys()) - allowed
    if extra:
        raise VerificationError(f"lower_bound_kern_renes: unexpected keys {sorted(extra)}")
    e = parse_fraction(doc.get("e"), "e")
    q = parse_fraction(doc.get("q"), "q")
    m = doc.get("m")
    if isinstance(m, bool) or not isinstance(m, int) or m < 1:
        raise VerificationError("m must be a positive integer")
    rate_iv = certified_kern_renes_rate(e, m, q)
    if rate_iv.lo <= 0:
        raise VerificationError(
            f"failed to certify strictly positive key rate at e={e}, m={m}, q={q}: "
            f"certified interval [{float(rate_iv.lo):.12e}, {float(rate_iv.hi):.12e}]"
        )
    return {
        "problem": "PC-14807",
        "mode": "lower_bound_kern_renes",
        "verdict": "PASS",
        "e": str(e),
        "e_approx": float(e),
        "m": m,
        "q": str(q),
        "certified_rate_lower_approx": float(rate_iv.lo),
        "certified_rate_upper_approx": float(rate_iv.hi),
        "strictly_positive_rate": True,
        "exceeds_shor_preskill_landmark": e > LANDMARK_SHOR_PRESKILL,
        "exceeds_rgk_noisy_landmark": e > LANDMARK_RGK_NOISY,
        "can_certify_record_improvement": False,
        "scope_limitation": SCOPE_LIMIT_LOWER,
    }


def _bit_flip_conjugate(mat: List[List[Fraction]]) -> List[List[Fraction]]:
    """Compute S M S for Alice's bit-flip symmetry S = diag(1, -1) (+) X_{23}.

    In Eve's canonical purification basis {|0>, |1>, |2~>, |3~>}:
      S |0> = +|0>,  S |1> = -|1>,  S |2~> = |3~>,  S |3~> = |2~>.
    This involution satisfies S^2 = I_4 and S rho_E^0 S = rho_E^1 identically.
    """
    perm = (0, 1, 3, 2)
    sgn = (1, -1, 1, 1)
    return [
        [sgn[i] * sgn[j] * mat[perm[i]][perm[j]] for j in range(4)]
        for i in range(4)
    ]


def _verify_alice_bit_flip_symmetry(mats: List[List[List[Fraction]]]) -> List[int]:
    """Verify exact Alice bit-flip symmetry: there exists an involution pi on
    {0, ..., K-1} (pi(pi(z)) = z) such that S M_z S == M_{pi(z)} for every z.

    Returns the pairing list `pi`. Raises VerificationError if no such
    involutive pairing exists (including multiplicity mismatches).
    """
    k = len(mats)
    pi = [-1] * k
    for i in range(k):
        if pi[i] != -1:
            continue
        flipped = _bit_flip_conjugate(mats[i])
        if flipped == mats[i]:
            pi[i] = i
            continue
        partner = None
        for j in range(i + 1, k):
            if pi[j] == -1 and mats[j] == flipped:
                partner = j
                break
        if partner is None:
            raise VerificationError(
                f"POVM violates Alice bit-flip symmetry S M_z S = M_{{pi(z)}} at outcome {i}: "
                "no unmatched POVM element equals S M_i S (required for BMS / Jensen reduction)",
                mode="upper_bound_individual_povm",
            )
        pi[i] = partner
        pi[partner] = i
    return pi


def verify_upper_bound_individual_povm(doc: Dict[str, object]) -> Dict[str, object]:
    """Verify an exact bit-flip-symmetric per-copy POVM {M_z} on Eve's 4-dim space.

    Basis on Eve's 4-dim purification space {|0>, |1>, |2~>, |3~>}:
      - Subspace 0..1 (no-error branch, prob 1-e):
          rho_E^{0, no-err} = [[1-3e/2, +sqrt((1-3e/2)(e/2))], [+sqrt(...), e/2]]
          rho_E^{1, no-err} = [[1-3e/2, -sqrt((1-3e/2)(e/2))], [-sqrt(...), e/2]]
      - Subspace 2..3 (error branch, prob e):
          rho_E^{0, err} = diag(e, 0),  rho_E^{1, err} = diag(0, e)
      - Alice's bit-flip symmetry is S = diag(1, -1) (+) X_{23}, satisfying
        S rho_E^0 S = rho_E^1 and S^2 = I_4.

    Enforcing S M_z S = M_{pi(z)} for an involution pi guarantees that:
      - Fixed points (pi(z) = z) have P(z|0) = P(z|1) = p_z (erasure, bias a_z = 0).
      - Paired outcomes {z, pi(z)} have P(z|0) = P(pi(z)|1) and P(z|1) = P(pi(z)|0),
        forming an exact Binary Symmetric Channel (BSC) with weight 2*p_z and bias
        a_z = |d_z| / p_z.
    Hence the measurement channel X -> Z is a convex mixture of BSCs (a symmetric
    BMS channel), for which F_POVM(e) = sum_z p_z a_z^2 >= (1 - 2e)^2 implies by
    Jensen's inequality on y -> y / (1 - y t^2) that g(t) = H(Z) - H(B) is concave
    on [-1, 1], i.e., I(U; B | V) <= I(U; Z | V) for all classical preprocessings.
    """
    mode_name = "upper_bound_individual_povm"
    allowed = {"mode", "e", "povm"}
    extra = set(doc.keys()) - allowed
    if extra:
        raise VerificationError(f"{mode_name}: unexpected keys {sorted(extra)}", mode=mode_name)
    try:
        e = parse_fraction(doc.get("e"), "e")
    except VerificationError as exc:
        raise VerificationError(str(exc), mode=mode_name) from exc
    if not (Fraction(0) < e < Fraction(1, 2)):
        raise VerificationError("QBER e must lie strictly in (0, 1/2)", mode=mode_name)
    povm_raw = doc.get("povm")
    if not isinstance(povm_raw, list) or not (1 <= len(povm_raw) <= 64):
        raise VerificationError(
            "povm must be a list of 1..64 real symmetric 4x4 rational matrices", mode=mode_name
        )

    sum_mat = [[Fraction(0) for _ in range(4)] for _ in range(4)]
    mats: List[List[List[Fraction]]] = []
    for idx, m_raw in enumerate(povm_raw):
        if not isinstance(m_raw, list) or len(m_raw) != 4 or any(not isinstance(r, list) or len(r) != 4 for r in m_raw):
            raise VerificationError(f"povm[{idx}] must be a 4x4 matrix", mode=mode_name)
        try:
            mat = [[parse_fraction(m_raw[i][j], f"povm[{idx}][{i}][{j}]") for j in range(4)] for i in range(4)]
            _check_real_sym_psd_exact(mat, f"povm[{idx}]")
        except VerificationError as exc:
            raise VerificationError(str(exc), mode=mode_name) from exc
        for i in range(4):
            for j in range(4):
                sum_mat[i][j] += mat[i][j]
        mats.append(mat)

    # Exact completeness: sum_z M_z == I_4
    for i in range(4):
        for j in range(4):
            expected = Fraction(1) if i == j else Fraction(0)
            if sum_mat[i][j] != expected:
                raise VerificationError(
                    f"POVM fails completeness sum_z M_z = I_4 at ({i},{j}): got {sum_mat[i][j]}",
                    mode=mode_name,
                )

    # Exact Alice bit-flip symmetry: S M_z S = M_{pi(z)} for an involution pi
    pi = _verify_alice_bit_flip_symmetry(mats)

    l0 = Fraction(1) - Fraction(3, 2) * e
    l1 = Fraction(1, 2) * e
    s_l0l1 = sqrt_fraction_iv(l0 * l1, bits=130)
    rho_avg_diag = [l0, l1, l1, l1]

    p_list: List[Fraction] = []
    alpha_list: List[Fraction] = []
    gamma_list: List[Fraction] = []
    F_iv = IV(0)
    p_total = Fraction(0)
    for idx, M in enumerate(mats):
        p_z = sum(M[i][i] * rho_avg_diag[i] for i in range(4))
        p_total += p_z
        if p_z < 0:
            raise VerificationError(f"negative outcome probability at povm[{idx}]", mode=mode_name)
        alpha_z = 2 * M[0][1]
        gamma_z = l1 * (M[2][2] - M[3][3])
        p_list.append(p_z)
        alpha_list.append(alpha_z)
        gamma_list.append(gamma_z)
        if p_z == 0:
            continue
        if alpha_z == 0 or gamma_z == 0:
            dz_sq = alpha_z * alpha_z * l0 * l1 + gamma_z * gamma_z
            F_iv = F_iv + IV(dz_sq / p_z)
        else:
            dz_iv = s_l0l1 * alpha_z + IV(gamma_z)
            F_iv = (F_iv + (dz_iv * dz_iv) / p_z).tighten(130)

    # Defensive verification of exact BMS channel symmetry from the involution pi
    for z, pz_partner in enumerate(pi):
        if pz_partner == z:
            if alpha_list[z] != 0 or gamma_list[z] != 0:
                raise VerificationError(
                    f"internal symmetry error: fixed-point outcome {z} has nonzero bias",
                    mode=mode_name,
                )
        else:
            if (
                p_list[z] != p_list[pz_partner]
                or alpha_list[z] != -alpha_list[pz_partner]
                or gamma_list[z] != -gamma_list[pz_partner]
            ):
                raise VerificationError(
                    f"internal symmetry error: paired outcomes ({z}, {pz_partner}) violate BMS symmetry",
                    mode=mode_name,
                )

    if p_total != 1:
        raise VerificationError(f"total POVM probability != 1 (got {p_total})", mode=mode_name)

    beta = (1 - 2 * e) ** 2
    margin_iv = F_iv - IV(beta)
    if margin_iv.lo < 0:
        raise VerificationError(
            f"POVM fails Renner-Gisin-Kraus dominance F_POVM >= beta at e={e}: "
            f"F_POVM in [{float(F_iv.lo):.12f}, {float(F_iv.hi):.12f}] < beta={float(beta):.12f}",
            mode=mode_name,
        )

    cubic = 4 * (e ** 3) - 12 * (e ** 2) + 8 * e - 1
    return {
        "problem": "PC-14807",
        "mode": "upper_bound_individual_povm",
        "verdict": "PASS",
        "e": str(e),
        "e_approx": float(e),
        "povm_outcomes": len(mats),
        "alice_bit_flip_symmetric": True,
        "bit_flip_pairing": pi,
        "F_povm_lower_approx": float(F_iv.lo),
        "F_povm_upper_approx": float(F_iv.hi),
        "beta_exact": str(beta),
        "margin_lower_approx": float(margin_iv.lo),
        "cubic_4e3_12e2_8e_m1_positive": cubic > 0,
        "certifies_zero_one_way_key_rate": True,
        "can_certify_record_improvement": False,
        "scope_limitation": SCOPE_LIMIT_UPPER,
    }


def verify_cubic_boundary_check(doc: Dict[str, object]) -> Dict[str, object]:
    allowed = {"mode", "e"}
    extra = set(doc.keys()) - allowed
    if extra:
        raise VerificationError(f"cubic_boundary_check: unexpected keys {sorted(extra)}")
    e = parse_fraction(doc.get("e"), "e")
    if not (Fraction(0) < e < Fraction(1, 2)):
        raise VerificationError("QBER e must lie strictly in (0, 1/2)")
    cubic = 4 * (e ** 3) - 12 * (e ** 2) + 8 * e - 1
    diff = cubic / (1 - e)
    return {
        "problem": "PC-14807",
        "mode": "cubic_boundary_check",
        "verdict": "PASS",
        "e": str(e),
        "cubic_exact": str(cubic),
        "F_minus_beta_exact": str(diff),
        "above_per_copy_threshold_QM": cubic > 0,
        "can_certify_record_improvement": False,
        "scope_limitation": SCOPE_LIMIT_CUBIC,
    }


def verify_certificate(path: str) -> Dict[str, object]:
    doc = load_strict_json(path)
    mode = doc.get("mode")
    if mode == "lower_bound_kern_renes":
        return verify_lower_bound_kern_renes(doc)
    if mode == "upper_bound_individual_povm":
        return verify_upper_bound_individual_povm(doc)
    if mode == "cubic_boundary_check":
        return verify_cubic_boundary_check(doc)
    raise VerificationError(f"unknown certificate mode: {mode!r}")


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(description="Certified interval & POVM verifier for Physics Commons PC-14807")
    ap.add_argument("certificate", help="Path to JSON certificate file")
    args = ap.parse_args(argv)
    try:
        result = verify_certificate(args.certificate)
    except VerificationError as err:
        payload: Dict[str, object] = {
            "problem": "PC-14807",
            "verdict": "FAIL",
            "error": str(err),
        }
        if err.mode == "upper_bound_individual_povm":
            payload["mode"] = "upper_bound_individual_povm"
            payload["certifies_zero_one_way_key_rate"] = False
        print(json.dumps(payload, sort_keys=True))
        return 1
    print(json.dumps(result, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
