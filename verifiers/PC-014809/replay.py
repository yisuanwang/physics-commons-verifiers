"""Deterministic self-check, positive-control, and red-team replay for PC-14809 verifier.

Runs under `python3 -I replay.py` using only the Python standard library.
Produces deterministic JSON summary and `check_output.txt`.
"""
from __future__ import annotations

import importlib.util
import json
import tempfile
from pathlib import Path

_SPEC = importlib.util.spec_from_file_location(
    "pc14809_verify", Path(__file__).resolve().parent / "verify.py"
)
verify = importlib.util.module_from_spec(_SPEC)
assert _SPEC and _SPEC.loader
_SPEC.loader.exec_module(verify)


def _write_json(path: Path, obj: object) -> str:
    path.write_text(json.dumps(obj, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    return str(path)


def _run_case(path: str) -> tuple[bool, dict]:
    try:
        res = verify.verify_certificate(path)
        return True, res
    except verify.VerificationError as err:
        return False, {"problem": "PC-14809", "verdict": "FAIL", "error": str(err)}


def main() -> int:
    positive_results = []
    red_team_results = []

    with tempfile.TemporaryDirectory(prefix="pc14809-replay-") as tmp:
        td = Path(tmp)

        # ------------------------------------------------------------------
        # Positive & Calibration Cases (all must PASS)
        # ------------------------------------------------------------------

        # 1. Exact algebraic self-check of rho_*, tau_0, tau_0^{T_B}, P_8
        p1 = _write_json(td / "pos_self_check.json", {"mode": "self_check"})
        ok, res = _run_case(p1)
        assert ok and res["verdict"] == "PASS", res
        assert res["tau0_exact_psd"] and res["tau0_pt_exact_psd"], res
        positive_results.append({"case": "self_check_exact_invariants", "result": res})

        # 2. Positive control: known 1-distillable Werner state W_8(-1/2) (x) tau_0
        # Take |v> = |w=0,t=0>_A |w=0,t=0>_B + |w=1,t=0>_A |w=1,t=0>_B (Schmidt rank 2!)
        # Here tau_0^{T_B} at (ta=0,tb=0; ta'=0,tb'=0) = (2 - sqrt(2))/8 > 0,
        # and <Phi_2| W_8(-1/2)^{T_B} |Phi_2> = (2*17 - 4*10)/1008 = -6/1008 = -1/168 < 0!
        p2 = _write_json(td / "pos_control_werner_n1.json", {
            "mode": "distillability_witness",
            "control_target": "werner_distillable_f_neg_half",
            "n_copies": 1,
            "terms": [
                {"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]},
                {"a": [{"idx": [4], "amp": 1}], "b": [{"idx": [4], "amp": 1}]},
            ],
        })
        ok, res = _run_case(p2)
        assert ok and res["verdict"] == "PASS" and res["pc_14809_claim"] is False, res
        assert res["strictly_negative"] is True, res
        positive_results.append({"case": "control_werner_distillable_n1", "result": res})

        # 3. Positive control: 2-copy factorized control witness on W_8(-1/2) (x) tau_0
        # Copy 1 uses |Phi_2> (negative on W_8(-1/2)^TB), copy 2 uses |w=0,t=0>|w=1,t=0> (positive)
        # Product expectation is strictly negative!
        p3 = _write_json(td / "pos_control_werner_n2.json", {
            "mode": "distillability_witness",
            "control_target": "werner_distillable_f_neg_half",
            "n_copies": 2,
            "terms": [
                {"a": [{"idx": [0, 0], "amp": 1}], "b": [{"idx": [0, 4], "amp": 1}]},
                {"a": [{"idx": [4, 0], "amp": 1}], "b": [{"idx": [4, 4], "amp": 1}]},
            ],
        })
        ok, res = _run_case(p3)
        assert ok and res["verdict"] == "PASS" and res["n_copies"] == 2, res
        positive_results.append({"case": "control_werner_distillable_n2", "result": res})

        # 4. Positive control with nontrivial exact Q(sqrt(2))[i] local shield unitary (Hadamard on key qubit)
        inv_s2 = [0, "1/2"]  # sqrt(2)/2
        neg_inv_s2 = [0, "-1/2"]
        hadamard_key = [
            [[inv_s2, 0], 0, [inv_s2, 0], 0],
            [0, [inv_s2, 0], 0, [inv_s2, 0]],
            [[inv_s2, 0], 0, [neg_inv_s2, 0], 0],
            [0, [inv_s2, 0], 0, [neg_inv_s2, 0]],
        ]
        p4 = _write_json(td / "pos_control_shield_unitary.json", {
            "mode": "distillability_witness",
            "control_target": "werner_distillable_f_neg_half",
            "n_copies": 1,
            "shield_unitary_A": hadamard_key,
            "shield_unitary_B": hadamard_key,
            "terms": [
                {"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]},
                {"a": [{"idx": [4], "amp": 1}], "b": [{"idx": [4], "amp": 1}]},
            ],
        })
        ok, res = _run_case(p4)
        assert ok and res["verdict"] == "PASS", res
        positive_results.append({"case": "control_werner_with_q2_unitary", "result": res})

        # 5. Exact PSD Gram certificate over Q(sqrt(2))[i] (Hermitian positive semidefinite)
        p5 = _write_json(td / "pos_psd_gram.json", {
            "mode": "n1_positivity_sos",
            "submode": "exact_psd_gram",
            "gram_matrix": [
                [2, [[0, 1], 0]],
                [[[0, 1], 0], 1],
            ],
        })
        ok, res = _run_case(p5)
        assert ok and res["verdict"] == "PASS" and res["rank"] == 1, res
        positive_results.append({"case": "exact_psd_gram_rank1_q2", "result": res})

        # ------------------------------------------------------------------
        # Adversarial Red-Team Rejection Cases (ALL must FAIL)
        # ------------------------------------------------------------------
        red_cases = []

        # R1: PC-14809 actual target with product state (strictly positive -> must FAIL)
        red_cases.append(("pc14809_positive_product_n1", _write_json(td / "r1.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [{"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]}],
        })))

        # R2: PC-14809 actual target with |Phi_2> (still positive for P_8 since 23 > 3*2 -> must FAIL)
        red_cases.append(("pc14809_positive_phi2_n1", _write_json(td / "r2.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [
                {"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]},
                {"a": [{"idx": [4], "amp": 1}], "b": [{"idx": [4], "amp": 1}]},
            ],
        })))

        # R3: PC-14809 actual target 2-copy entangled witness with positive expectation
        red_cases.append(("pc14809_positive_n2", _write_json(td / "r3.json", {
            "mode": "distillability_witness",
            "n_copies": 2,
            "terms": [
                {"a": [{"idx": [0, 0], "amp": 1}], "b": [{"idx": [0, 0], "amp": 1}]},
                {"a": [{"idx": [4, 4], "amp": 1}], "b": [{"idx": [4, 4], "amp": 1}]},
            ],
        })))

        # R4: Attempt to smuggle Schmidt-rank-3 vector (3 terms -> must FAIL)
        red_cases.append(("smuggle_schmidt_rank_3", _write_json(td / "r4.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [
                {"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]},
                {"a": [{"idx": [4], "amp": 1}], "b": [{"idx": [4], "amp": 1}]},
                {"a": [{"idx": [8], "amp": 1}], "b": [{"idx": [8], "amp": 1}]},
            ],
        })))

        # R5: Attempt to smuggle Schmidt-rank-8 |Phi_8> across 8 terms (must FAIL)
        red_cases.append(("smuggle_schmidt_rank_8", _write_json(td / "r5.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [
                {"a": [{"idx": [4 * i], "amp": 1}], "b": [{"idx": [4 * i], "amp": 1}]}
                for i in range(8)
            ],
        })))

        # R6: Zero vector (empty terms)
        red_cases.append(("empty_terms", _write_json(td / "r6.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [],
        })))

        # R7: Cancelling zero vector (|a>|b> - |a>|b> = 0)
        red_cases.append(("cancelling_zero_vector", _write_json(td / "r7.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [
                {"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]},
                {"a": [{"idx": [0], "amp": -1}], "b": [{"idx": [0], "amp": 1}]},
            ],
        })))

        # R8: Out-of-range basis index (32 >= 32)
        red_cases.append(("index_out_of_range", _write_json(td / "r8.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [{"a": [{"idx": [32], "amp": 1}], "b": [{"idx": [0], "amp": 1}]}],
        })))

        # R9: Negative basis index
        red_cases.append(("negative_index", _write_json(td / "r9.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [{"a": [{"idx": [-1], "amp": 1}], "b": [{"idx": [0], "amp": 1}]}],
        })))

        # R10: Duplicate sparse index in vector
        red_cases.append(("duplicate_sparse_index", _write_json(td / "r10.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [{
                "a": [{"idx": [0], "amp": 1}, {"idx": [0], "amp": 1}],
                "b": [{"idx": [0], "amp": 1}],
            }],
        })))

        # R11: Wrong tuple length for n_copies=2
        red_cases.append(("wrong_copy_tuple_length", _write_json(td / "r11.json", {
            "mode": "distillability_witness",
            "n_copies": 2,
            "terms": [{"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0, 0], "amp": 1}]}],
        })))

        # R12: n_copies = 0
        red_cases.append(("zero_copies", _write_json(td / "r12.json", {
            "mode": "distillability_witness",
            "n_copies": 0,
            "terms": [{"a": [], "b": []}],
        })))

        # R13: Floating-point literal in JSON
        r13 = td / "r13.json"
        r13.write_text('{"mode":"distillability_witness","n_copies":1,"terms":[{"a":[{"idx":[0],"amp":1.0}],"b":[{"idx":[0],"amp":1}]}]}\n')
        red_cases.append(("float_literal_rejected", str(r13)))

        # R14: Duplicate JSON key
        r14 = td / "r14.json"
        r14.write_text('{"mode":"self_check","mode":"self_check"}\n')
        red_cases.append(("duplicate_json_key", str(r14)))

        # R15: Zero denominator in fraction
        red_cases.append(("zero_denominator", _write_json(td / "r15.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [{"a": [{"idx": [0], "amp": "1/0"}], "b": [{"idx": [0], "amp": 1}]}],
        })))

        # R16: Negative denominator in fraction
        red_cases.append(("negative_denominator", _write_json(td / "r16.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [{"a": [{"idx": [0], "amp": "1/-2"}], "b": [{"idx": [0], "amp": 1}]}],
        })))

        # R17: Non-unitary shield rotation (2*I_4)
        bad_u = [[2 if i == j else 0 for j in range(4)] for i in range(4)]
        red_cases.append(("non_unitary_shield_rotation", _write_json(td / "r17.json", {
            "mode": "distillability_witness",
            "control_target": "werner_distillable_f_neg_half",
            "n_copies": 1,
            "shield_unitary_A": bad_u,
            "terms": [
                {"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]},
                {"a": [{"idx": [4], "amp": 1}], "b": [{"idx": [4], "amp": 1}]},
            ],
        })))

        # R18: Unknown control target
        red_cases.append(("unknown_control_target", _write_json(td / "r18.json", {
            "mode": "distillability_witness",
            "control_target": "fake_state",
            "n_copies": 1,
            "terms": [{"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]}],
        })))

        # R19: Indefinite Gram matrix (det = 1 - 2 = -1 < 0)
        red_cases.append(("indefinite_gram_matrix", _write_json(td / "r19.json", {
            "mode": "n1_positivity_sos",
            "submode": "exact_psd_gram",
            "gram_matrix": [[1, [[0, 1], 0]], [[[0, 1], 0], 1]],
        })))

        # R20: Non-Hermitian Gram matrix
        red_cases.append(("non_hermitian_gram_matrix", _write_json(td / "r20.json", {
            "mode": "n1_positivity_sos",
            "submode": "exact_psd_gram",
            "gram_matrix": [[1, [0, 1]], [[0, 1], 1]],
        })))

        # R21: Zero diagonal with nonzero off-diagonal (indefinite!)
        red_cases.append(("zero_diag_nonzero_offdiag", _write_json(td / "r21.json", {
            "mode": "n1_positivity_sos",
            "submode": "exact_psd_gram",
            "gram_matrix": [[0, 1], [1, 1]],
        })))

        # R22: Unexpected extra top-level key
        red_cases.append(("extra_top_level_key", _write_json(td / "r22.json", {
            "mode": "self_check",
            "bypass": True,
        })))

        for name, path in red_cases:
            ok, res = _run_case(path)
            assert not ok and res["verdict"] == "FAIL", f"Red-team case {name} unexpectedly passed: {res}"
            red_team_results.append({"case": name, "rejected": True, "error": res["error"]})

    summary = {
        "problem": "PC-14809",
        "local_replay": "PASS",
        "positive_cases": len(positive_results),
        "red_team_rejections": len(red_team_results),
        "pc_14809_open_status_unchanged": True,
        "positive_details": positive_results,
        "red_team_details": red_team_results,
    }
    print(json.dumps(summary, sort_keys=True, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
