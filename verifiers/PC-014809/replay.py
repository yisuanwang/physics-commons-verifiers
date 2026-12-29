"""Deterministic self-check, positive-control, and red-team replay for PC-14809 verifier.

Runs under `python3 -I replay.py` using only the Python standard library.
Produces deterministic JSON summary and `check_output.txt`.

Important verdict separation:
  - `verify.py` CLI returns `PASS` (exit code 0) STRICTLY for a genuine
    distillability witness establishing <v|(Omega^{T_B})^{x n}|v> < 0 on Omega.
  - Self-check runs strictly in `replay.py` with verdict `SELF_CHECK_OK` (never `PASS`).
  - Positive-control calibrations on W_8(-1/2) (x) tau_0 run strictly in `replay.py`
    with verdict `CONTROL_VERIFIED` (never `PASS`).
"""
from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
import tempfile
from pathlib import Path

_DIR = Path(__file__).resolve().parent
_VERIFY_PATH = _DIR / "verify.py"
_SPEC = importlib.util.spec_from_file_location("pc14809_verify", _VERIFY_PATH)
verify = importlib.util.module_from_spec(_SPEC)
assert _SPEC and _SPEC.loader
_SPEC.loader.exec_module(verify)


def _write_json(path: Path, obj: object) -> str:
    path.write_text(json.dumps(obj, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    return str(path)


def _run_cert(path: str) -> tuple[bool, dict]:
    try:
        res = verify.verify_certificate(path)
        return True, res
    except verify.VerificationError as err:
        return False, {"problem": "PC-14809", "verdict": "FAIL", "pc_14809_claim": False, "error": str(err)}


def _run_cli(path: str) -> tuple[int, dict]:
    proc = subprocess.run(
        [sys.executable, "-I", str(_VERIFY_PATH), path],
        capture_output=True,
        text=True,
        check=False,
    )
    payload = json.loads(proc.stdout)
    return proc.returncode, payload


def main() -> int:
    calibration_results = []
    psd_unit_results = []
    red_team_results = []

    with tempfile.TemporaryDirectory(prefix="pc14809-replay-") as tmp:
        td = Path(tmp)

        # ------------------------------------------------------------------
        # 1. Explicit Algebraic Self-Check (verdict SELF_CHECK_OK, NEVER PASS)
        # ------------------------------------------------------------------
        sc = verify.run_self_check()
        assert sc["verdict"] == "SELF_CHECK_OK" and sc["verdict"] != "PASS", sc
        assert sc["pc_14809_claim"] is False, sc
        assert sc["rho_star_explicit_64x64_verified"] is True, sc
        assert sc["rho_star_pt_explicit_64x64_verified"] is True, sc
        assert sc["rho_star_pt_matches_factorized_evaluator"] is True, sc
        assert sc["rho_star_pt_phi8_eigenvector_verified"] is True, sc
        assert sc["p8_unital_and_trace_preserving"] is True, sc
        assert sc["p8_explicit_choi_equals_rho_star_pt"] is True, sc
        assert sc["tau0_exact_psd"] and sc["tau0_pt_exact_psd"], sc
        calibration_results.append({"case": "self_check_explicit_rho_p8_tau0", "result": sc})

        # ------------------------------------------------------------------
        # 2. Positive-Control Calibrations on W_8(-1/2) (x) tau_0
        #    (verdict CONTROL_VERIFIED, NEVER PASS)
        # ------------------------------------------------------------------
        ctrl_n1_doc = {
            "mode": "distillability_witness",
            "control_target": "werner_distillable_f_neg_half",
            "n_copies": 1,
            "terms": [
                {"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]},
                {"a": [{"idx": [4], "amp": 1}], "b": [{"idx": [4], "amp": 1}]},
            ],
        }
        c1 = verify.verify_control_witness(ctrl_n1_doc)
        assert c1["verdict"] == "CONTROL_VERIFIED" and c1["verdict"] != "PASS", c1
        assert c1["pc_14809_claim"] is False and c1["strictly_negative"] is True, c1
        calibration_results.append({"case": "control_werner_distillable_n1", "result": c1})

        ctrl_n2_doc = {
            "mode": "distillability_witness",
            "control_target": "werner_distillable_f_neg_half",
            "n_copies": 2,
            "terms": [
                {"a": [{"idx": [0, 0], "amp": 1}], "b": [{"idx": [0, 4], "amp": 1}]},
                {"a": [{"idx": [4, 0], "amp": 1}], "b": [{"idx": [4, 4], "amp": 1}]},
            ],
        }
        c2 = verify.verify_control_witness(ctrl_n2_doc)
        assert c2["verdict"] == "CONTROL_VERIFIED" and c2["n_copies"] == 2, c2
        calibration_results.append({"case": "control_werner_distillable_n2", "result": c2})

        inv_s2 = [0, "1/2"]
        neg_inv_s2 = [0, "-1/2"]
        hadamard_key = [
            [[inv_s2, 0], 0, [inv_s2, 0], 0],
            [0, [inv_s2, 0], 0, [inv_s2, 0]],
            [[inv_s2, 0], 0, [neg_inv_s2, 0], 0],
            [0, [inv_s2, 0], 0, [neg_inv_s2, 0]],
        ]
        ctrl_u_doc = {
            "mode": "distillability_witness",
            "control_target": "werner_distillable_f_neg_half",
            "n_copies": 1,
            "shield_unitary_A": hadamard_key,
            "shield_unitary_B": hadamard_key,
            "terms": [
                {"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]},
                {"a": [{"idx": [4], "amp": 1}], "b": [{"idx": [4], "amp": 1}]},
            ],
        }
        c3 = verify.verify_control_witness(ctrl_u_doc)
        assert c3["verdict"] == "CONTROL_VERIFIED", c3
        calibration_results.append({"case": "control_werner_with_q2_unitary", "result": c3})

        # ------------------------------------------------------------------
        # 3. Internal Unit Tests of exact Q(sqrt(2))[i] LDL^dag PSD Engine
        # ------------------------------------------------------------------
        # Positive rank-1 PSD matrix [[2, sqrt(2)], [sqrt(2), 1]]
        m_psd = [
            [verify.CQ2(2, 0), verify.CQ2(verify.Q2(0, 1), 0)],
            [verify.CQ2(verify.Q2(0, 1), 0), verify.CQ2(1, 0)],
        ]
        rank_psd, _ = verify.check_hermitian_psd_q2(m_psd, "unit_psd_rank1")
        assert rank_psd == 1
        psd_unit_results.append({"case": "psd_engine_rank1_q2_accepted", "rank": rank_psd})

        for uname, bad_mat in [
            ("psd_engine_rejects_indefinite", [
                [verify.CQ2(1, 0), verify.CQ2(verify.Q2(0, 1), 0)],
                [verify.CQ2(verify.Q2(0, 1), 0), verify.CQ2(1, 0)],
            ]),
            ("psd_engine_rejects_non_hermitian", [
                [verify.CQ2(1, 0), verify.CQ2(0, 1)],
                [verify.CQ2(0, 1), verify.CQ2(1, 0)],
            ]),
            ("psd_engine_rejects_zero_diag_nonzero_offdiag", [
                [verify.CQ2(0, 0), verify.CQ2(1, 0)],
                [verify.CQ2(1, 0), verify.CQ2(1, 0)],
            ]),
        ]:
            rejected = False
            err_msg = ""
            try:
                verify.check_hermitian_psd_q2(bad_mat, uname)
            except verify.VerificationError as exc:
                rejected = True
                err_msg = str(exc)
            assert rejected, f"PSD engine failed to reject {uname}"
            psd_unit_results.append({"case": uname, "rejected": True, "error": err_msg})

        # ------------------------------------------------------------------
        # 4. Adversarial Red-Team Rejection Cases via verify.py Certificate API
        #    (ALL must FAIL; critical ones also checked via CLI subprocess exit=1)
        # ------------------------------------------------------------------
        red_cases = []
        cli_checked_names = {
            "reject_removed_n1_positivity_sos_1x1_one",
            "reject_removed_n1_positivity_sos_1x1_zero",
            "reject_self_check_as_certificate",
            "reject_control_target_as_certificate",
            "pc14809_positive_n2",
        }

        # R1-R3: Removed unsound n1_positivity_sos mode (including [[1]] and [[0]])
        red_cases.append(("reject_removed_n1_positivity_sos_1x1_one", _write_json(td / "r_sos1.json", {
            "mode": "n1_positivity_sos",
            "submode": "exact_psd_gram",
            "gram_matrix": [[1]],
        })))
        red_cases.append(("reject_removed_n1_positivity_sos_1x1_zero", _write_json(td / "r_sos0.json", {
            "mode": "n1_positivity_sos",
            "submode": "exact_psd_gram",
            "gram_matrix": [[0]],
        })))
        red_cases.append(("reject_removed_n1_positivity_sos_rank1", _write_json(td / "r_sos2.json", {
            "mode": "n1_positivity_sos",
            "submode": "exact_psd_gram",
            "gram_matrix": [[2, [[0, 1], 0]], [[[0, 1], 0], 1]],
        })))

        # R4-R5: self_check and control_target rejected by verify.py certificate CLI
        red_cases.append(("reject_self_check_as_certificate", _write_json(td / "r_sc.json", {
            "mode": "self_check",
        })))
        red_cases.append(("reject_control_target_as_certificate", _write_json(td / "r_ctrl.json", ctrl_n1_doc)))

        # R6: PC-14809 actual target with product state (strictly positive -> FAIL)
        red_cases.append(("pc14809_positive_product_n1", _write_json(td / "r1.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [{"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]}],
        })))

        # R7: PC-14809 actual target with |Phi_2> (still positive for P_8 -> FAIL)
        red_cases.append(("pc14809_positive_phi2_n1", _write_json(td / "r2.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [
                {"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]},
                {"a": [{"idx": [4], "amp": 1}], "b": [{"idx": [4], "amp": 1}]},
            ],
        })))

        # R8: PC-14809 actual target 2-copy entangled witness with positive expectation
        red_cases.append(("pc14809_positive_n2", _write_json(td / "r3.json", {
            "mode": "distillability_witness",
            "n_copies": 2,
            "terms": [
                {"a": [{"idx": [0, 0], "amp": 1}], "b": [{"idx": [0, 0], "amp": 1}]},
                {"a": [{"idx": [4, 4], "amp": 1}], "b": [{"idx": [4, 4], "amp": 1}]},
            ],
        })))

        # R9: Attempt to smuggle Schmidt-rank-3 vector
        red_cases.append(("smuggle_schmidt_rank_3", _write_json(td / "r4.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [
                {"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]},
                {"a": [{"idx": [4], "amp": 1}], "b": [{"idx": [4], "amp": 1}]},
                {"a": [{"idx": [8], "amp": 1}], "b": [{"idx": [8], "amp": 1}]},
            ],
        })))

        # R10: Attempt to smuggle Schmidt-rank-8 |Phi_8>
        red_cases.append(("smuggle_schmidt_rank_8", _write_json(td / "r5.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [
                {"a": [{"idx": [4 * i], "amp": 1}], "b": [{"idx": [4 * i], "amp": 1}]}
                for i in range(8)
            ],
        })))

        # R11: Empty terms
        red_cases.append(("empty_terms", _write_json(td / "r6.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [],
        })))

        # R12: Cancelling zero vector
        red_cases.append(("cancelling_zero_vector", _write_json(td / "r7.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [
                {"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]},
                {"a": [{"idx": [0], "amp": -1}], "b": [{"idx": [0], "amp": 1}]},
            ],
        })))

        # R13: Out-of-range basis index (32)
        red_cases.append(("index_out_of_range", _write_json(td / "r8.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [{"a": [{"idx": [32], "amp": 1}], "b": [{"idx": [0], "amp": 1}]}],
        })))

        # R14: Negative basis index
        red_cases.append(("negative_index", _write_json(td / "r9.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [{"a": [{"idx": [-1], "amp": 1}], "b": [{"idx": [0], "amp": 1}]}],
        })))

        # R15: Duplicate sparse index
        red_cases.append(("duplicate_sparse_index", _write_json(td / "r10.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [{
                "a": [{"idx": [0], "amp": 1}, {"idx": [0], "amp": 1}],
                "b": [{"idx": [0], "amp": 1}],
            }],
        })))

        # R16: Wrong tuple length for n_copies=2
        red_cases.append(("wrong_copy_tuple_length", _write_json(td / "r11.json", {
            "mode": "distillability_witness",
            "n_copies": 2,
            "terms": [{"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0, 0], "amp": 1}]}],
        })))

        # R17: n_copies = 0
        red_cases.append(("zero_copies", _write_json(td / "r12.json", {
            "mode": "distillability_witness",
            "n_copies": 0,
            "terms": [{"a": [], "b": []}],
        })))

        # R18: Floating-point literal
        r13 = td / "r13.json"
        r13.write_text('{"mode":"distillability_witness","n_copies":1,"terms":[{"a":[{"idx":[0],"amp":1.0}],"b":[{"idx":[0],"amp":1}]}]}\n')
        red_cases.append(("float_literal_rejected", str(r13)))

        # R19: Duplicate JSON key
        r14 = td / "r14.json"
        r14.write_text('{"mode":"distillability_witness","mode":"distillability_witness"}\n')
        red_cases.append(("duplicate_json_key", str(r14)))

        # R20: Zero denominator
        red_cases.append(("zero_denominator", _write_json(td / "r15.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [{"a": [{"idx": [0], "amp": "1/0"}], "b": [{"idx": [0], "amp": 1}]}],
        })))

        # R21: Negative denominator
        red_cases.append(("negative_denominator", _write_json(td / "r16.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [{"a": [{"idx": [0], "amp": "1/-2"}], "b": [{"idx": [0], "amp": 1}]}],
        })))

        # R22: Non-unitary shield rotation (2*I_4) on Omega
        bad_u = [[2 if i == j else 0 for j in range(4)] for i in range(4)]
        red_cases.append(("non_unitary_shield_rotation", _write_json(td / "r17.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "shield_unitary_A": bad_u,
            "terms": [
                {"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]},
                {"a": [{"idx": [4], "amp": 1}], "b": [{"idx": [4], "amp": 1}]},
            ],
        })))

        # R23: Unknown control target
        red_cases.append(("unknown_control_target", _write_json(td / "r18.json", {
            "mode": "distillability_witness",
            "control_target": "fake_state",
            "n_copies": 1,
            "terms": [{"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]}],
        })))

        # R24: Unexpected extra top-level key
        red_cases.append(("extra_top_level_key", _write_json(td / "r22.json", {
            "mode": "distillability_witness",
            "n_copies": 1,
            "terms": [{"a": [{"idx": [0], "amp": 1}], "b": [{"idx": [0], "amp": 1}]}],
            "bypass": True,
        })))

        for name, path in red_cases:
            ok, res = _run_cert(path)
            assert not ok and res["verdict"] == "FAIL", f"Red-team case {name} unexpectedly passed: {res}"
            entry = {"case": name, "rejected": True, "error": res["error"]}
            if name in cli_checked_names:
                rc, cli_payload = _run_cli(path)
                assert rc != 0 and cli_payload["verdict"] == "FAIL" and cli_payload["pc_14809_claim"] is False, (
                    f"CLI failed to reject {name}: rc={rc}, payload={cli_payload}"
                )
                entry["cli_exit_code"] = rc
            red_team_results.append(entry)

        # Also verify the shipped example fixture is cleanly rejected by CLI (since Omega is open)
        ex_path = _DIR / "examples" / "candidate_omega_n2_rejected.json"
        if ex_path.exists():
            rc, cli_payload = _run_cli(str(ex_path))
            assert rc == 1 and cli_payload["verdict"] == "FAIL" and cli_payload["pc_14809_claim"] is False, (
                f"Example candidate fixture unexpectedly passed: rc={rc}, payload={cli_payload}"
            )

    summary = {
        "problem": "PC-14809",
        "local_replay": "REPLAY_OK",
        "calibration_checks": len(calibration_results),
        "psd_engine_unit_tests": len(psd_unit_results),
        "red_team_rejections": len(red_team_results),
        "pc_14809_open_status_unchanged": True,
        "calibration_details": calibration_results,
        "psd_engine_details": psd_unit_results,
        "red_team_details": red_team_results,
    }
    print(json.dumps(summary, sort_keys=True, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
