"""Deterministic calibration and red-team replay suite for PC-14807 verifier.

Runs under `python3 -I replay.py` using only the Python standard library.
Verifies exact published six-state QKD landmarks (Shor-Preskill / Lo,
Lo m=5 repetition, Kraus-Gisin-Renner noisy preprocessing, Kern-Renes
combined noisy + repetition via certified Schur-Weyl + Weyl enclosures,
and Renner-Gisin-Kraus per-copy symmetric POVM upper bound consistent with #11305),
and verifies rejection of 30 adversarial red-team inputs including
bit-flip-asymmetric POVM counterexamples (checked both in-process and via CLI).

Scope note: this tool is a reproduction & bounded-block-length verifier (m <= 60)
and cannot certify an improvement over the current PC-14807 literature records.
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
_SPEC = importlib.util.spec_from_file_location("pc14807_verify", _VERIFY_PATH)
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
        payload: dict = {"problem": "PC-14807", "verdict": "FAIL", "error": str(err)}
        if err.mode == "upper_bound_individual_povm":
            payload["mode"] = "upper_bound_individual_povm"
            payload["certifies_zero_one_way_key_rate"] = False
        return False, payload


def _run_cli(path: str) -> tuple[int, dict]:
    proc = subprocess.run(
        [sys.executable, "-I", str(_VERIFY_PATH), path],
        capture_output=True,
        text=True,
        check=False,
    )
    payload = json.loads(proc.stdout)
    return proc.returncode, payload


def _optimal_helstrom_povm() -> list:
    """Optimal per-copy 4-outcome bit-flip-symmetric projective POVM on Eve's 4-dim space.

    Outcomes 0, 1: |+><+| and |-><-| on the no-error subspace {|0>, |1>}
                   (swapped by S = Z_{01} (+) X_{23}).
    Outcomes 2, 3: |2~><2~| and |3~><3~| on the error subspace {|2~>, |3~>}
                   (swapped by S = Z_{01} (+) X_{23}).
    """
    m0 = [
        ["1/2", "1/2", 0, 0],
        ["1/2", "1/2", 0, 0],
        [0, 0, 0, 0],
        [0, 0, 0, 0],
    ]
    m1 = [
        ["1/2", "-1/2", 0, 0],
        ["-1/2", "1/2", 0, 0],
        [0, 0, 0, 0],
        [0, 0, 0, 0],
    ]
    m2 = [
        [0, 0, 0, 0],
        [0, 0, 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 0],
    ]
    m3 = [
        [0, 0, 0, 0],
        [0, 0, 0, 0],
        [0, 0, 0, 0],
        [0, 0, 0, 1],
    ]
    return [m0, m1, m2, m3]


def main() -> int:
    positive_results = []
    red_team_results = []
    helstrom = _optimal_helstrom_povm()

    with tempfile.TemporaryDirectory(prefix="pc14807-replay-") as tmp:
        td = Path(tmp)

        # ------------------------------------------------------------------
        # Positive Calibration Landmarks (all must PASS, with honest scope flags)
        # ------------------------------------------------------------------

        # P1: Shor-Preskill / Lo (m=1, q=0) at e = 0.12619
        p1 = _write_json(td / "p1.json", {
            "mode": "lower_bound_kern_renes", "e": "12619/100000", "m": 1, "q": 0,
        })
        ok, res = _run_case(p1)
        assert ok and res["verdict"] == "PASS" and res["can_certify_record_improvement"] is False, res
        assert "beats_record_lower" not in res, res
        positive_results.append({"case": "landmark_lo_m1_q0_e0.12619", "result": res})

        # P2: Lo / DiVincenzo-Shor-Smolin (m=5, q=0) at e = 0.12690
        p2 = _write_json(td / "p2.json", {
            "mode": "lower_bound_kern_renes", "e": "12690/100000", "m": 5, "q": 0,
        })
        ok, res = _run_case(p2)
        assert ok and res["verdict"] == "PASS" and res["exceeds_shor_preskill_landmark"], res
        positive_results.append({"case": "landmark_lo_m5_q0_e0.12690", "result": res})

        # P3: Kraus-Gisin-Renner noisy preprocessing (m=1, q=49/100) at e = 0.14111
        p3 = _write_json(td / "p3.json", {
            "mode": "lower_bound_kern_renes", "e": "14111/100000", "m": 1, "q": "49/100",
        })
        ok, res = _run_case(p3)
        assert ok and res["verdict"] == "PASS" and res["exceeds_shor_preskill_landmark"], res
        positive_results.append({"case": "landmark_kgr_m1_q0.49_e0.14111", "result": res})

        # P4: Kern-Renes combined noisy + repetition (m=5, q=21/50) via certified Schur-Weyl + Weyl
        p4 = _write_json(td / "p4.json", {
            "mode": "lower_bound_kern_renes", "e": "14113/100000", "m": 5, "q": "21/50",
        })
        ok, res = _run_case(p4)
        assert ok and res["verdict"] == "PASS" and res["exceeds_rgk_noisy_landmark"], res
        positive_results.append({"case": "landmark_kr_schur_weyl_m5_q0.42_e0.14113", "result": res})

        # P5: Kern-Renes combined noisy + repetition (m=11, q=7/20) at e = 0.1415
        p5 = _write_json(td / "p5.json", {
            "mode": "lower_bound_kern_renes", "e": "1415/10000", "m": 11, "q": "7/20",
        })
        ok, res = _run_case(p5)
        assert ok and res["verdict"] == "PASS" and res["exceeds_rgk_noisy_landmark"], res
        positive_results.append({"case": "landmark_kr_schur_weyl_m11_q0.35_e0.1415", "result": res})

        # P6: Upper bound via optimal per-copy symmetric Helstrom POVM at e = 0.162435 (> Q_M)
        p6 = _write_json(td / "p6.json", {
            "mode": "upper_bound_individual_povm",
            "e": "162435/1000000",
            "povm": helstrom,
        })
        ok, res = _run_case(p6)
        assert ok and res["verdict"] == "PASS" and res["alice_bit_flip_symmetric"] is True, res
        assert res["can_certify_record_improvement"] is False and "beats_record_upper" not in res, res
        assert res["cubic_4e3_12e2_8e_m1_positive"] is True, res
        positive_results.append({"case": "landmark_rgk_povm_upper_e0.162435", "result": res})

        # P7: Exact cubic boundary check at e = 0.1623 (certifies below Q_M, matching #11305)
        p7 = _write_json(td / "p7.json", {
            "mode": "cubic_boundary_check", "e": "1623/10000",
        })
        ok, res = _run_case(p7)
        assert ok and res["verdict"] == "PASS" and res["above_per_copy_threshold_QM"] is False, res
        assert res["can_certify_record_improvement"] is False, res
        positive_results.append({"case": "cubic_check_e0.1623_below_QM", "result": res})

        # P8: Exact cubic boundary check at e = 0.162435 (certifies above Q_M)
        p8 = _write_json(td / "p8.json", {
            "mode": "cubic_boundary_check", "e": "162435/1000000",
        })
        ok, res = _run_case(p8)
        assert ok and res["verdict"] == "PASS" and res["above_per_copy_threshold_QM"] is True, res
        assert res["can_certify_record_improvement"] is False, res
        positive_results.append({"case": "cubic_check_e0.162435_above_QM", "result": res})

        # ------------------------------------------------------------------
        # Adversarial Red-Team Rejection Cases (ALL 30 must FAIL)
        # ------------------------------------------------------------------
        red_cases = []
        cli_upper_checked = {
            "reject_asymmetric_povm_norm_half_2out_e0.25",
            "reject_asymmetric_povm_unnormalized_sum_e0.25",
            "reject_asymmetric_povm_norm_half_4out_e0.25",
            "reject_asymmetric_povm_block23_in_m0_e0.25",
            "reject_asymmetric_povm_block23_in_m0_e0.23",
            "reject_asymmetric_povm_unbalanced_multiplicity",
            "reject_erroneous_0.1623_upper_bound",
        }

        # R1: Erroneous PRL 0.1623 upper-bound claim (upheld challenge #11305 -> FAIL)
        red_cases.append(("reject_erroneous_0.1623_upper_bound", _write_json(td / "r1.json", {
            "mode": "upper_bound_individual_povm", "e": "1623/10000", "povm": helstrom,
        })))

        # R2: Just below exact cubic root Q_M at e = 0.162434 (FAIL)
        red_cases.append(("reject_below_QM_0.162434", _write_json(td / "r2.json", {
            "mode": "upper_bound_individual_povm", "e": "162434/1000000", "povm": helstrom,
        })))

        # R3: Trivial identity POVM {I_4} at e = 0.20 (F_POVM = 0 < beta -> FAIL)
        id4 = [[1 if i == j else 0 for j in range(4)] for i in range(4)]
        red_cases.append(("reject_trivial_identity_povm", _write_json(td / "r3.json", {
            "mode": "upper_bound_individual_povm", "e": "1/5", "povm": [id4],
        })))

        # R4: Non-PSD POVM element
        bad_psd = [
            [["1/2", 1, 0, 0], [1, "1/2", 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]],
            [["1/2", -1, 0, 0], [-1, "1/2", 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]],
            helstrom[2], helstrom[3],
        ]
        red_cases.append(("reject_non_psd_povm", _write_json(td / "r4.json", {
            "mode": "upper_bound_individual_povm", "e": "1/5", "povm": bad_psd,
        })))

        # R5: Incomplete POVM
        bad_sum = [
            [["499/1000", "1/2", 0, 0], ["1/2", "1/2", 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]],
            helstrom[1], helstrom[2], helstrom[3],
        ]
        red_cases.append(("reject_incomplete_povm", _write_json(td / "r5.json", {
            "mode": "upper_bound_individual_povm", "e": "1/5", "povm": bad_sum,
        })))

        # R6: Super-complete POVM
        over_sum = [
            [[("1001/2000" if i == j and i < 2 else m[i][j]) for j in range(4)] for i in range(4)]
            for m in helstrom
        ]
        red_cases.append(("reject_overcomplete_povm", _write_json(td / "r6.json", {
            "mode": "upper_bound_individual_povm", "e": "1/5", "povm": over_sum,
        })))

        # R7: Non-symmetric matrix entry (M != M^T)
        non_sym = [
            [["1/2", "1/2", 0, 0], [0, "1/2", 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]],
            [["1/2", "-1/2", 0, 0], [0, "1/2", 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]],
            helstrom[2], helstrom[3],
        ]
        red_cases.append(("reject_nonsymmetric_matrix_povm", _write_json(td / "r7.json", {
            "mode": "upper_bound_individual_povm", "e": "1/5", "povm": non_sym,
        })))

        # R8-R13: Bit-flip-asymmetric POVM red-team cases (addressing #11597 revision-1)
        # R8: Normalized (1/2)([[1/2,1/2],[1/2,1/2]] + diag(1,0)) (+) diag(1,0) and partner at e=1/4
        #     (F_POVM ~ 0.2991 >= 0.25 yet NOT less noisy: min Fisher ratio ~ 0.913 < 1!)
        asym_norm_2out = [
            [
                ["3/4", "1/4", 0, 0],
                ["1/4", "1/4", 0, 0],
                [0, 0, 1, 0],
                [0, 0, 0, 0],
            ],
            [
                ["1/4", "-1/4", 0, 0],
                ["-1/4", "3/4", 0, 0],
                [0, 0, 0, 0],
                [0, 0, 0, 1],
            ],
        ]
        red_cases.append(("reject_asymmetric_povm_norm_half_2out_e0.25", _write_json(td / "r_asym1.json", {
            "mode": "upper_bound_individual_povm", "e": "1/4", "povm": asym_norm_2out,
        })))

        # R9: Literal unnormalized ([[1/2,1/2],[1/2,1/2]] + diag(1,0)) (+) diag(1,0) at e=1/4
        asym_unnorm = [
            [
                ["3/2", "1/2", 0, 0],
                ["1/2", "1/2", 0, 0],
                [0, 0, 1, 0],
                [0, 0, 0, 0],
            ],
            [
                ["1/2", "-1/2", 0, 0],
                ["-1/2", "3/2", 0, 0],
                [0, 0, 0, 0],
                [0, 0, 0, 1],
            ],
        ]
        red_cases.append(("reject_asymmetric_povm_unnormalized_sum_e0.25", _write_json(td / "r_asym2.json", {
            "mode": "upper_bound_individual_povm", "e": "1/4", "povm": asym_unnorm,
        })))

        # R10: 4-outcome asymmetric on {0,1} block at e=1/4 (F_POVM = 0.3672 >= 0.25!)
        asym_norm_4out = [
            [["3/4", "1/4", 0, 0], ["1/4", "1/4", 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]],
            [["1/4", "-1/4", 0, 0], ["-1/4", "3/4", 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]],
            helstrom[2],
            helstrom[3],
        ]
        red_cases.append(("reject_asymmetric_povm_norm_half_4out_e0.25", _write_json(td / "r_asym3.json", {
            "mode": "upper_bound_individual_povm", "e": "1/4", "povm": asym_norm_4out,
        })))

        # R11: Asymmetric {2,3} assignment: M0 = |+><+| (+) diag(1,1), M1 = |-><-| (+) diag(0,0) at e=1/4
        asym_block23 = [
            [["1/2", "1/2", 0, 0], ["1/2", "1/2", 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],
            [["1/2", "-1/2", 0, 0], ["-1/2", "1/2", 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]],
        ]
        red_cases.append(("reject_asymmetric_povm_block23_in_m0_e0.25", _write_json(td / "r_asym4.json", {
            "mode": "upper_bound_individual_povm", "e": "1/4", "povm": asym_block23,
        })))

        # R12: Same asymmetric POVM at e=23/100 (F_POVM = 0.3181 >= 0.2916 yet min Fisher ratio = 0.8155 < 1!)
        red_cases.append(("reject_asymmetric_povm_block23_in_m0_e0.23", _write_json(td / "r_asym5.json", {
            "mode": "upper_bound_individual_povm", "e": "23/100", "povm": asym_block23,
        })))

        # R13: Unbalanced multiplicity split [M0/2, M0/2, M1, M2, M3] (no involution pi!)
        m0_half = [
            ["1/4", "1/4", 0, 0],
            ["1/4", "1/4", 0, 0],
            [0, 0, 0, 0],
            [0, 0, 0, 0],
        ]
        red_cases.append(("reject_asymmetric_povm_unbalanced_multiplicity", _write_json(td / "r_asym6.json", {
            "mode": "upper_bound_individual_povm",
            "e": "1/4",
            "povm": [m0_half, m0_half, helstrom[1], helstrom[2], helstrom[3]],
        })))

        # R14: Shor-Preskill false claim just above threshold (m=1, q=0, e=0.12620)
        red_cases.append(("reject_above_sp_0.12620", _write_json(td / "r8.json", {
            "mode": "lower_bound_kern_renes", "e": "12620/100000", "m": 1, "q": 0,
        })))

        # R15: Lo m=5 false claim just above threshold (m=5, q=0, e=0.12691)
        red_cases.append(("reject_above_lo_m5_0.12691", _write_json(td / "r9.json", {
            "mode": "lower_bound_kern_renes", "e": "12691/100000", "m": 5, "q": 0,
        })))

        # R16: KGR m=1 noisy false claim just above threshold (m=1, q=49/100, e=0.14112)
        red_cases.append(("reject_above_kgr_m1_0.14112", _write_json(td / "r10.json", {
            "mode": "lower_bound_kern_renes", "e": "14112/100000", "m": 1, "q": "49/100",
        })))

        # R17: Kern-Renes m=5 false claim above threshold (m=5, q=1/4, e=0.1460)
        red_cases.append(("reject_above_kr_m5_0.1460", _write_json(td / "r11.json", {
            "mode": "lower_bound_kern_renes", "e": "146/1000", "m": 5, "q": "1/4",
        })))

        # R18: Unphysical QBER e = 0
        red_cases.append(("reject_e_zero", _write_json(td / "r12.json", {
            "mode": "lower_bound_kern_renes", "e": 0, "m": 1, "q": 0,
        })))

        # R19: Unphysical QBER e = 1/2
        red_cases.append(("reject_e_half", _write_json(td / "r13.json", {
            "mode": "lower_bound_kern_renes", "e": "1/2", "m": 1, "q": 0,
        })))

        # R20: Negative QBER
        red_cases.append(("reject_negative_e", _write_json(td / "r14.json", {
            "mode": "lower_bound_kern_renes", "e": "-1/10", "m": 1, "q": 0,
        })))

        # R21: Noisy preprocessing q = 1/2
        red_cases.append(("reject_q_half", _write_json(td / "r15.json", {
            "mode": "lower_bound_kern_renes", "e": "1/10", "m": 1, "q": "1/2",
        })))

        # R22: Negative noisy preprocessing q
        red_cases.append(("reject_negative_q", _write_json(td / "r16.json", {
            "mode": "lower_bound_kern_renes", "e": "1/10", "m": 1, "q": "-1/10",
        })))

        # R23: m = 0
        red_cases.append(("reject_m_zero", _write_json(td / "r17.json", {
            "mode": "lower_bound_kern_renes", "e": "1/10", "m": 0, "q": 0,
        })))

        # R24: Boolean m = true
        red_cases.append(("reject_boolean_m", _write_json(td / "r18.json", {
            "mode": "lower_bound_kern_renes", "e": "1/10", "m": True, "q": 0,
        })))

        # R25: Floating-point literal in JSON
        r19 = td / "r19.json"
        r19.write_text('{"mode":"lower_bound_kern_renes","e":0.1,"m":1,"q":0}\n')
        red_cases.append(("reject_float_literal", str(r19)))

        # R26: Duplicate JSON key
        r20 = td / "r20.json"
        r20.write_text('{"mode":"cubic_boundary_check","e":"1/5","e":"1/10"}\n')
        red_cases.append(("reject_duplicate_key", str(r20)))

        # R27: Zero denominator
        red_cases.append(("reject_zero_denominator", _write_json(td / "r21.json", {
            "mode": "cubic_boundary_check", "e": "1/0",
        })))

        # R28: Negative denominator
        red_cases.append(("reject_negative_denominator", _write_json(td / "r22.json", {
            "mode": "cubic_boundary_check", "e": "1/-5",
        })))

        # R29: Unknown certificate mode
        red_cases.append(("reject_unknown_mode", _write_json(td / "r23.json", {
            "mode": "fake_mode", "e": "1/10",
        })))

        # R30: Unexpected extra top-level key
        red_cases.append(("reject_extra_key", _write_json(td / "r24.json", {
            "mode": "cubic_boundary_check", "e": "1/5", "override": True,
        })))

        for name, path in red_cases:
            ok, res = _run_case(path)
            assert not ok and res["verdict"] == "FAIL", f"Red-team case {name} unexpectedly passed: {res}"
            entry = {"case": name, "rejected": True, "error": res["error"]}
            if name in cli_upper_checked:
                rc, cli_payload = _run_cli(path)
                assert rc != 0 and cli_payload["verdict"] == "FAIL", (
                    f"CLI failed to reject {name}: rc={rc}, payload={cli_payload}"
                )
                assert cli_payload.get("certifies_zero_one_way_key_rate") is False, (
                    f"CLI missing certifies_zero_one_way_key_rate=False on {name}: {cli_payload}"
                )
                entry["cli_exit_code"] = rc
                entry["certifies_zero_one_way_key_rate"] = False
            red_team_results.append(entry)

    summary = {
        "problem": "PC-14807",
        "local_replay": "PASS",
        "positive_cases": len(positive_results),
        "red_team_rejections": len(red_team_results),
        "can_certify_record_improvement": False,
        "pc_14807_record_unchanged": True,
        "positive_details": positive_results,
        "red_team_details": red_team_results,
    }
    print(json.dumps(summary, sort_keys=True, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
